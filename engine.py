"""
AME 310 Virtual Thermodynamics Lab - physics core (no UI code).

V4 four-stroke engine (adjustable V angle, 2 crank pins 180 deg apart). Each cylinder is an OPEN system:
mass enters and leaves through the valves.

Model (air, ideal gas, constant cv/cp):
  Mass:    dm/dt = mdot_in - mdot_out                      (valve orifice flow, back-flow allowed)
  Energy:  dU/dt = Qcomb - Qloss + sum(mdot_in*cp*T_up) - mdot_out*cp*T - P dV/dt,   U = m cv T
  Piston:  crank-slider kinematics along each bank axis, 720 deg per cycle; firing order follows from V angle
  Burn:    Wiebe function after spark; fuel mass = m_trapped/(1+AFR); effective heat = 0.7*LHV
"""
import itertools
import math
import threading
import numpy as np

# ------------------------------------------------------------------ constants
R, CV, CP, PATM, TATM = 287.0, 800.0, 1087.0, 101325.0, 300.0
GAM = CP / CV
BORE, STROKE, ROD = 0.086, 0.086, 0.145            # m
AP = math.pi * BORE ** 2 / 4                         # piston area, m^2
RC = STROKE / 2                                      # crank radius, m
VD = AP * STROKE                                     # displacement per cylinder, m^3
LHV = 44e6                                           # J/kg fuel
LHV_EFF = 0.7 * LHV                                  # effective (dissociation, real-gas cv)
HW, TW = 300.0, 400.0                                # wall heat-transfer coeff (W/m2K), wall temp (K)
CDV, DIN, DEX, LMAX = 0.65, 0.030, 0.026, 0.009      # valve Cd, diameters, max lift (m)
IVO, IDUR, EVO, EDUR = 705.0, 235.0, 480.0, 250.0    # valve timing (deg, 0 = TDC intake)
CDI = CDE = CDV
BURN, STEP = 55.0, 0.5                               # burn duration (deg), crank step (deg)


def v4_layout(vang, pin=180, order=None):
    """V4 geometry. Cyl 1,2 = bank A (+V/2), cyl 3,4 = bank B (-V/2). Crank pin 1 (0 deg) carries
    cyl 1 & 3, pin 2 (180 deg) carries cyl 2 & 4. A piston is at TDC when its crank pin points along
    its bank axis, so kinematic angle = alpha + gamma - beta (mod 360). Which of the two crank
    revolutions each cylinder fires in is chosen to make the firing intervals as even as possible."""
    gamma, beta = [0, pin, 0, pin], [vang / 2, vang / 2, -vang / 2, -vang / 2]
    best, orders = None, set()
    for e in itertools.product((0, 1), repeat=4):
        fire_at = [(360 - (gamma[k] - beta[k] + 360 * e[k])) % 720 for k in range(4)]
        srt = sorted(fire_at)
        gaps = [(srt[(j + 1) % 4] - srt[j]) % 720 or 720 for j in range(4)]
        name = [fire_at.index(x) + 1 for x in srt]
        j = name.index(1) if 1 in name else 0
        name = "-".join(map(str, name[j:] + name[:j]))
        if len(set(fire_at)) == 4:
            orders.add(name)
        cost = float(np.var(gaps)) + (1e9 if order and "Auto" not in order and name != order else 0)
        if best is None or cost < best[0] - 1e-9:
            best = (cost, e, fire_at, gaps, srt)
    _, e, fire_at, gaps, srt = best
    offs = [(-(gamma[k] - beta[k] + 360 * e[k])) % 720 for k in range(4)]
    order = [fire_at.index(a) + 1 for a in srt]
    return dict(offs=offs, gamma=gamma, beta=beta, order=order, gaps=gaps, orders=sorted(orders))


def valve_lift(th, opens, dur):
    u = (th - opens) % 720
    return LMAX * math.sin(math.pi * u / dur) ** 2 if u < dur else 0.0


def orifice(dia, lift, p_up, t_up, p_dn, cd=CDV):
    """Compressible-ish orifice flow, choked-limited (kg/s)."""
    dp = min(p_up - p_dn, 0.47 * p_up)
    if dp <= 0 or lift <= 0:
        return 0.0
    area = min(math.pi * dia * lift, math.pi * dia ** 2 / 4)
    return cd * area * math.sqrt(2 * p_up / (R * t_up) * dp)


class Cylinder:
    """One open-system piston-cylinder."""

    def __init__(self, n, off, q):
        self.n, self.off, self.q = n, off, q
        self.th = (-off) % 720
        self.V = self.vol(self.th)
        self.T, self.m = TATM, PATM * self.V / (R * TATM)
        self.P, self.xb, self.mf, self.mf_set = PATM, 0.0, 0.0, False
        self.mi = self.mo = self.Li = self.Le = 0.0
        self.zero(); self.U0 = self.m * CV * self.T; self.last = None

    @property
    def vc(self):
        return VD / (self.q["cr"] - 1)

    def zero(self):
        self.W = self.Qc = self.Ql = self.Ein = self.Eout = 0.0

    def vol(self, th):
        f = math.radians(th)
        s = RC * (1 - math.cos(f)) + ROD - math.sqrt(ROD ** 2 - (RC * math.sin(f)) ** 2)
        return AP * s + self.vc

    def step(self, thg, dth, w, pman):
        q = self.q
        th = (thg - self.off) % 720
        dt = math.radians(dth) / w
        if th < self.th:                                   # a 720-deg cycle just finished
            self.last = dict(W=self.W, Qc=self.Qc, Ql=self.Ql, Ein=self.Ein, Eout=self.Eout,
                             mf=self.mf, dU=self.m * CV * self.T - self.U0)
            self.zero(); self.U0 = self.m * CV * self.T; self.xb = 0.0; self.mf_set = False
        self.th = th
        Vn = self.vol(th); dV = Vn - self.V
        P = self.m * R * self.T / self.V
        self.Li, self.Le = valve_lift(th, IVO, IDUR), valve_lift(th, EVO, EDUR)
        p_ex, t_ex = 1.1 * PATM, 850.0
        ein = eout = mi = mo = 0.0
        a = orifice(DIN, self.Li, pman, TATM, P, CDI)           # intake port -> cylinder
        if a: mi += a; ein += a * CP * TATM
        else:
            b = orifice(DIN, self.Li, P, self.T, pman, CDI)
            if b: mo += b; eout += b * CP * self.T
        a = orifice(DEX, self.Le, p_ex, t_ex, P, CDE)           # exhaust back-flow
        if a: mi += a; ein += a * CP * t_ex
        else:
            b = orifice(DEX, self.Le, P, self.T, p_ex, CDE)
            if b: mo += b; eout += b * CP * self.T
        lim = 0.4 * self.m / dt
        if mo > lim: eout *= lim / mo; mo = lim
        if th >= 220 and not self.mf_set and q["fire"][self.n]:
            self.mf = self.m / (1 + q["afr"]); self.mf_set = True
        if not q["fire"][self.n] and th >= 220: self.mf = 0.0
        dxb, ba = 0.0, th - (360 - q["adv"])
        if th > 300 and self.mf > 0:
            xn = 0.0 if ba < 0 else 1 - math.exp(-5 * min(ba / BURN, 1) ** 3)
            dxb = xn - self.xb; self.xb = xn
        dQc = self.mf * LHV_EFF * 0.95 * min(1.0, q["afr"] / 14.7) * dxb
        dQl = HW * (math.pi * BORE * self.V / AP + 2 * AP) * (self.T - TW) * dt
        U = self.m * CV * self.T + dQc - dQl + (ein - eout) * dt - P * dV
        self.m = max(self.m + (mi - mo) * dt, 1e-7)
        self.T = min(max(U / (self.m * CV), 200.0), 3500.0)
        self.W += P * dV; self.Qc += dQc; self.Ql += dQl
        self.Ein += ein * dt; self.Eout += eout * dt
        self.mi, self.mo, self.V = mi, mo, Vn
        self.P = self.m * R * self.T / Vn


def engine_outputs(cyls, rpm):
    """Indicated power, torque, IMEP and efficiency from each cylinder's last completed 720-deg cycle."""
    last = [c.last for c in cyls]
    if any(l is None for l in last): return dict(power=0.0, torque=0.0, imep=0.0, eta=0.0, last=last)
    work = sum(l["W"] for l in last); fuel = sum(l["mf"] for l in last) * LHV
    power = work * rpm / 120
    return dict(power=power / 1e3, torque=power / (rpm * math.pi / 30), imep=work / 4 / VD / 1e5,
                eta=work / fuel if fuel > 0 else 0.0, last=last)


def ideal_otto(cr, afr, pman):
    """Closed-system air-standard Otto cycle with the same compression ratio and heat per kg."""
    vc = VD / (cr - 1); v1, v2 = VD + vc, vc
    q = 0.95 * min(1.0, afr / 14.7) * LHV_EFF / (1 + afr)
    t2 = TATM * cr ** (GAM - 1); p2 = pman * cr ** GAM
    t3 = t2 + q / CV; p3 = p2 * t3 / t2
    a, b = np.linspace(v1, v2, 50), np.linspace(v2, v1, 50)
    V = np.r_[a, v2, b, v1] * 1e3
    P = np.r_[pman * (v1 / a) ** GAM, p3, p3 * (v2 / b) ** GAM, pman] / 1e3
    return V, P, 1 - cr ** (1 - GAM)


_LOCK = threading.Lock()
_STOCK = (BORE, STROKE, ROD, DIN, DEX, BURN, HW)


def simulate(rpm, thr, adv, afr, cr, fire, vang, design=None):
    """Thread-safe wrapper: geometry lives in module globals, so one run at a time."""
    from studio import STOCK, CHAMBERS
    d = {**STOCK, **(design or {})}
    burn, area, _ = CHAMBERS[d["chamber"]]
    with _LOCK:
        g = globals()
        g.update(BORE=d["bore"] / 1000, STROKE=d["stroke"] / 1000, ROD=d["rod"] / 1000,
                 DIN=d["din"] / 1000, DEX=d["dex"] / 1000, BURN=burn, HW=300.0 * area,
                 CDI=d["cdi"], CDE=d["cde"])
        g.update(AP=math.pi * BORE ** 2 / 4, RC=STROKE / 2)
        g.update(VD=AP * STROKE)
        return _run(rpm, thr, adv, afr, cr, fire, vang, d)


def _run(rpm, thr, adv, afr, cr, fire, vang, d):
    """Warm up 4 cycles, then record one steady-state 720-deg cycle at 1-deg resolution."""
    q = dict(adv=adv, afr=afr, cr=cr, fire=list(fire))
    lay = v4_layout(vang, d["pin"], d["order"])
    cyls = [Cylinder(i, lay["offs"][i], q) for i in range(4)]
    w, pman, thg = rpm * math.pi / 30, PATM * (0.15 + 0.85 * thr / 100), 0.0
    if d["runner"]:      # empirical ram-tuning bump, longer runner tunes lower
        pman *= 0.98 + 0.10 * math.exp(-((rpm - 1.6e6 / d["runner"]) / 1200) ** 2)
    for _ in range(4 * 720):
        thg = (thg + 1.0) % 720
        for c in cyls: c.step(thg, 1.0, w, pman)
    rec = {k: [[0.0] * 720 for _ in range(4)] for k in ("P", "T", "m", "V", "Li", "Le", "xb")}
    for i in range(720):
        for c in cyls:
            rec["P"][c.n][i] = round(c.P / 1e3, 1); rec["T"][c.n][i] = round(c.T)
            rec["m"][c.n][i] = round(c.m * 1e3, 3); rec["V"][c.n][i] = round(c.V * 1e3, 4)
            rec["Li"][c.n][i] = round(c.Li / LMAX, 3); rec["Le"][c.n][i] = round(c.Le / LMAX, 3)
            rec["xb"][c.n][i] = round(c.xb, 3)
        thg = (thg + 1.0) % 720
        for c in cyls: c.step(thg, 1.0, w, pman)
    out = engine_outputs(cyls, rpm)
    vid, pid, eta_id = ideal_otto(cr, afr, pman)
    return dict(rec=rec, out=out, lay=lay, ideal=dict(V=[round(float(v), 4) for v in vid],
                P=[round(float(p), 1) for p in pid]), eta_id=eta_id)
