"""Design studio inputs, live control and component analysis (first-order estimates, not FEA/CFD)."""
import math
import numpy as np
import streamlit as st
from engine import simulate, v4_layout

CHAMBERS = {"Pent-roof": (55, 1.00, 0), "Hemispherical": (60, 0.95, -2), "Wedge": (50, 1.10, 2)}  # burn deg, area, octane bonus
STOCK = dict(bore=86, stroke=86, rod=145, din=30, dex=26, cdi=0.65, cde=0.65, chamber="Pent-roof",
             runner=0, pin=180, order="Auto (most even)", mpist=450)


def design_inputs(vang):
    d = {}
    with st.expander("Design studio"):
        for key, label, lo, hi in [("bore", "Bore (mm)", 70, 105), ("stroke", "Stroke (mm)", 65, 105),
                                   ("rod", "Rod length (mm)", 120, 180), ("mpist", "Piston mass (g)", 250, 800),
                                   ("din", "Intake valve (mm)", 22, 42), ("dex", "Exhaust valve (mm)", 20, 36)]:
            d[key] = st.slider(label, lo, hi, STOCK[key])
        d["cdi"] = st.slider("Intake port flow coefficient", 0.40, 0.80, 0.65, 0.01)
        d["cde"] = st.slider("Exhaust port flow coefficient", 0.40, 0.80, 0.65, 0.01)
        d["chamber"] = st.selectbox("Combustion chamber", list(CHAMBERS))
        d["runner"] = st.slider("Intake runner length (mm, 0 = plain plenum)", 0, 700, 0, 50)
        d["pin"] = st.slider("Angle between crank pins (deg)", 90, 180, 180, 15)
        d["order"] = st.selectbox("Firing order", [STOCK["order"]] + v4_layout(vang, d["pin"])["orders"])
        st.caption(f"Displacement: {math.pi/4*d['bore']**2*d['stroke']*4/1e6:.2f} L")
        if d["din"] + d["dex"] > 0.8 * d["bore"]:
            st.warning("These valves are too large to fit this bore. Reduce a diameter.")
    return d


def local(R, key, i=0):
    """Trace of cylinder i against its own crank angle."""
    return np.roll(np.array(R["rec"][key][i], float), -int(round(R["lay"]["offs"][i])))


def accel(th, d, rpm):
    r, w = d["stroke"] / 2000, rpm * math.pi / 30
    return r * w * w * (np.cos(th) + r / (d["rod"] / 1000) * np.cos(2 * th))


def knock(R, d, rpm, octane):
    """Livengood-Wu integral with the Douaud-Eyzat ignition delay, scaled for teaching. 1 or more = knock."""
    P, T, x = local(R, "P"), local(R, "T"), local(R, "xb")
    on = octane + CHAMBERS[d["chamber"]][2]
    total = 0.0
    for th in range(220, 540):
        if x[th] >= 0.9:
            break
        tu = T[220] * (P[th] / P[220]) ** 0.26
        tau = 17.68e-3 * (on / 100) ** 3.402 * (P[th] / 101.3) ** -1.7 * math.exp(3800 / tu)
        total += 1 / (6 * rpm) / tau
    return 0.4 * total


def rings(values, unit, title):
    lo, hi = min(values), max(values)
    out = f'<b>{title}</b><br><svg viewBox="0 0 200 200" width="260">'
    for k in range(len(values) - 1, -1, -1):
        t = (values[k] - lo) / (hi - lo + 1e-9)
        out += f'<circle cx="100" cy="100" r="{95*(k+1)/len(values):.1f}" fill="hsl({220*(1-t):.0f},80%,50%)"/>'
    st.markdown(out + f"</svg><br>centre {values[0]:.0f} {unit}, edge {values[-1]:.0f} {unit}", unsafe_allow_html=True)


def component_tab(R, d, rpm):
    c1, c2 = st.columns(2)
    part = c1.selectbox("Component", ["Piston", "Connecting rod"])
    views = ["Stress and fatigue", "Thermal"] if part == "Piston" else ["Stress and fatigue"]
    view = c2.selectbox("Analysis", views + ["Fluid flow", "Combustion", "Vibration"])
    B, S = d["bore"] / 1000, d["stroke"] / 1000
    Ap, rad, t = math.pi * B * B / 4, B / 2, 0.08 * B
    th = np.radians(np.arange(720))
    P = local(R, "P") * 1000
    q = max(R["out"]["last"][0]["Ql"] * rpm / 120 / (math.pi * B * S / 2 + 2 * Ap), 0)   # mean flux W/m2
    r = np.linspace(0, rad, 12)
    temp = 380 + q / 2500 + q * (rad ** 2 - r ** 2) / (4 * 150 * t)

    def life(smax, smin, sf, b):
        amp, mean = (smax - smin) / 2, max((smax + smin) / 2, 0)
        eq = amp / max(1 - mean / sf, 0.05)
        return 0.5 * (eq / sf) ** (1 / b)

    def report(vm, sy, cycles):
        a, b = st.columns(2)
        a.metric("Safety factor on yield", f"{sy/vm:.2f}")
        hours = cycles / (rpm * 30)
        b.metric("Estimated fatigue life", "over 10,000 h" if hours > 1e4 else f"{hours:,.1f} h")

    if view == "Thermal":
        rings(list(temp), "K", "Crown temperature")
        st.metric("Free diametral expansion", f"{21e-6*d['bore']*(temp.mean()-293):.3f} mm")
    elif view == "Stress and fatigue" and part == "Piston":
        p, nu = P.max(), 0.33
        k = 3 * p / (8 * t * t) / 1e6
        sr = k * ((1 + nu) * rad ** 2 - (3 + nu) * r ** 2)
        sh = k * ((1 + nu) * rad ** 2 - (1 + 3 * nu) * r ** 2)
        vm = np.sqrt(sr ** 2 - sr * sh + sh ** 2)
        rings(list(vm), "MPa", "Von Mises stress at peak gas pressure")
        report(vm.max(), max(370 - 1.2 * max(temp.max() - 420, 0), 80), life(vm.max(), 0, 600, -0.11))
        st.caption("Clamped circular plate, crown thickness 8 % of bore. Gas load only, no thermal or pin stresses.")
    elif view == "Stress and fatigue":
        mass = d["mpist"] / 1000 + 0.18 * (d["rod"] / 145)
        F = (P - 101325) * Ap - mass * accel(th, d, rpm)
        s = F / (0.045 * B * B) / 1e6
        st.line_chart({"Axial stress, compression positive (MPa)": s}, x_label="crank angle (deg)")
        report(np.abs(s).max(), 800, life(s.max(), s.min(), 1200, -0.09))
        st.caption("Steel I-beam, axial load only (gas minus inertia). Bending and buckling are not included.")
    elif view == "Fluid flow":
        speed = 2 * S * rpm / 60
        z = (d["bore"] / d["din"]) ** 2 * speed / (d["cdi"] * 347)
        st.metric("Intake Mach index", f"{z:.2f}", help="Above about 0.6 the intake valve starts to choke filling.")
        st.metric("Mean piston speed", f"{speed:.1f} m/s")
        st.line_chart({"Trapped mass (g)": local(R, "m"), }, x_label="crank angle (deg)")
    elif view == "Combustion":
        st.line_chart({"Mass fraction burned": local(R, "xb")}, x_label="crank angle (deg)")
        st.line_chart({"Pressure (kPa)": P / 1000}, x_label="crank angle (deg)")
    else:
        Fx = Fy = 0
        for i in range(4):
            a = accel(th - math.radians(R["lay"]["offs"][i]), d, rpm) * d["mpist"] / 1000
            beta = math.radians(R["lay"]["beta"][i])
            Fx, Fy = Fx - a * math.sin(beta), Fy - a * math.cos(beta)
        st.line_chart({"Side force (N)": Fx, "Vertical force (N)": Fy}, x_label="crank angle (deg)")
        amp = np.hypot(np.abs(np.fft.rfft(Fx)), np.abs(np.fft.rfft(Fy))) / 360
        st.bar_chart({"Shaking force (N)": {f"order {o}": float(amp[2*o]) for o in (1, 2, 3, 4)}})
        st.caption("Piston inertia only. Counterweights, rod mass and rocking couples are not included.")


@st.cache_data(show_spinner="Building the torque map...")
def torque_map(adv, afr, cr, fire, vang, d):
    ns, ts = [800, 2000, 3500, 5000, 6500], [5, 30, 60, 100]
    return ns, ts, [[simulate(n, t, adv, afr, cr, fire, vang, dict(d))["out"]["torque"] for n in ns] for t in ts]


@st.fragment(run_every=0.5)
def live_drive(ns, ts, grid):
    s = st.session_state
    s.setdefault("n", 900.0); s.setdefault("hist", [])
    run = st.toggle("Run engine")
    thr = st.slider("Live throttle (%)", 5, 100, 35)
    load = st.slider("Dyno load (N·m)", 0, 300, 20)
    limit = st.slider("Rev limit (rpm)", 3000, 6500, 6000, 100)
    friction = lambda n: 10 + 0.004 * n          # simple friction torque, N·m

    def torque(n):                               # bilinear lookup in the map; fuel cut above the rev limit
        if n >= limit:
            return 0.0
        return float(np.interp(thr, ts, [np.interp(n, ns, row) for row in grid]))

    if run:
        for _ in range(10):                      # 0.05 s sub-steps
            net = torque(s.n) - load - friction(s.n)
            s.n = float(np.clip(s.n + net / 0.25 * 0.05 * 30 / math.pi, 800, 6500))
        s.hist = (s.hist + [s.n])[-120:]
    tq = torque(s.n)                             # torque at the speed shown, even when stopped
    a, b, c = st.columns(3)
    a.metric("Engine speed", f"{s.n:.0f} rpm"); b.metric("Indicated torque", f"{tq:.0f} N·m")
    c.metric("Power", f"{tq*s.n*math.pi/30000:.1f} kW")
    if run and s.n <= 801 and tq < load + friction(s.n):
        st.info(f"Stuck at idle: the engine makes {tq:.0f} N·m, but load plus friction need "
                f"{load + friction(s.n):.0f} N·m. Raise the throttle or lower the dyno load.")
    if s.hist:
        st.line_chart({"rpm, last 60 s": s.hist})
