"""
AME 310 Virtual Thermodynamics Lab - Open-System Piston-Cylinder
V4 four-stroke engine (adjustable V angle, 2 crank pins 180 deg apart): each cylinder is an OPEN system
(mass enters/leaves through valves).

Run:  python -m streamlit run app.py

Model (air, ideal gas, constant cv/cp):
  Mass:    dm/dt = mdot_in - mdot_out                      (valve orifice flow, back-flow allowed)
  Energy:  dU/dt = Qcomb - Qloss + sum(mdot_in*cp*T_up) - mdot_out*cp*T - P dV/dt,   U = m cv T
  Piston:  crank-slider kinematics along each bank axis, 720 deg per cycle; firing order/intervals follow from V angle
  Burn:    Wiebe function after spark; fuel mass = m_trapped/(1+AFR); effective heat = 0.7*LHV
"""
import itertools
import math
import time
import json
import numpy as np
import streamlit as st
import streamlit.components.v1 as components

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
BURN, STEP = 55.0, 0.5                               # burn duration (deg), crank step (deg)


def v4_layout(vang):
    """V4 geometry. Cyl 1,2 = bank A (+V/2), cyl 3,4 = bank B (-V/2). Crank pin 1 (0 deg) carries
    cyl 1 & 3, pin 2 (180 deg) carries cyl 2 & 4. A piston is at TDC when its crank pin points along
    its bank axis, so kinematic angle = alpha + gamma - beta (mod 360). Which of the two crank
    revolutions each cylinder fires in is chosen to make the firing intervals as even as possible."""
    gamma, beta = [0, 180, 0, 180], [vang / 2, vang / 2, -vang / 2, -vang / 2]
    best = None
    for e in itertools.product((0, 1), repeat=4):
        fire_at = [(360 - (gamma[k] - beta[k] + 360 * e[k])) % 720 for k in range(4)]
        srt = sorted(fire_at)
        gaps = [(srt[(j + 1) % 4] - srt[j]) % 720 or 720 for j in range(4)]
        cost = float(np.var(gaps))
        if best is None or cost < best[0] - 1e-9:
            best = (cost, e, fire_at, gaps, srt)
    _, e, fire_at, gaps, srt = best
    offs = [(-(gamma[k] - beta[k] + 360 * e[k])) % 720 for k in range(4)]
    order = [fire_at.index(a) + 1 for a in srt]
    return dict(offs=offs, gamma=gamma, beta=beta, order=order, gaps=gaps)


def valve_lift(th, opens, dur):
    u = (th - opens) % 720
    return LMAX * math.sin(math.pi * u / dur) ** 2 if u < dur else 0.0


def orifice(dia, lift, p_up, t_up, p_dn):
    """Compressible-ish orifice flow, choked-limited (kg/s)."""
    dp = min(p_up - p_dn, 0.47 * p_up)
    if dp <= 0 or lift <= 0:
        return 0.0
    area = min(math.pi * dia * lift, math.pi * dia ** 2 / 4)
    return CDV * area * math.sqrt(2 * p_up / (R * t_up) * dp)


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
        a = orifice(DIN, self.Li, pman, TATM, P)           # intake port -> cylinder
        if a: mi += a; ein += a * CP * TATM
        else:
            b = orifice(DIN, self.Li, P, self.T, pman)
            if b: mo += b; eout += b * CP * self.T
        a = orifice(DEX, self.Le, p_ex, t_ex, P)           # exhaust back-flow
        if a: mi += a; ein += a * CP * t_ex
        else:
            b = orifice(DEX, self.Le, P, self.T, p_ex)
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


@st.cache_data(show_spinner="Simulating engine...")
def cycle_data(rpm, thr, adv, afr, cr, fire, vang):
    """Warm up 4 cycles, then record one steady-state 720-deg cycle at 1-deg resolution.
    The browser animation replays this cycle continuously (physics stays in Python)."""
    q = dict(adv=adv, afr=afr, cr=cr, fire=list(fire))
    lay = v4_layout(vang)
    cyls = [Cylinder(i, lay["offs"][i], q) for i in range(4)]
    w, pman, thg = rpm * math.pi / 30, PATM * (0.15 + 0.85 * thr / 100), 0.0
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


ANIM_HTML = r"""
<style>
html,body{margin:0;background:#0b0f14;color:#dfe6ee;font:12px 'Segoe UI',system-ui,sans-serif}
#wrap{background:radial-gradient(ellipse at 50% 0%,#14202d 0%,#0b0f14 80%);border:1px solid #1f2a36;border-radius:12px;padding:6px 6px 4px}
canvas{width:100%;display:block}
#bar{display:flex;align-items:center;gap:12px;padding:2px 8px 4px}
button{background:#1a2430;color:#dfe6ee;border:1px solid #2a3a4c;border-radius:6px;padding:4px 14px;cursor:pointer}
button:hover{border-color:#ff6b3d}#info{color:#7f93a8}
</style>
<div id="wrap"><canvas id="cv" width="1200" height="700"></canvas>
<div id="bar"><button id="pp">Pause</button><span id="info"></span></div></div>
<script>
const D=__DATA__, rd=1, ld=0.145*2/0.086, K=Math.PI/180;
const shead=rd+ld+0.45+2/(D.cr-1)+0.05, mod=(a,b)=>((a%b)+b)%b;
const c=document.getElementById("cv").getContext("2d");
let alpha=0, paused=false, last=performance.now();
document.getElementById("pp").onclick=e=>{paused=!paused;e.target.textContent=paused?"Resume":"Pause"};
const cols=["#4cc9ff","#ffb347","#5be37d","#ff5d73"];
const tc=T=>{const t=Math.min(Math.max((T-300)/2200,0),1);return `rgb(${50+205*t|0},${90+60*t-100*t*t|0},${230*(1-t)+25|0})`};
const S=40, OX=120, X=x=>OX+x*S, Y=y=>440-(y+0.4)*S;      // engine view occupies y = 120..440
const add=(p,u,s)=>[p[0]+u[0]*s,p[1]+u[1]*s];
function path(P){c.beginPath();P.forEach((p,i)=>i?c.lineTo(X(p[0]),Y(p[1])):c.moveTo(X(p[0]),Y(p[1])));c.closePath()}
function poly(P,fill,glow){c.save();if(glow){c.shadowColor=glow;c.shadowBlur=22}path(P);c.fillStyle=fill;c.fill();c.restore()}
function metal(P,dark,light){const g=c.createLinearGradient(X(P[0][0]),Y(P[0][1]),X(P[1][0]),Y(P[1][1]));g.addColorStop(0,dark);g.addColorStop(.5,light);g.addColorStop(1,dark);path(P);c.fillStyle=g;c.fill();c.strokeStyle="#0b0f14";c.lineWidth=1;c.stroke()}
function line(a,b,col,w,glow){c.save();if(glow){c.shadowColor=glow;c.shadowBlur=10}c.beginPath();c.moveTo(X(a[0]),Y(a[1]));c.lineTo(X(b[0]),Y(b[1]));c.lineWidth=w;c.strokeStyle=col;c.lineCap="round";c.stroke();c.restore()}
function quad(C,u,n,s0,s1,w){const a=add(C,u,s0),b=add(C,u,s1);return[add(a,n,-w),add(a,n,w),add(b,n,w),add(b,n,-w)]}
function gauge(cx,cy,r,val,max,label,unit,col,dec){
  const a0=.75*Math.PI,a1=2.25*Math.PI,f=Math.min(Math.max(val/max,0),1);
  c.lineCap="round";c.lineWidth=9;c.strokeStyle="#1d2935";c.beginPath();c.arc(cx,cy,r,a0,a1);c.stroke();
  c.save();c.shadowColor=col;c.shadowBlur=12;c.strokeStyle=col;c.beginPath();c.arc(cx,cy,r,a0,a0+(a1-a0)*f);c.stroke();c.restore();
  c.fillStyle="#f2f6fb";c.font="bold 22px 'Segoe UI',sans-serif";c.textAlign="center";c.fillText(val.toFixed(dec),cx,cy+6);
  c.fillStyle="#7f93a8";c.font="11px 'Segoe UI',sans-serif";c.fillText(unit,cx,cy+21);
  c.fillStyle=col;c.font="bold 11px 'Segoe UI',sans-serif";c.textAlign="left";c.fillText(label,cx+r+14,cy-4);}
function drawHUD(){
  gauge(110,62,40,D.rpm,6000,"ENGINE SPEED","rpm","#ff6b3d",0);
  gauge(410,62,40,D.power,100,"INDICATED POWER","kW","#4cc9ff",1);
  gauge(710,62,40,D.torque,250,"TORQUE","N·m","#5be37d",0);
  gauge(1010,62,40,D.eta*100,45,"EFFICIENCY","%","#ffb347",1);
  c.fillStyle="#7f93a8";c.font="11px 'Segoe UI',sans-serif";c.textAlign="left";
  c.fillText("ideal Otto "+(D.eta_id*100).toFixed(0)+" %",1010+54,cy2=62+12);
  c.fillText("firing order "+D.order.join("-"),110+54,62+12);
  c.strokeStyle="#1f2a36";c.lineWidth=1;c.beginPath();c.moveTo(10,118);c.lineTo(1190,118);c.moveTo(10,440);c.lineTo(1190,440);c.stroke();}
var cy2;
function drawEngine(){
  const idx=mod(Math.floor(alpha),720);
  [[0,2],[1,3]].forEach((ids,pn)=>{
    const C=[6+12*pn,1.8], th0=mod(alpha-D.offs[ids[0]],720), psi=mod(th0+D.beta[ids[0]],360)*K;
    const pin=[C[0]+rd*Math.sin(psi),C[1]+rd*Math.cos(psi)];
    ids.forEach(i=>{
      const b=D.beta[i]*K,u=[Math.sin(b),Math.cos(b)],n=[Math.cos(b),-Math.sin(b)];
      const phi=mod(alpha-D.offs[i],720)*K,d=rd*Math.cos(phi)+Math.sqrt(ld*ld-(rd*Math.sin(phi))**2),top=d+0.45;
      const burning=D.xb[i][idx]>0&&D.xb[i][idx]<1;
      poly(quad(C,u,n,top,shead,1.3),tc(D.T[i][idx]),burning?"#ff9a3c":null);
      metal(quad(C,u,n,d,top,1.3),"#3b4654","#cfd8e3");
      line(add(C,u,d),pin,"#05080b",8);line(add(C,u,d),pin,"#aab8c8",4);
      [-1,1].forEach(sg=>line(add(add(C,u,ld-rd),n,sg*1.3),add(add(C,u,shead),n,sg*1.3),"#6b8199",4,"#2a7fbf"));
      line(add(add(C,u,shead),n,-1.3),add(add(C,u,shead),n,1.3),"#8aa0b6",7);
      [[-1,D.Li[i][idx],"#37e07a","#16372a"],[1,D.Le[i][idx],"#ff5d73","#3a1a22"]].forEach(([sg,lf,on,off])=>{
        const s0=shead-0.1-lf*0.35;poly(quad(add(C,n,sg*0.65),u,n,s0,s0+0.2,0.3),lf>1e-3?on:off,lf>1e-3?on:null)});
      if(burning){const p=add(C,u,shead-0.45),g=c.createRadialGradient(X(p[0]),Y(p[1]),1,X(p[0]),Y(p[1]),22);
        g.addColorStop(0,"#ffffff");g.addColorStop(.35,"#ffe066");g.addColorStop(1,"rgba(255,140,40,0)");
        c.fillStyle=g;c.beginPath();c.arc(X(p[0]),Y(p[1]),22,0,7);c.fill()}
      const left=D.beta[i]<0,lx=left?C[0]-5.9:C[0]+5.9;c.textAlign=left?"left":"right";
      c.fillStyle=cols[i];c.font="bold 13px 'Segoe UI',sans-serif";c.fillText("CYL "+(i+1),X(lx),Y(7.3));
      c.fillStyle="#9fb3c8";c.font="11px 'Segoe UI',sans-serif";
      c.fillText(`${D.m[i][idx].toFixed(2)} g | ${D.P[i][idx].toFixed(0)} kPa | ${D.T[i][idx]} K`,X(lx),Y(6.9));
    });
    line(C,pin,"#ff5a36",10,"#ff5a36");c.beginPath();c.arc(X(C[0]),Y(C[1]),10,0,7);c.fillStyle="#cfd8e3";c.fill();c.strokeStyle="#05080b";c.lineWidth=2;c.stroke();
    c.beginPath();c.arc(X(pin[0]),Y(pin[1]),7,0,7);c.fillStyle="#ff5a36";c.fill();
    c.fillStyle="#7f93a8";c.font="bold 11px 'Segoe UI',sans-serif";c.textAlign="center";c.fillText(`CRANK PIN ${pn+1}  (cyl ${ids[0]+1} & ${ids[1]+1})`,X(C[0]),Y(0.05));
  });
}
function plot(x0,y0,w,h,title,series,xr,yr,cur,xl){
  const L=40,B=22,T=22,pw=w-L-10,ph=h-B-T;c.save();
  c.fillStyle="#e6eef7";c.font="bold 11px 'Segoe UI',sans-serif";c.textAlign="left";c.fillText(title,x0+L,y0+14);
  const px=v=>x0+L+(v-xr[0])/(xr[1]-xr[0])*pw,py=v=>y0+T+ph-(v-yr[0])/(yr[1]-yr[0])*ph;
  c.strokeStyle="#1b2733";c.lineWidth=1;for(let k=0;k<=4;k++){const y=y0+T+ph*k/4;c.beginPath();c.moveTo(x0+L,y);c.lineTo(x0+L+pw,y);c.stroke()}
  c.strokeStyle="#2a3a4c";c.strokeRect(x0+L,y0+T,pw,ph);
  c.fillStyle="#7f93a8";c.font="10px 'Segoe UI',sans-serif";c.textAlign="right";
  const f=v=>v==0?"0":v<10?v.toFixed(2):v.toFixed(0);c.fillText(f(yr[1]),x0+L-4,y0+T+8);c.fillText(f(yr[0]),x0+L-4,y0+T+ph);
  c.textAlign="center";c.fillText(xl,x0+L+pw/2,y0+h-5);
  series.forEach(s=>{c.beginPath();s.x.forEach((v,i)=>i?c.lineTo(px(v),py(s.y[i])):c.moveTo(px(v),py(s.y[i])));
    c.strokeStyle=s.col;c.lineWidth=1.8;c.shadowColor=s.col;c.shadowBlur=5;c.setLineDash(s.dash?[6,4]:[]);c.stroke()});
  c.shadowBlur=0;c.setLineDash([]);
  if(cur){if(cur.line){c.beginPath();c.moveTo(px(cur.x),y0+T);c.lineTo(px(cur.x),y0+T+ph);c.strokeStyle="rgba(255,255,255,.45)";c.stroke()}
    else{c.beginPath();c.arc(px(cur.x),py(cur.y),4.5,0,7);c.fillStyle="#ffffff";c.shadowColor="#ff6b3d";c.shadowBlur=12;c.fill()}}
  c.restore();
}
const mx=a=>Math.max(...a.flat()), idxs=Array.from({length:720},(_,i)=>i);
function drawPlots(){
  const idx=mod(Math.floor(alpha),720),Yp=444,W=300,H=254;
  const ser=k=>D[k].map((y,i)=>({x:idxs,y,col:cols[i]}));
  plot(0,Yp,W,H,"CYLINDER PRESSURE (kPa)",ser("P"),[0,720],[0,mx(D.P)*1.05],{x:idx,line:1},"crank angle (deg)");
  plot(300,Yp,W,H,"P-V CYL 1: open vs ideal Otto",[{x:D.V[0],y:D.P[0],col:"#ff6b3d"},{x:D.ideal.V,y:D.ideal.P,col:"#4cc9ff",dash:1}],[0,Math.max(...D.ideal.V)*1.02],[0,Math.max(mx(D.P),mx([D.ideal.P]))*1.05],{x:D.V[0][idx],y:D.P[0][idx]},"V (L)");
  plot(600,Yp,W,H,"GAS TEMPERATURE (K)",ser("T"),[0,720],[0,mx(D.T)*1.05],{x:idx,line:1},"crank angle (deg)");
  plot(900,Yp,W,H,"TRAPPED MASS, open system (g)",ser("m"),[0,720],[0,mx(D.m)*1.05],{x:idx,line:1},"crank angle (deg)");
}
function frame(now){const dt=Math.min(Math.max((now-last)/1000,0),0.05);last=now;
  if(!paused)alpha=(alpha+D.speed*360*dt)%720;
  c.clearRect(0,0,1200,700);drawHUD();drawEngine();drawPlots();
  document.getElementById("info").textContent=`crank angle ${alpha.toFixed(0)} / 720 deg  |  ${D.rpm} rpm (animation slowed to ${D.speed} rev/s)`;
  requestAnimationFrame(frame)}
requestAnimationFrame(frame);
</script>
"""

# ------------------------------------------------------------------ page
st.set_page_config(page_title="V4 Open-System Lab", layout="wide")
st.markdown("""<style>
.block-container{padding-top:1.2rem}
[data-testid="stMetric"]{background:#141a22;border:1px solid #1f2a36;border-left:4px solid #ff6b3d;border-radius:10px;padding:10px 14px}
[data-testid="stMetricValue"]{color:#f2f6fb}
</style>""", unsafe_allow_html=True)
st.title("V4 Engine Lab: Open-System Piston-Cylinders")
st.caption("AME 310. Each cylinder is an open system: mass enters and leaves through the valves while the piston "
           "moves and combustion adds energy. Move any slider and the engine re-solves and keeps running.")

with st.sidebar:
    st.header("Engine controls")
    speed = st.slider("Animation speed (crank rev/s)", 0.1, 3.0, 0.5, 0.1)
    rpm = st.slider("Engine speed (rpm)", 800, 6000, 2500, 100)
    thr = st.slider("Throttle (%)", 5, 100, 100, 5)
    adv = st.slider("Spark advance (deg BTDC)", 0, 45, 25)
    afr = st.slider("Air/fuel ratio", 10.0, 18.0, 14.7, 0.1)
    cr = st.slider("Compression ratio", 7.0, 13.0, 10.0, 0.5)
    vang = st.slider("V-bank angle (deg)", 45, 110, 90, 5)
    st.subheader("Cylinders firing")
    fire = tuple(st.checkbox(f"Cylinder {i+1}", True) for i in range(4))
    cyl_sel = st.selectbox("Energy balance for cylinder", [1, 2, 3, 4]) - 1

R_ = cycle_data(rpm, thr, adv, afr, cr, fire, vang)
o, lay, eta_id = R_["out"], R_["lay"], R_["eta_id"]
payload = dict(R_["rec"], ideal=R_["ideal"], offs=lay["offs"], beta=lay["beta"], order=lay["order"],
               cr=cr, rpm=rpm, speed=speed, power=o["power"], torque=o["torque"], eta=o["eta"], eta_id=eta_id,
               energy=[{k: round(v, 3) for k, v in l_.items() if k in ("Qc", "Ql", "Ein", "Eout", "W", "dU")}
                       for l_ in o["last"]])
data_json = json.dumps(payload)


def show_html(html, height):
    if hasattr(st, "iframe"):                   # newer Streamlit
        st.iframe(html, height=height)
    else:                                       # older Streamlit (components API)
        components.html(html, height=height)


show_html(ANIM_HTML.replace("__DATA__", data_json), 745)
st.caption("End view along the crankshaft. Left = crank pin 1 (cyl 1 & 3), right = crank pin 2 (cyl 2 & 4). "
           "Gas colour = temperature; green valve = intake open, red = exhaust open; gold = combustion.")

l = o["last"][cyl_sel]
rows = {"Combustion heat Qcomb": l["Qc"], "Wall loss -Qloss": -l["Ql"], "Gas in +m·h": l["Ein"],
        "Gas out -m·h": -l["Eout"], "Boundary work -W": -l["W"], "Change in internal energy ΔU": l["dU"]}
st.subheader(f"Cylinder {cyl_sel+1} energy balance over one 720° cycle (J)")
st.markdown("| Term | J |\n|---|---:|\n" + "\n".join(f"| {k} | {v:+.2f} |" for k, v in rows.items()))
res = l["dU"] - (l["Qc"] - l["Ql"] + l["Ein"] - l["Eout"] - l["W"])
st.caption(f"First law for the open system: ΔU = Qcomb − Qloss + Σm·h(in) − Σm·h(out) − W. Residual {res:.1e} J.")

st.subheader("Missions")
ok = [o["power"] >= 70 and rpm <= 5000, o["power"] >= 15 and o["eta"] >= 0.35 and all(fire),
      sum(fire) == 3 and o["power"] >= 40 and o["eta"] >= 0.33]
for i, t in enumerate(["Power: at least 70 kW at 5000 rpm or below",
                       "Efficiency: at least 35 % with all 4 firing and at least 15 kW",
                       "Cylinder cut-out: 3 firing, at least 40 kW at 33 % or better"]):
    (st.success if ok[i] else st.info)(f"{'COMPLETE' if ok[i] else 'Active'}: {i+1}. {t}")
st.caption("Hint: raise compression ratio and tune spark for efficiency; raise rpm for power.")
