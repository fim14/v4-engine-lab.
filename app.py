"""
AME 310 Virtual Thermodynamics Lab - V4 engine, open-system piston-cylinders.
Run:  python -m streamlit run app.py
Physics lives in engine.py; this file is the user interface only.
"""
import json
import streamlit as st
import streamlit.components.v1 as components
from engine import simulate
import studio

st.set_page_config(page_title="V4 Engine Lab · AME 310", page_icon="⚙️", layout="wide")


@st.cache_data(show_spinner="Simulating engine...")
def cycle_data(rpm, thr, adv, afr, cr, fire, vang, d):
    return simulate(rpm, thr, adv, afr, cr, fire, vang, dict(d))


# ------------------------------------------------------------------ animation (one iframe, no scrolling)
ANIM_HTML = r"""
<style>
*{box-sizing:border-box}
html,body{margin:0;height:100%;overflow:hidden;background:#0b0c0f;color:#e8ecf1;font:12px 'Segoe UI',system-ui,sans-serif}
.card{background:#12151a;border:1px solid #232a33;border-radius:12px;overflow:hidden}
#eng{display:block;width:100%;height:360px;background:radial-gradient(ellipse at 50% 0%,#17202b 0%,#0e1115 75%)}
.bar{display:flex;align-items:center;gap:8px;margin:8px 0;flex-wrap:wrap}
button{background:#1a2029;color:#e8ecf1;border:1px solid #2b3643;border-radius:999px;padding:5px 16px;cursor:pointer;font-size:12px}
button:hover{border-color:#ff6b3d}
.chip{display:inline-flex;align-items:center;gap:6px;border:1px solid #2b3643;border-radius:999px;padding:3px 10px;color:#aab6c4;background:#12151a}
.chip i{width:8px;height:8px;border-radius:50%;display:inline-block}
.chip b{color:#fff;font-weight:600;min-width:74px;display:inline-block}
#info{color:#7f8b99;margin-left:auto}
.plots{display:grid;grid-template-columns:repeat(4,1fr);gap:8px}
.plots canvas{display:block;width:100%;height:190px}
</style>
<div class="card"><canvas id="eng"></canvas></div>
<div class="bar"><button id="pp">Pause</button><span id="chips"></span><span id="info"></span></div>
<div class="plots">
  <div class="card"><canvas id="p0"></canvas></div><div class="card"><canvas id="p1"></canvas></div>
  <div class="card"><canvas id="p2"></canvas></div><div class="card"><canvas id="p3"></canvas></div>
</div>
<script>
const D=__DATA__, rd=1, ld=D.ld, K=Math.PI/180;
const shead=rd+ld+0.45+2/(D.cr-1)+0.05, mod=(a,b)=>((a%b)+b)%b;
let alpha=0, paused=false, last=performance.now();
document.getElementById("pp").onclick=e=>{paused=!paused;e.target.textContent=paused?"Resume":"Pause"};
const cols=["#4cc9ff","#ffb347","#5be37d","#ff5d73"], STR=["Intake","Compression","Power","Exhaust"];
const chips=document.getElementById("chips");
chips.innerHTML=[0,1,2,3].map(i=>`<span class="chip"><i style="background:${cols[i]}"></i>Cyl ${i+1} <b id="s${i}"></b></span>`).join(" ");
const tc=T=>{const t=Math.min(Math.max((T-300)/2200,0),1);return `rgb(${50+205*t|0},${90+60*t-100*t*t|0},${230*(1-t)+25|0})`};
let X=x=>x, Y=y=>y;
const add=(c,u,s)=>[c[0]+u[0]*s,c[1]+u[1]*s];
function path(c,P){c.beginPath();P.forEach((p,i)=>i?c.lineTo(X(p[0]),Y(p[1])):c.moveTo(X(p[0]),Y(p[1])));c.closePath()}
function poly(c,P,fill,glow){c.save();if(glow){c.shadowColor=glow;c.shadowBlur=22}path(c,P);c.fillStyle=fill;c.fill();c.restore()}
function metal(c,P,dark,light){const g=c.createLinearGradient(X(P[0][0]),Y(P[0][1]),X(P[1][0]),Y(P[1][1]));g.addColorStop(0,dark);g.addColorStop(.5,light);g.addColorStop(1,dark);path(c,P);c.fillStyle=g;c.fill();c.strokeStyle="#0b0c0f";c.lineWidth=1;c.stroke()}
function line(c,a,b,col,w,glow){c.save();if(glow){c.shadowColor=glow;c.shadowBlur=10}c.beginPath();c.moveTo(X(a[0]),Y(a[1]));c.lineTo(X(b[0]),Y(b[1]));c.lineWidth=w;c.strokeStyle=col;c.lineCap="round";c.stroke();c.restore()}
function quad(C,u,n,s0,s1,w){const a=add(C,u,s0),b=add(C,u,s1);return[add(a,n,-w),add(a,n,w),add(b,n,w),add(b,n,-w)]}
function fit(id){const cv=document.getElementById(id),r=cv.getBoundingClientRect(),d=window.devicePixelRatio||1;
  const w=Math.max(Math.round(r.width*d),10),h=Math.max(Math.round(r.height*d),10);
  if(cv.width!==w||cv.height!==h){cv.width=w;cv.height=h}
  const c=cv.getContext("2d");c.setTransform(d,0,0,d,0,0);c.clearRect(0,0,r.width,r.height);return [c,r.width,r.height]}
const LW=112, TOPB=62, BOTB=40, BW=1.55;      // label width (px), top label band, bottom label band, block half-width (units)
function block(c,P,fill,stroke,lw){path(c,P);c.fillStyle=fill;c.fill();c.strokeStyle=stroke;c.lineWidth=lw||1;c.stroke()}
function drawEngine(){
  const [c,w,h]=fit("eng"), idx=mod(Math.floor(alpha),720);
  // ---- layout from the geometry: nothing is clipped and nothing overlaps
  const bb=Math.abs(D.beta[0])*K, sb=Math.sin(bb), cb=Math.cos(bb);
  const s0=ld-rd-0.15, s1=shead+0.4;
  const xr=sb*s1+BW*cb, ytop=cb*s1+sb*BW, ah=sb*shead;      // block half-width, block top, head-axis offset
  const Sh=(h-TOPB-BOTB)/(ytop+rd);
  let S=Sh, dx=0, ext=0;
  for(let k=0;k<8;k++){
    dx=Math.max(2*xr+0.8, 2*ah+LW/S+0.3);                   // pin spacing: blocks clear, head labels clear
    ext=Math.max(xr, ah+LW/(2*S))+0.25;
    S=Math.min(Sh,w/(dx+2*ext));
  }
  const kk=S/36, oy=Math.max((h-TOPB-BOTB-(ytop+rd)*S)/2,0), ox=(w-(dx+2*ext)*S)/2+ext*S;
  X=x=>ox+x*S; Y=y=>h-BOTB-oy-(y+rd)*S;
  const geo=i=>{const b=D.beta[i]*K;return {C:[(i%2)*dx,0],u:[Math.sin(b),Math.cos(b)],n:[Math.cos(b),-Math.sin(b)]}};
  // ---- pass 1: engine block and head for every cylinder, so no block ever covers a neighbour's piston
  for(let i=0;i<4;i++){const {C,u,n}=geo(i);
    block(c,quad(C,u,n,s0,shead,BW),"#141a21",cols[i]+"66",1.5);
    block(c,quad(C,u,n,shead,s1,BW),"#26303c","#3d4b5c",1.2);
  }
  // ---- pass 2: gas, piston, rod, valves, spark plug, crank
  [[0,2],[1,3]].forEach((ids,pn)=>{
    const C=[pn*dx,0], th0=mod(alpha-D.offs[ids[0]],720), psi=mod(th0+D.beta[ids[0]],360)*K;
    const pin=[C[0]+rd*Math.sin(psi),C[1]+rd*Math.cos(psi)];
    ids.forEach(i=>{
      const {u,n}=geo(i);
      const phi=mod(alpha-D.offs[i],720)*K,d=rd*Math.cos(phi)+Math.sqrt(ld*ld-(rd*Math.sin(phi))**2),top=d+0.45;
      const burning=D.xb[i][idx]>0&&D.xb[i][idx]<1;
      poly(c,quad(C,u,n,top,shead,1.3),tc(D.T[i][idx]),burning?"#ff9a3c":null);
      [-1,1].forEach(sg=>line(c,add(add(C,u,s0+0.15),n,sg*1.3),add(add(C,u,shead),n,sg*1.3),cols[i],2.5*kk));   // bore walls, in the cylinder's colour
      metal(c,quad(C,u,n,d,top,1.3),"#3b4654","#cfd8e3");
      line(c,add(C,u,d),pin,"#05080b",8*kk);line(c,add(C,u,d),pin,"#aab8c8",4*kk);
      [[-1,D.Li[i][idx],"#37e07a","#16372a"],[1,D.Le[i][idx],"#ff5d73","#3a1a22"]].forEach(([sg,lf,on,off])=>{
        const q0=shead-0.1-lf*0.35;poly(c,quad(add(C,n,sg*0.65),u,n,q0,q0+0.2,0.3),lf>1e-3?on:off,lf>1e-3?on:null)});
      poly(c,quad(C,u,n,shead,s1+0.15,0.12),"#aeb9c6");                                                      // spark plug
      if(burning){const p=add(C,u,shead-0.45),r=22*kk,g=c.createRadialGradient(X(p[0]),Y(p[1]),1,X(p[0]),Y(p[1]),r);
        g.addColorStop(0,"#ffffff");g.addColorStop(.35,"#ffe066");g.addColorStop(1,"rgba(255,140,40,0)");
        c.fillStyle=g;c.beginPath();c.arc(X(p[0]),Y(p[1]),r,0,7);c.fill()}
    });
    line(c,C,pin,"#ff5a36",10*kk,"#ff5a36");c.beginPath();c.arc(X(C[0]),Y(C[1]),10*kk,0,7);c.fillStyle="#cfd8e3";c.fill();c.strokeStyle="#05080b";c.lineWidth=2;c.stroke();
    c.beginPath();c.arc(X(pin[0]),Y(pin[1]),7*kk,0,7);c.fillStyle="#ff5a36";c.fill();
    c.fillStyle="#7f8b99";c.font="bold 11px 'Segoe UI',sans-serif";c.textAlign="center";c.fillText(`CRANK PIN ${pn+1}  (cyl ${ids[0]+1} & ${ids[1]+1})`,X(C[0]),h-12);
  });
  // ---- pass 3: labels in a clear band above the engine, joined to their cylinder by a dotted leader
  const yb=Y(ytop)-9;
  for(let i=0;i<4;i++){const {C,u}=geo(i), hp=add(C,u,s1), x=X(hp[0]);
    c.save();c.globalAlpha=.85;c.setLineDash([2,3]);c.beginPath();c.moveTo(x,yb+5);c.lineTo(x,Y(hp[1])-2);c.strokeStyle=cols[i];c.lineWidth=1;c.stroke();c.restore();
    c.textAlign="center";
    c.fillStyle=cols[i];c.font="bold 13px 'Segoe UI',sans-serif";c.fillText("CYL "+(i+1),x,yb-30);
    c.fillStyle="#c3d0de";c.font="11px 'Segoe UI',sans-serif";c.fillText(`${D.P[i][idx].toFixed(0)} kPa · ${D.T[i][idx]} K`,x,yb-15);
    c.fillStyle="#8a98a8";c.fillText(`${D.m[i][idx].toFixed(2)} g`,x,yb);
  }
}
function plot(id,title,series,xr,yr,cur,xl){
  const [c,w,h]=fit(id),L=42,B=22,T=24,pw=w-L-10,ph=h-B-T;
  c.fillStyle="#e8ecf1";c.font="bold 11px 'Segoe UI',sans-serif";c.textAlign="left";c.fillText(title,L,15);
  const px=v=>L+(v-xr[0])/(xr[1]-xr[0])*pw,py=v=>T+ph-(v-yr[0])/(yr[1]-yr[0])*ph;
  c.strokeStyle="#1d242d";c.lineWidth=1;for(let k=0;k<=4;k++){const y=T+ph*k/4;c.beginPath();c.moveTo(L,y);c.lineTo(L+pw,y);c.stroke()}
  c.strokeStyle="#2b3643";c.strokeRect(L,T,pw,ph);
  c.fillStyle="#7f8b99";c.font="10px 'Segoe UI',sans-serif";c.textAlign="right";
  const f=v=>v==0?"0":v<10?v.toFixed(2):v.toFixed(0);c.fillText(f(yr[1]),L-4,T+8);c.fillText(f(yr[0]),L-4,T+ph);
  c.textAlign="center";c.fillText(xl,L+pw/2,h-6);
  series.forEach(s=>{c.beginPath();s.x.forEach((v,i)=>i?c.lineTo(px(v),py(s.y[i])):c.moveTo(px(v),py(s.y[i])));
    c.strokeStyle=s.col;c.lineWidth=1.8;c.setLineDash(s.dash?[5,3]:[]);c.stroke()});
  c.setLineDash([]);
  if(cur.line){c.beginPath();c.moveTo(px(cur.x),T);c.lineTo(px(cur.x),T+ph);c.strokeStyle="rgba(255,255,255,.45)";c.stroke()}
  else{c.beginPath();c.arc(px(cur.x),py(cur.y),4,0,7);c.fillStyle="#fff";c.fill()}
}
const mx=a=>Math.max(...a.flat()), idxs=Array.from({length:720},(_,i)=>i);
function drawPlots(){
  const idx=mod(Math.floor(alpha),720), ser=k=>D[k].map((y,i)=>({x:idxs,y,col:cols[i]}));
  plot("p0","Cylinder pressure (kPa)",ser("P"),[0,720],[0,mx(D.P)*1.05],{x:idx,line:1},"crank angle (deg)");
  plot("p1","P-V cyl 1 vs ideal Otto (dashed)",[{x:D.V[0],y:D.P[0],col:"#ff6b3d"},{x:D.ideal.V,y:D.ideal.P,col:"#4cc9ff",dash:1}],
       [0,Math.max(...D.ideal.V)*1.02],[0,Math.max(mx(D.P),mx([D.ideal.P]))*1.05],{x:D.V[0][idx],y:D.P[0][idx]},"V (L)");
  plot("p2","Gas temperature (K)",ser("T"),[0,720],[0,mx(D.T)*1.05],{x:idx,line:1},"crank angle (deg)");
  plot("p3","Trapped mass (g)",ser("m"),[0,720],[0,mx(D.m)*1.05],{x:idx,line:1},"crank angle (deg)");
}
function frame(now){const dt=Math.min(Math.max((now-last)/1000,0),0.05);last=now;
  if(!paused)alpha=(alpha+D.speed*360*dt)%720;
  drawEngine();drawPlots();
  for(let i=0;i<4;i++)document.getElementById("s"+i).textContent=STR[Math.floor(mod(alpha-D.offs[i],720)/180)];
  document.getElementById("info").textContent=`${alpha.toFixed(0)} / 720 deg · ${D.rpm} rpm shown at ${D.speed} rev/s`;
  requestAnimationFrame(frame)}
requestAnimationFrame(frame);
</script>
"""

CSS = """<style>
.block-container{padding-top:3.2rem;padding-bottom:1rem;max-width:1500px}
h1{font-size:1.9rem!important;padding:0!important}
[data-testid="stHeader"]{background:transparent}
[data-testid="stMetric"]{background:#12151a;border:1px solid #232a33;border-radius:12px;padding:6px 14px}
[data-testid="stMetricLabel"]{color:#8a95a3}
[data-testid="stMetricValue"]{color:#f2f6fb;font-size:1.5rem}
.pill{display:inline-block;border:1px solid #2b3643;border-radius:999px;padding:2px 12px;margin-right:6px;color:#aab6c4;font-size:.78rem;background:#12151a}
.pill.hot{border-color:#ff6b3d;color:#ff9a7a}
.eyebrow{color:#ff6b3d;font-size:.78rem;letter-spacing:.08em;text-transform:uppercase;margin:0}
.sec{color:#7f8b99;font-size:.8rem;letter-spacing:.06em;text-transform:uppercase;margin:.5rem 0 .3rem}
.panel{background:#12151a;border:1px solid #232a33;border-radius:12px;padding:14px 18px;margin:.4rem 0}
h1{margin-bottom:.2rem!important}
button[data-baseweb="tab"]{font-size:.95rem}
</style>"""
st.markdown(CSS, unsafe_allow_html=True)


def show_html(html, height):
    if hasattr(st, "iframe"):                   # newer Streamlit
        st.iframe(html, height=height)
    else:                                       # older Streamlit (components API)
        components.html(html, height=height)


# ------------------------------------------------------------------ sidebar
with st.sidebar:
    st.markdown("### ⚙️ Engine controls")
    speed = st.slider("Animation speed (crank rev/s)", 0.1, 3.0, 0.5, 0.1)
    rpm = st.slider("Engine speed (rpm)", 800, 6000, 2500, 100)
    thr = st.slider("Throttle (%)", 5, 100, 100, 5)
    adv = st.slider("Spark advance (deg BTDC)", 0, 45, 25)
    afr = st.slider("Air/fuel ratio", 10.0, 18.0, 14.7, 0.1)
    cr = st.slider("Compression ratio", 7.0, 13.0, 10.0, 0.5)
    octane = st.select_slider("Fuel octane (RON)", [87, 91, 95, 98, 102], 95)
    vang = st.slider("V-bank angle (deg)", 45, 110, 90, 5)
    design = studio.design_inputs(vang)
    dkey = tuple(design.items())
    st.markdown("**Cylinders firing**")
    fire = tuple(st.checkbox(f"Cylinder {i+1}", True) for i in range(4))
    cyl_sel = st.selectbox("Energy balance for cylinder", [1, 2, 3, 4]) - 1

R_ = cycle_data(rpm, thr, adv, afr, cr, fire, vang, dkey)
o, lay, eta_id = R_["out"], R_["lay"], R_["eta_id"]

# ------------------------------------------------------------------ header
st.markdown('<p class="eyebrow">AME 310 · Thermodynamics · Virtual lab</p>', unsafe_allow_html=True)
st.title("V4 Engine: Open-System Piston-Cylinders")
st.markdown('<span class="pill">Intermediate</span><span class="pill">Interactive</span>'
            '<span class="pill hot">Live simulation</span>', unsafe_allow_html=True)

tab_sim, tab_live, tab_part, tab_energy, tab_learn, tab_mis = st.tabs(["Simulator", "Live control", "Components", "Energy balance", "Learn", "Missions"])

# ------------------------------------------------------------------ tab 1: simulator
with tab_sim:
    st.markdown(f'<p class="sec">01 · Results · V{vang}° V4 · firing order {"-".join(map(str, lay["order"]))} · '
                f'intervals {" / ".join(f"{g:.0f}" for g in lay["gaps"])}° crank</p>', unsafe_allow_html=True)
    m = st.columns(5)
    m[0].metric("Indicated power", f"{o['power']:.1f} kW"); m[1].metric("Torque", f"{o['torque']:.0f} N·m")
    m[2].metric("IMEP", f"{o['imep']:.1f} bar"); m[3].metric("Indicated efficiency", f"{o['eta']*100:.1f} %")
    m[4].metric("Ideal Otto efficiency", f"{eta_id*100:.1f} %")

    ki = studio.knock(R_, design, rpm, octane)
    k1, k2 = st.columns(2)
    k1.metric("Knock index (1 or more knocks)", f"{ki:.2f}")
    k2.metric("Peak cylinder pressure", f"{max(map(max, R_['rec']['P']))/100:.0f} bar")
    if ki >= 1:
        st.warning("Knock likely. Retard the spark, lower the compression ratio or use higher-octane fuel.")
    payload = dict(R_["rec"], ideal=R_["ideal"], offs=lay["offs"], beta=lay["beta"], order=lay["order"],
                   cr=cr, rpm=rpm, speed=speed, ld=2 * design["rod"] / design["stroke"])
    show_html(ANIM_HTML.replace("__DATA__", json.dumps(payload)), 640)
    st.caption("End view along the crankshaft. Gas colour = temperature; green valve = intake open, red = exhaust open; "
               "gold = combustion. The animation replays one steady-state 720° cycle computed by the open-system model.")

with tab_live:
    st.caption("Open this tab and switch on Run engine. Spark, mixture and design come from the sidebar.")
    studio.live_drive(*studio.torque_map(adv, afr, cr, fire, vang, dkey))
with tab_part:
    studio.component_tab(R_, design, rpm)

# ------------------------------------------------------------------ shared numbers
last_cycle = o["last"]
W_tot = sum(x["W"] for x in last_cycle)
mf_tot = sum(x["mf"] for x in last_cycle)
peakP = max(max(c) for c in R_["rec"]["P"])           # kPa
peakT = max(max(c) for c in R_["rec"]["T"])           # K
spread = max(lay["gaps"]) - min(lay["gaps"])
n_fire = sum(fire)
GAMMA = 1087.0 / 800.0

# ------------------------------------------------------------------ tab 2: energy balance
with tab_energy:
    l = last_cycle[cyl_sel]
    st.markdown(f'<p class="sec">03 · First law · cylinder {cyl_sel+1} · one 720° cycle</p>', unsafe_allow_html=True)
    rows = {"Combustion heat Qcomb": l["Qc"], "Wall loss −Qloss": -l["Ql"], "Gas in +m·h": l["Ein"],
            "Gas out −m·h": -l["Eout"], "Boundary work −W": -l["W"], "Change in internal energy ΔU": l["dU"]}
    c1, c2 = st.columns([3, 2])
    with c1:
        st.markdown("| Term | J |\n|---|---:|\n" + "\n".join(f"| {k} | {v:+.2f} |" for k, v in rows.items()))
        res = l["dU"] - (l["Qc"] - l["Ql"] + l["Ein"] - l["Eout"] - l["W"])
        st.caption(f"ΔU = Qcomb − Qloss + Σm·h(in) − Σm·h(out) − W. Residual {res:.1e} J.")
    with c2:
        short = ["Qcomb", "-Qloss", "+m·h in", "-m·h out", "-W", "dU"]
        st.bar_chart({k: v for k, v in zip(short, rows.values())}, horizontal=True, height=300)

    st.markdown('<p class="sec">04 · Where did the combustion heat go?</p>', unsafe_allow_html=True)
    if l["Qc"] > 1e-6:
        g_net = l["Eout"] - l["Ein"]
        e1, e2, e3, e4 = st.columns(4)
        e1.metric("Useful boundary work", f"{l['W']/l['Qc']*100:.0f} %")
        e2.metric("Lost through the walls", f"{l['Ql']/l['Qc']*100:.0f} %")
        e3.metric("Carried out as net gas enthalpy", f"{g_net/l['Qc']*100:.0f} %")
        e4.metric("Left stored in the gas (ΔU)", f"{l['dU']/l['Qc']*100:.1f} %")
        st.caption("Over a full cycle the gas returns to its starting state, so ΔU is about zero and the other three shares add "
                   "to 100 % of the heat released. The exhaust share is the biggest loss in most engines.")
    else:
        st.info("This cylinder is switched off, so there is no combustion heat. Its work is negative: it only pumps gas.")
    with st.expander("What does each row of the table mean?"):
        st.markdown(
            "- **Qcomb**: heat released by burning the fuel. It is zero until the spark and follows the Wiebe curve.\n"
            "- **−Qloss**: heat conducted through the cylinder walls, h·A·(T − T_wall). Hot gas loses more.\n"
            "- **+m·h in / −m·h out**: energy carried by gas crossing the valves. It is enthalpy (h = c_p·T), not internal "
            "energy, because it includes the flow work needed to push the gas across the boundary.\n"
            "- **−W**: boundary work ∫P dV. Positive W means the gas pushed the piston; the minus sign shows it leaving the system.\n"
            "- **ΔU**: change in stored internal energy over the cycle. It should be about zero in steady running.")

# ------------------------------------------------------------------ tab 3: learn
with tab_learn:
    level = st.radio("Level", ["Beginner", "Technical"], horizontal=True, label_visibility="collapsed")
    st.markdown('<p class="sec">05 · The big idea</p>', unsafe_allow_html=True)
    if level == "Beginner":
        st.markdown("An engine cylinder is like a pump with doors. On the **intake** stroke the piston moves down and pulls in "
                    "air and fuel; on **compression** it squeezes the mixture; a spark starts **power**, where hot gas pushes the "
                    "piston down; and on **exhaust** the piston pushes the burnt gas out. One cycle is two turns of the crankshaft "
                    "(720°). Because gas goes in and out, the cylinder is an *open system*, not a sealed box.")
    else:
        st.markdown("Each cylinder is a control volume. **Mass:** dm/dt = ṁ_in − ṁ_out. **Energy:** "
                    "dU/dt = Q̇_comb − Q̇_loss + Σṁ·c_p·T_up − P·dV/dt, with U = m·c_v·T. Valve flow uses a choked-limited orifice "
                    "equation, combustion follows a Wiebe burn curve, and piston motion comes from slider-crank kinematics. "
                    "Indicated work is W = ∮P dV, so power = W·N/120 for all cylinders at N rpm.")

    t_how, t_thermo, t_plots, t_limits = st.tabs(["How the simulation works", "The thermodynamics", "Reading the plots",
                                                   "Limits and glossary"])

    with t_how:
        st.markdown("The program steps through one crank degree at a time. Each step does the same five jobs for every cylinder.")
        st.markdown("**1. Geometry.** Slider-crank kinematics give the volume at crank angle θ:")
        st.latex(r"V(\theta)=V_c+A_p\left[r(1-\cos\theta)+l-\sqrt{l^2-r^2\sin^2\theta}\right]")
        st.markdown("Here r is the crank radius (half the stroke), l is the rod length and A_p is the piston area. The clearance "
                    "volume V_c comes from the compression ratio you pick. Each time step lasts Δt = Δθ/ω, where ω = 2πN/60.")
        st.markdown("**2. Valves.** Lift follows a sin² curve over the opening period. Flow through the opening is an orifice "
                    "equation, limited at 47 % of the upstream pressure to mimic choking:")
        st.latex(r"\dot m = C_d\,A\sqrt{2\rho_{up}\,\Delta P},\qquad A=\pi d\,L_{valve}")
        st.markdown("Gas moves from high to low pressure, so back-flow into the intake or exhaust happens on its own when the "
                    "valves overlap. The intake manifold pressure is P_atm·(0.15 + 0.85·throttle). The exhaust sits at "
                    "1.1 atm and 850 K.")
        st.markdown("**3. Combustion.** At the spark the fuel mass is fixed as m_trapped/(1 + AFR). The fraction burned follows "
                    "a Wiebe curve over 55° of crank rotation:")
        st.latex(r"x_b=1-\exp\!\left[-5\left(\frac{\theta-\theta_{spark}}{55^\circ}\right)^3\right],\qquad "
                 r"\delta Q_{comb}=m_f\,(0.7\,LHV)(0.95)\min\!\left(1,\tfrac{AFR}{14.7}\right)\delta x_b")
        st.markdown("**4. First-law update.** The gas energy is updated, then temperature and pressure follow from it:")
        st.latex(r"U_{new}=U+\delta Q_{comb}-\delta Q_{loss}+(\dot m_{in}h_{in}-\dot m_{out}h_{out})\Delta t-P\,dV"
                 r"\;\Rightarrow\;T=\frac{U}{m\,c_v},\quad P=\frac{mRT}{V}")
        st.markdown("**5. Record and replay.** The model first runs 4 warm-up cycles so start-up effects die out. It then records "
                    "one steady 720° cycle. The browser animation replays that recording, so the physics runs once in Python "
                    "each time you move a slider, not on every animation frame.")
        st.markdown("**How the V4 firing order is found.** Two crank pins sit 180° apart. A piston is at top dead centre when "
                    "its crank pin points along its bank axis, so tilting a bank by half the V angle shifts that cylinder's phase. "
                    "The program tries every way to assign the cylinders to the two crank revolutions and keeps the one with the "
                    "most even firing intervals.")

    with t_thermo:
        st.markdown("#### Why an open system?")
        st.markdown("A closed system has a fixed mass. A cylinder gains mass at intake and loses it at exhaust, so we use a "
                    "**control volume**. The first law for a control volume, ignoring kinetic and potential energy, is:")
        st.latex(r"\frac{dU_{cv}}{dt}=\dot Q-\dot W+\sum \dot m_{in}h_{in}-\sum \dot m_{out}h_{out}")
        st.markdown("Each term is a rate in watts. Heat comes from combustion (in) and wall loss (out). Work is the piston "
                    "boundary work P dV/dt. The flow terms use **enthalpy** h = u + Pv. The Pv part is flow work: the energy "
                    "needed to push a gas parcel into or out of the cylinder.")
        st.markdown("#### The gas model")
        st.markdown(f"Air is an ideal gas with constant c_v = 800 J/kg·K and c_p = 1087 J/kg·K. That gives R = c_p − c_v = 287 "
                    f"J/kg·K and γ = c_p/c_v = **{GAMMA:.3f}**. Real air at room temperature has γ = 1.4, but hot burnt gas has "
                    "a lower value, so a single smaller γ is a fair compromise for the whole cycle.")
        st.latex(r"u=c_vT,\qquad h=c_pT,\qquad PV=mRT")
        st.markdown("#### Work and the P-V diagram")
        st.markdown("Boundary work is the area enclosed on the P-V diagram. The big loop from compression, combustion and "
                    "expansion is positive work. The small loop from intake and exhaust is usually negative and is called the "
                    "**pumping loss**. Throttling makes that small loop larger.")
        st.latex(r"W_{net}=\oint P\,dV,\qquad \text{IMEP}=\frac{W_{net}}{V_d},\qquad \text{Power}=\frac{W_{net}\,N}{120}")
        st.markdown("The factor 120 appears because a four-stroke engine completes one cycle every two revolutions, so there "
                    "are N/120 cycles per second.")
        st.markdown("#### The ideal Otto cycle (the dashed curve)")
        st.markdown("The air-standard Otto cycle uses four idealised steps: isentropic compression, constant-volume heat addition, "
                    "isentropic expansion and constant-volume heat rejection. It has no valves, no heat loss and instant burning. "
                    "Its efficiency depends only on the compression ratio:")
        st.latex(r"\eta_{Otto}=1-\frac{1}{CR^{\gamma-1}}")
        st.markdown("#### Why the real engine does worse")
        st.markdown("- Combustion takes time, so some heat is released after the piston has started down.\n"
                    "- The walls take heat that could have become work.\n"
                    "- Hot gas leaves through the exhaust valve with its enthalpy still in it.\n"
                    "- Moving gas through the valves costs pumping work.\n"
                    "- Combustion is not complete, which is the 0.95 factor, and the 0.7 factor on the fuel heating value stands "
                    "in for dissociation and real-gas effects.")
        st.markdown("#### The second law sets the ceiling")
        st.markdown("No heat engine can beat the Carnot efficiency between its hottest and coldest temperatures. The ladder below "
                    "uses this run's live numbers. Each step down is a real, nameable loss.")
        lad1, lad2, lad3 = st.columns(3)
        lad1.metric("Carnot limit", f"{(1 - 300.0 / peakT) * 100:.0f} %", help=f"1 − 300 K / {peakT:.0f} K (peak gas temperature)")
        lad2.metric("Ideal Otto", f"{eta_id * 100:.1f} %", help="Depends only on CR and γ")
        lad3.metric("This simulation", f"{o['eta'] * 100:.1f} %", help="Indicated efficiency from the open-system model")
        st.markdown("#### Your numbers, step by step")
        st.markdown("These come from the run on the Simulator tab, so they change when you move the sliders.")
        st.latex(rf"W_{{net}}=\sum_{{4\ cyl}} \oint P\,dV = {W_tot:,.0f}\ \text{{J per cycle}}")
        st.latex(rf"\text{{Power}}=\frac{{{W_tot:,.0f}\times {rpm}}}{{120}}={o['power']:.1f}\ \text{{kW}}")
        st.latex(rf"\text{{IMEP}}={o['imep']:.2f}\ \text{{bar}},\qquad \text{{Torque}}=\frac{{\text{{Power}}}}{{\omega}}={o['torque']:.0f}\ \text{{N·m}}")
        st.latex(rf"\eta=\frac{{W_{{net}}}}{{m_f\,LHV}}=\frac{{{W_tot:,.0f}}}{{{mf_tot*1000:.3f}\ \text{{g}}\times 44\ \text{{MJ/kg}}}}={o['eta']*100:.1f}\%")

    with t_plots:
        st.markdown("**Cylinder pressure.** Each coloured line is one cylinder. The tall spike is the power stroke, right after "
                    "the spark near top dead centre. The spikes are spaced by the firing intervals, so changing the V angle "
                    "moves them. The low flat parts are intake and exhaust.")
        st.markdown("**P-V diagram (cylinder 1).** The orange loop is the real open-system cycle. The dashed blue loop is the "
                    "ideal Otto cycle. The area inside each loop is work, so the dashed loop being bigger shows the losses at a glance.")
        st.markdown("**Gas temperature.** Temperature rises during compression, jumps when the charge burns, then falls during "
                    "expansion and exhaust blowdown. The peak sets how much heat the walls take.")
        st.markdown("**Trapped mass.** The mass climbs while the intake valve is open and drops when the exhaust valve opens. "
                    "Small wiggles where both valves are open are valve overlap and back-flow. More mass trapped means more "
                    "air and fuel, which means more work.")
        st.markdown("**Stroke chips.** Under the animation, each cylinder shows its stroke. Notice that no two cylinders are "
                    "in the power stroke at the same time in a 90° V4. Their power strokes are 90 to 270° apart.")

    with t_limits:
        st.markdown("#### What this model does not include")
        st.markdown("- Constant specific heats; real c_v and c_p rise with temperature.\n"
                    "- Air only: no change in gas composition during or after combustion.\n"
                    "- Fixed intake and exhaust conditions, so no manifold pressure waves.\n"
                    "- Constant wall temperature and heat-transfer coefficient.\n"
                    "- No knock model. The peak pressure shown in the missions is a stand-in for knock risk.\n"
                    "- Indicated values only: no friction, so results are higher than brake output.")
        st.markdown("#### Glossary")
        st.markdown("- **TDC / BDC**: top and bottom dead centre, the ends of piston travel.\n"
                    "- **BTDC**: degrees before top dead centre, used for spark advance.\n"
                    "- **CR**: compression ratio, (V_d + V_c)/V_c.\n"
                    "- **AFR**: air-fuel ratio by mass. 14.7 is stoichiometric for petrol.\n"
                    "- **LHV**: lower heating value, the heat released per kg of fuel.\n"
                    "- **IMEP**: indicated mean effective pressure, net work per cycle divided by displacement.\n"
                    "- **Enthalpy**: h = u + Pv, the energy a flowing gas carries.\n"
                    "- **Control volume**: a fixed region of space that mass can cross.\n"
                    "- **Pumping loss**: work spent moving gas in and out of the cylinder.")

# ------------------------------------------------------------------ tab 4: missions
ctx = dict(power=o["power"], torque=o["torque"], eta=o["eta"] * 100, rpm=rpm, thr=thr, adv=adv, afr=afr, cr=cr,
           vang=vang, nfire=n_fire, peakP=peakP, spread=spread)
MISSIONS = [
    dict(name="Power play", level="Easy", goal="At least 70 kW at 5000 rpm or below.",
         test=lambda c: c["power"] >= 70 and c["rpm"] <= 5000,
         now=lambda c: f"{c['power']:.1f} kW at {c['rpm']} rpm",
         hint="Power is torque times speed, so raise the rpm."),
    dict(name="Idle", level="Easy", goal="At 1000 rpm or below, throttle 20 % or less, all 4 firing, efficiency at least 14 %.",
         test=lambda c: c["rpm"] <= 1000 and c["thr"] <= 20 and c["nfire"] == 4 and c["eta"] >= 14,
         now=lambda c: f"{c['rpm']} rpm, {c['thr']} % throttle, {c['eta']:.1f} % efficient",
         hint="Close the throttle and lower the speed. Low manifold pressure makes the pumping loop bigger."),
    dict(name="Smooth runner", level="Easy", goal="Make the gap between the longest and shortest firing interval 100° or less.",
         test=lambda c: c["spread"] <= 100,
         now=lambda c: f"V{c['vang']}°, spread {c['spread']:.0f}°",
         hint="Check the firing intervals on the Simulator tab. A narrow V angle spaces the power strokes more evenly."),
    dict(name="Efficiency", level="Medium", goal="At least 35 % with all 4 firing and at least 15 kW.",
         test=lambda c: c["power"] >= 15 and c["eta"] >= 35 and c["nfire"] == 4,
         now=lambda c: f"{c['eta']:.1f} %, {c['power']:.1f} kW",
         hint="Raise the compression ratio. The ideal Otto efficiency depends on it."),
    dict(name="Cruise control", level="Medium", goal="Throttle 40 % or less, at least 2000 rpm, efficiency 28 % or more and at least 10 kW.",
         test=lambda c: c["thr"] <= 40 and c["rpm"] >= 2000 and c["eta"] >= 28 and c["power"] >= 10,
         now=lambda c: f"{c['thr']} % throttle, {c['rpm']} rpm, {c['eta']:.1f} %, {c['power']:.1f} kW",
         hint="Part throttle costs pumping work. Offset it with a higher compression ratio and well-timed spark."),
    dict(name="Lean machine", level="Medium", goal="Air-fuel ratio 17 or leaner with efficiency at least 35 % and all 4 firing.",
         test=lambda c: c["afr"] >= 17 and c["eta"] >= 35 and c["nfire"] == 4,
         now=lambda c: f"AFR {c['afr']:.1f}, {c['eta']:.1f} %",
         hint="Lean mixtures keep their efficiency but lose power. Pair the lean mixture with a high compression ratio."),
    dict(name="Torque wrench", level="Medium", goal="At least 185 N·m with all 4 firing.",
         test=lambda c: c["torque"] >= 185 and c["nfire"] == 4,
         now=lambda c: f"{c['torque']:.0f} N·m",
         hint="Torque follows IMEP, which peaks at mid speed. Try about 2000 rpm and a high compression ratio."),
    dict(name="Cylinder cut-out", level="Hard", goal="Exactly 3 firing, at least 40 kW at 33 % or better.",
         test=lambda c: c["nfire"] == 3 and c["power"] >= 40 and c["eta"] >= 33,
         now=lambda c: f"{c['nfire']} firing, {c['power']:.1f} kW, {c['eta']:.1f} %",
         hint="With one cylinder off you need more speed to make up the power, but not so much that efficiency falls."),
    dict(name="Knock watch", level="Hard", goal="Peak pressure 7000 kPa or less while efficiency stays at 35 % or more, all 4 firing.",
         test=lambda c: c["peakP"] <= 7000 and c["eta"] >= 35 and c["nfire"] == 4,
         now=lambda c: f"peak {c['peakP']:.0f} kPa, {c['eta']:.1f} %",
         hint="A high compression ratio raises efficiency and peak pressure together. Retarding the spark lowers the peak."),
    dict(name="Pressure budget", level="Hard", goal="Peak pressure 5000 kPa or less while making at least 60 kW.",
         test=lambda c: c["peakP"] <= 5000 and c["power"] >= 60,
         now=lambda c: f"peak {c['peakP']:.0f} kPa, {c['power']:.1f} kW",
         hint="Get your power from speed, not from squeezing the gas harder."),
    dict(name="Redline", level="Hard", goal="At least 88 kW at 5500 rpm or more.",
         test=lambda c: c["power"] >= 88 and c["rpm"] >= 5500,
         now=lambda c: f"{c['power']:.1f} kW at {c['rpm']} rpm",
         hint="Every lever helps here: top speed, full throttle, high compression ratio and the best spark timing."),
    dict(name="Limp home", level="Hard", goal="Exactly 2 cylinders firing and at least 35 kW.",
         test=lambda c: c["nfire"] == 2 and c["power"] >= 35,
         now=lambda c: f"{c['nfire']} firing, {c['power']:.1f} kW",
         hint="Half the engine needs near-maximum speed and compression."),
]
stock = design == studio.STOCK
results = [stock and m["test"](ctx) for m in MISSIONS]
with tab_mis:
    if not stock:
        st.info("Missions use the stock engine. Reset the design studio (reload the page) to score them.")
    st.markdown('<p class="sec">06 · Lab missions</p>', unsafe_allow_html=True)
    st.progress(sum(results) / len(MISSIONS), text=f"{sum(results)} of {len(MISSIONS)} complete")
    if all(results):
        st.success("Every mission is complete. You have tuned this engine across the whole design space.")
    for lvl in ("Easy", "Medium", "Hard"):
        idxs_l = [i for i, m in enumerate(MISSIONS) if m["level"] == lvl]
        st.markdown(f'<p class="sec">{lvl} · {sum(results[i] for i in idxs_l)} of {len(idxs_l)} done</p>', unsafe_allow_html=True)
        cols = st.columns(2)
        for k, i in enumerate(idxs_l):
            m = MISSIONS[i]
            with cols[k % 2].container(border=True):
                st.markdown(f"{'✅' if results[i] else '🎯'} **{m['name']}**")
                st.caption(m["goal"])
                st.markdown(f"Now: {m['now'](ctx)}")
                if not results[i]:
                    st.caption(f"Hint: {m['hint']}")
    st.caption("Missions are checked on the current slider settings, so they update as you change them.")