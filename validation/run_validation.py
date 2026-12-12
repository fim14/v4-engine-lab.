"""Reproduces the validation and investigation numbers/figures in the report.
Run from the repository root:  python validation/run_validation.py   (about 1-2 minutes)
Needs: numpy, matplotlib, streamlit (the model is imported from app.py)."""
import sys, json, math, time
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE/'output'; (OUT/'figs').mkdir(parents=True,exist_ok=True)
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
src=open(HERE.parent/'app.py').read().split("# ------------------------------------------------------------------ page")[0]
ns={}; exec(src,ns)
cd=ns['cycle_data']; Cyl=ns['Cylinder']; lay4=ns['v4_layout']
plt.rcParams.update({"font.family":"serif","font.size":9,"axes.grid":True,"grid.alpha":.3})
F4=(True,)*4
def run(rpm=2500,thr=100,adv=25,afr=14.7,cr=10.0,fire=F4,vang=90):
    return cd(rpm,thr,adv,afr,cr,fire,vang)['out']
R={}
# ---------------- validation 1: energy & mass conservation over a cycle ----------------
def engine_cycle(rpm,thr,adv,afr,cr,fire,vang,dstep=1.0):
    q=dict(adv=adv,afr=afr,cr=cr,fire=list(fire)); lay=lay4(vang)
    cyls=[Cyl(i,lay['offs'][i],q) for i in range(4)]; w=rpm*math.pi/30; pm=101325*(0.15+0.85*thr/100); thg=0.0
    n=int(round(720/dstep))
    for _ in range(4*n):
        thg=(thg+dstep)%720
        for c in cyls: c.step(thg,dstep,w,pm)
    m0=[c.m for c in cyls]; U0=[c.m*ns['CV']*c.T for c in cyls]; flow=[0.0]*4
    acc=[dict(Qc=0,Ql=0,Ein=0,Eout=0,W=0) for _ in range(4)]
    for _ in range(n):
        thg=(thg+dstep)%720
        for c in cyls:
            before=(c.Qc,c.Ql,c.Ein,c.Eout,c.W)
            c.step(thg,dstep,w,pm)
            dt=math.radians(dstep)/w; flow[c.n]+=(c.mi-c.mo)*dt
    out=ns['engine_outputs'](cyls,rpm)
    return cyls,m0,U0,flow,out
val=[]
pts=[("2500 rpm, full throttle",dict(rpm=2500)),("800 rpm idle, 15% throttle",dict(rpm=800,thr=15)),("6000 rpm, full throttle",dict(rpm=6000)),
     ("4000 rpm, 3 cylinders firing",dict(rpm=4000,fire=(True,True,True,False))),("3000 rpm, lean AFR 17",dict(rpm=3000,afr=17.0))]
for name,kw in pts:
    cyls,m0,U0,flow,out=engine_cycle(**{**dict(rpm=2500,thr=100,adv=25,afr=14.7,cr=10.0,fire=F4,vang=90),**kw})
    worst_m=max(abs((c.m-m0[i])-flow[i])/max(abs(flow[i]),c.m) for i,c in enumerate(cyls))
    worst_e=0;worstE_rel=0
    for l in out['last']:
        res=abs(l['dU']-(l['Qc']-l['Ql']+l['Ein']-l['Eout']-l['W'])); worst_e=max(worst_e,res)
        worstE_rel=max(worstE_rel,res/max(abs(l['Qc']),abs(l['Ein']),1.0))
    val.append(dict(case=name,mass_rel_err=worst_m,energy_res_J=worst_e,energy_rel=worstE_rel,power=out['power'],eta=out['eta']))
R['conservation']=val
# ---------------- validation 2: isentropic compression vs analytical (valves closed, no heat loss) --------------
def isentropic(d):
    ns['HW']=0.0; old=ns['valve_lift']; ns['valve_lift']=lambda th,o,du: 0.0
    q=dict(adv=0,afr=14.7,cr=10.0,fire=[False]*4); c=Cyl(0,0,q)
    c.th=180.0; c.V=c.vol(180.0); c.T=300.0; c.m=101325*c.V/(287*300.0); c.P=101325.0; P1=c.P; T1=c.T; V1=c.V
    n=int(round(180/d)); w=2500*math.pi/30
    for k in range(n): c.step(180.0+d*(k+1),d,w,101325.0)
    g=ns['CP']/ns['CV']; rv=V1/c.V
    ns['HW']=300.0; ns['valve_lift']=old
    return dict(d=d,P_err=abs(c.P-P1*rv**g)/(P1*rv**g),T_err=abs(c.T-T1*rv**(g-1))/(T1*rv**(g-1)),Pnum=c.P,Pexact=P1*rv**g)
R['isentropic']=[isentropic(d) for d in (4,2,1,0.5,0.25,0.125)]
# ---------------- validation 3: step-size convergence of engine outputs ----------------
conv=[]
for d in (4,2,1,0.5,0.25):
    t=time.time(); *_,out=engine_cycle(2500,100,25,14.7,10.0,F4,90,d); conv.append(dict(d=d,power=out['power'],eta=out['eta'],imep=out['imep']))
ref=conv[-1]
for c in conv: c['dP']=abs(c['power']-ref['power'])/ref['power']
R['convergence']=conv
# ---------------- investigations ----------------
def sweep(key,vals,**kw):
    res=[]
    for v in vals:
        o=run(**{**kw,key:v}); res.append((v,o['power'],o['torque'],o['imep'],o['eta']))
    return np.array(res)
inv={}
inv['speed']=sweep('rpm',range(800,6001,400))
inv['thr']=sweep('thr',range(10,101,10))
inv['cr']=sweep('cr',[7,8,9,10,11,12,13])
inv['adv']=sweep('adv',range(0,46,5))
inv['afr']=sweep('afr',[10,11,12,13,14,14.7,15.5,16.5,17.5])
cut=[]
for n,f in ((4,F4),(3,(True,True,True,False)),(2,(True,False,True,False)),(1,(True,False,False,False))):
    o=run(fire=f); cut.append((n,o['power'],o['torque'],o['imep'],o['eta']))
inv['cut']=np.array(cut)
vg=[]
for v in range(45,111,5):
    L=lay4(v); o=run(vang=v); vg.append(dict(v=v,order='-'.join(map(str,L['order'])),gaps=L['gaps'],power=o['power']))
R['vangle']=vg
R['inv']={k:v.tolist() for k,v in inv.items()}
R['base']=dict(power=run()['power'],torque=run()['torque'],imep=run()['imep'],eta=run()['eta'])
# ---------------- mission feasibility ----------------
m2=None
for cr in (13,12.5,12,11.5):
    for afr in (14.7,15.5,16,16.5,17):
        for adv in (20,25,30,35):
            o=run(cr=cr,afr=afr,adv=adv)
            if o['eta']>=0.35 and o['power']>=15 and (m2 is None or o['eta']>m2[3]): m2=(cr,afr,adv,o['eta'],o['power'])
m3=None
for rpm in range(3000,5001,250):
    o=run(rpm=rpm,fire=(True,True,True,False))
    if o['power']>=40 and o['eta']>=0.33: m3=(rpm,o['power'],o['eta']); break
R['missions']=dict(m1=run(rpm=5000)['power'],m2=m2,m3=m3)
json.dump(R,open(OUT/'results.json','w'),indent=1,default=float)
# ---------------- figures ----------------
def two(ax,x,y1,y2,l1,l2,c1="C0",c2="C3"):
    ax.plot(x,y1,"o-",color=c1,ms=3,label=l1); ax.set_ylabel(l1,color=c1)
    b=ax.twinx(); b.plot(x,y2,"s--",color=c2,ms=3); b.set_ylabel(l2,color=c2); b.grid(False)
fig,ax=plt.subplots(1,3,figsize=(9,2.8))
s=inv['speed']; ax[0].plot(s[:,0],s[:,1],"o-",ms=3); ax[0].set(xlabel="Engine speed (rpm)",ylabel="Indicated power (kW)")
ax[1].plot(s[:,0],s[:,2],"o-",ms=3,color="C2"); ax[1].set(xlabel="Engine speed (rpm)",ylabel="Torque (N·m)")
ax[2].plot(s[:,0],s[:,4]*100,"o-",ms=3,color="C3"); ax[2].set(xlabel="Engine speed (rpm)",ylabel="Indicated efficiency (%)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv1_speed.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); t=inv['thr']
two(ax[0],t[:,0],t[:,1],t[:,4]*100,"Power (kW)","Efficiency (%)"); ax[0].set_xlabel("Throttle (%)")
ax[1].plot(t[:,0],t[:,3],"o-",ms=3,color="C1"); ax[1].set(xlabel="Throttle (%)",ylabel="IMEP (bar)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv2_throttle.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); c=inv['cr']
ideal=[(1-x**(1-ns['GAM']))*100 for x in c[:,0]]
ax[0].plot(c[:,0],c[:,4]*100,"o-",ms=3,label="Simulated (open system)"); ax[0].plot(c[:,0],ideal,"k--",label="Ideal Otto (closed)"); ax[0].set(xlabel="Compression ratio",ylabel="Indicated efficiency (%)"); ax[0].legend(fontsize=7)
ax[1].plot(c[:,0],c[:,1],"o-",ms=3,color="C2"); ax[1].set(xlabel="Compression ratio",ylabel="Indicated power (kW)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv3_cr.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); a=inv['adv']
ax[0].plot(a[:,0],a[:,1],"o-",ms=3); ax[0].set(xlabel="Spark advance (° BTDC)",ylabel="Indicated power (kW)")
ax[1].plot(a[:,0],a[:,4]*100,"o-",ms=3,color="C3"); ax[1].set(xlabel="Spark advance (° BTDC)",ylabel="Indicated efficiency (%)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv4_spark.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); f=inv['afr']
ax[0].plot(f[:,0],f[:,1],"o-",ms=3); ax[0].axvline(14.7,color="gray",ls=":"); ax[0].set(xlabel="Air/fuel ratio",ylabel="Indicated power (kW)")
ax[1].plot(f[:,0],f[:,4]*100,"o-",ms=3,color="C3"); ax[1].axvline(14.7,color="gray",ls=":"); ax[1].set(xlabel="Air/fuel ratio",ylabel="Indicated efficiency (%)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv5_afr.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); k=inv['cut']
ax[0].bar(k[:,0].astype(int).astype(str),k[:,1],color="C0"); ax[0].set(xlabel="Cylinders firing",ylabel="Indicated power (kW)")
ax[1].bar(k[:,0].astype(int).astype(str),k[:,4]*100,color="C3"); ax[1].set(xlabel="Cylinders firing",ylabel="Indicated efficiency (%)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/inv6_cutout.png",dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(9,2.8)); i=R['isentropic']
ax[0].loglog([x['d'] for x in i],[x['P_err'] for x in i],"o-",label="pressure"); ax[0].loglog([x['d'] for x in i],[x['T_err'] for x in i],"s--",label="temperature")
ax[0].set(xlabel="Crank step (deg)",ylabel="Relative error vs isentropic"); ax[0].legend(fontsize=7)
cv=R['convergence']; ax[1].semilogx([x['d'] for x in cv],[x['power'] for x in cv],"o-"); ax[1].set(xlabel="Crank step (deg)",ylabel="Indicated power (kW)")
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/val_convergence.png",dpi=200); plt.close()
rec=cd(2500,100,25,14.7,10.0,F4,90); r=rec['rec']; th=np.arange(720)
fig,ax=plt.subplots(1,2,figsize=(9,3))
for n in range(4): ax[0].plot(th,r['P'][n],label=f"Cyl {n+1}",lw=1)
ax[0].set(xlabel="Crank angle (deg)",ylabel="Cylinder pressure (kPa)"); ax[0].legend(fontsize=7,ncol=4)
ax[1].plot(r['V'][0],r['P'][0],label="Open system (cyl 1)"); ax[1].plot(rec['ideal']['V'],rec['ideal']['P'],"k--",label="Ideal closed Otto"); ax[1].set(xlabel="Volume (L)",ylabel="Pressure (kPa)"); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(str(OUT/"figs")+"/base_pv.png",dpi=200); plt.close()
print(json.dumps({k:R[k] for k in ('conservation','isentropic','convergence','missions','base')},default=float)[:2500])
