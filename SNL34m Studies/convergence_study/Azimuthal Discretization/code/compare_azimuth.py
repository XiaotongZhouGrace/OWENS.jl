"""Azimuthal verification at fixed time step and vertical resolution."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()
out=Path(__file__).resolve().parents[1]/"results"
def save(name,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
def analyze(level,dt):
    folder=out/level
    x=np.loadtxt(folder/"baseline.csv",delimiter=",",skiprows=1)
    t=x[:,0]
    z=x[:,1]/(2*np.pi)
    assert x.shape==(round(300/dt),12) and np.isfinite(x).all()
    assert np.allclose(t,np.arange(1,len(t)+1)*dt) and np.all(np.diff(z)>0)
    assert np.allclose(x[:,2],36.75) and np.allclose(x[:,11],x[:,8]*x[:,9]*np.pi/30)
    n=int(z[-1])
    a,m,b=np.interp([n-34,n-17,n],z,t)
    assert a>=240
    def window(v,s=a,e=b):
        ts=np.r_[s,t[(t>s)&(t<e)],e]
        return ts,np.interp(ts,t,v)
    def avg(v,s=a,e=b):
        ts,y=window(v,s,e)
        return np.diff(ts)@(y[1:]+y[:-1])/(2*(e-s))
    def rms(v):
        return np.sqrt(avg((v-avg(v))**2))
    p=x[:,11]
    q=np.loadtxt(folder/"coupling.csv",delimiter=",",skiprows=1)
    q=q[q[:,0]<=300+1e-8]
    idx=np.flatnonzero((np.diff(q[:,0])==0)&(np.diff(np.floor(q[:,1]))!=0))
    ev=np.unique(q[idx,0])
    offset=q[:,3]-np.ceil(q[:,1])
    stats=dict(level=level,dt_s=dt,n_samples=len(t),ntheta={"A1":30,"A2":60,"A3":120}[level],Nslices=35,
              first_turn=n-33,last_turn=n,start_s=a,stop_s=b,rotor_mean_rpm=avg(x[:,3]),
              first17_kW=avg(p,a,m),last17_kW=avg(p,m,b),split_kW=abs(avg(p,a,m)-avg(p,m,b)),
              crossing_steps_after_100s=len(ev),max_abs_step_offset=max(abs(offset)),
              offset_at_end=offset[-1])
    metrics=dict(aero_power_kW=avg(x[:,7]),shaft_power_kW=avg(p),
               aero_torque_kNm=avg(x[:,6]),aero_torque_rms_ac_kNm=rms(x[:,6]),
               curvature_rms_per_m=np.sqrt(avg(x[:,5]**2)),curvature_peak_abs_per_m=max(abs(window(x[:,5])[1])),
               curvature_rms_ac_per_m=rms(x[:,5]),shaft_power_rms_ac_kW=rms(p))
    with (folder/"equivalent_ranges.csv").open() as f:
        metrics.update({k:float(v) for k,v in next(csv.DictReader(f)).items()})
    assert np.isfinite(list(metrics.values())).all()
    print(stats,metrics)
    return stats,metrics,[dict(level=level,time_s=v) for v in ev]
if __name__=="__main__":
    data=[analyze(k,h) for k,h in zip(("A1","A2","A3"),(.0125,.0125,.0125))]
    assert len({s["last_turn"] for s,_,_ in data})==1
    save("summary.csv",[{**s,**v} for s,v,_ in data])
    events=[r for _,_,e in data for r in e]
    if events:save("crossings.csv",events)
    names=["Aerodynamic Power","Generator Shaft Power","Aerodynamic Torque","Torque Fluctuation RMS",
           "Blade Curvature RMS","Peak Absolute Curvature","Curvature Fluctuation RMS","Shaft Power Fluctuation RMS",
           "Driveshaft Torque DEL","Equivalent Curvature Range"]
    tests=[]
    for key,label,limit in zip(data[0][1],names,[.5,.5,.5,1,1,1,1,1,2,2]):
        x,y,z=[v[key] for _,v,_ in data]
        e1,e2=100*abs((x-y)/y),100*abs((y-z)/z)
        trend="monotonic" if (x-y)*(y-z)>0 else "nonmonotonic"
        tests.append(dict(metric=key,A1=x,A2=y,A3=z,A1_A2_pct=e1,A2_A3_pct=e2,
                          screening_limit_pct=limit,within_limit=e2<limit,trend=trend,
                          shrinking_change=abs(y-z)<abs(x-y)))
    save("changes.csv",tests)
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(figsize=(8,4.8),layout="constrained")
    for key,color,sym,lab in [("A1_A2_pct","#CA561C","o","A1 to A2"),("A2_A3_pct","#126694","s","A2 to A3")]:
        ax.scatter([max(r[key],1e-8) for r in tests],range(len(names)),color=color,marker=sym,label=lab,s=44)
    ax.set_xscale("log")
    ax.set_yticks(range(len(names)),names)
    ax.invert_yaxis()
    ax.set_xlabel("Absolute Relative Change (%)")
    ax.grid(axis="y",color=".9")
    ax.set_axisbelow(True)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1),ncol=2,frameon=False)
    fig.savefig(out/"azimuthal.png",dpi=450)
