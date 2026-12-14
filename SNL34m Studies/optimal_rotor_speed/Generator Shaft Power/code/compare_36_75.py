"""Compare DMS/ROM discretizations using identical whole-revolution statistics."""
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
out=Path(__file__).resolve().parents[1]/"results"/"validation_36.75"
def save(name,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
def analyze(case,bins,dt):
    folder=out/case
    x=np.loadtxt(folder/"baseline.csv",skiprows=1,delimiter=",")
    t=x[:,0]
    assert x.shape==(round(300/dt),12) and np.isfinite(x).all()
    assert np.allclose(t,np.arange(1,len(t)+1)*dt) and np.allclose(x[:,2],36.75)
    assert np.allclose(x[:,11],x[:,8]*x[:,9]*np.pi/30)
    z=x[:,1]/(2*np.pi)
    assert np.all(np.diff(z)>0)
    end=int(z[-1])
    b=np.interp(np.arange(1,end+1),z,t)
    def avg(y,s,e):
        u=np.r_[s,t[(t>s)&(t<e)],e]
        a=np.interp(u,t,y)
        return np.diff(u)@(a[1:]+a[:-1])/2/(e-s)
    p=x[:,11]
    pc=np.array([avg(p,s,e) for s,e in zip(b,b[1:])])
    ac=np.array([avg(x[:,7],s,e) for s,e in zip(b,b[1:])])
    tc=(b[1:]+b[:-1])/2
    q=np.loadtxt(folder/"coupling.csv",delimiter=",",skiprows=1)
    starts=np.r_[0,np.where(np.diff(q[:,0])!=0)[0]+1]
    events=[]
    for i,j in zip(starts,np.r_[starts[1:],len(q)]):
        group=q[i:j]
        if np.ptp(np.floor(group[:,1]))>0:
            events.append(dict(case=case,time_s=q[i,0],min_bin=group[:,1].min(),max_bin=group[:,1].max(),
                 min_torque_kNm=group[:,2].min(),max_torque_kNm=group[:,2].max(),swing_kNm=np.ptp(group[:,2]),
                 min_step=group[:,3].min(),max_step=group[:,3].max()))
    s,m,e=b[-35],b[-18],b[-1]
    assert s>=240
    late=(tc>240)
    # Compare each torque against the same phase one full revolution earlier.
    residual=x[:,6]-np.interp(z-1,z,x[:,6])
    peak=np.argmax(np.where(t>=180,abs(residual),-1))
    summary=dict(case=case,ntheta=bins,dt_s=dt,records=len(t),last_revolution=end,
        start_s=s,stop_s=e,shaft_34_kW=avg(p,s,e),first17_kW=avg(p,s,m),last17_kW=avg(p,m,e),
        previous34_kW=avg(p,b[-69],s),aero_34_kW=avg(x[:,7],s,e),last34_range_kW=np.ptp(pc[-34:]),
        peak_phase_difference_kNm=abs(residual[peak]),peak_time_s=t[peak],
        boundary_crossing_steps=len(events),max_boundary_swing_kNm=max([ev["swing_kNm"] for ev in events]+[0]))
    return summary,events,tc,pc,ac,t,residual
if __name__=="__main__":
    configs=[("reference",30,0.05),("A",30,0.025),("B",60,0.025)]
    rows,events,means=[],[],[]
    plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(2,1,figsize=(7.4,5.8),layout="constrained")
    for cfg,col in zip(configs,["#C64E12","#1266a3","#009675"]):
        case,bins,dt=cfg
        s,ev,tc,pc,ac,t,dq=analyze(*cfg)
        rows.append(s)
        events.extend(ev)
        means.extend(dict(case=case,rev_start=i+1,mid_s=mid,shaft_kW=h,aero_kW=a) for i,(mid,h,a) in enumerate(zip(tc,pc,ac)))
        label=f"{case.title()} ({bins}, {dt} s)"
        use=t>=180
        ax[0].plot(t[use],dq[use],lw=1,color=col,label=label)
        use=tc>=180
        ax[1].plot(tc[use],pc[use],lw=1.3,color=col,label=label)
    for a in ax:
        a.set_xlim(180,300)
        a.set_xlabel("Time (s)")
        a.grid(axis="y",color=".91")
    ax[0].set_ylabel("Torque Difference (kN m)")
    ax[0].set_title("(a) Aerodynamic Torque Change at Equal Azimuth One Turn Apart",loc="left",fontsize=10)
    ax[1].set_ylabel("Shaft Power (kW)")
    ax[1].set_title("(b) Mean Generator Shaft Power per Revolution",loc="left",fontsize=10)
    ax[0].legend(ncol=3,frameon=False,fontsize=9,loc="lower center",bbox_to_anchor=(.5,1.14))
    save("summary.csv",rows)
    if events: save("coupling_events.csv",events)
    save("revolution_means.csv",means)
    fig.savefig(out/"validation.png",dpi=400)

