"""Evaluate 37.5 rpm startup variants and full-revolution means from OWENS."""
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
out = Path(__file__).resolve().parents[1] / "results/diagnosis_37.5"
def read(p):
    return np.genfromtxt(p/"baseline.csv", delimiter=",", names=True)
def save(name,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
x = read(out)
t=x["time_s"]
assert np.allclose(t, np.arange(1,6001)*0.05)
r=x["actual_rpm"]
g=x["generator_rpm"]
p=x["generator_mechanical_power_kW"]
a=x["aerodynamic_power_kW"]
assert np.allclose(p,g*np.pi/30*x["generator_torque_kNm"])
z=x["azimuth_rad"]/(2*np.pi)
assert np.all(np.diff(z)>0)
times=np.interp(np.arange(1,int(z[-1])+1),z,t)
def avg(v,s,e):
    b=np.r_[s,t[(t>s)&(t<e)],e]
    y=np.interp(b,t,v)
    return np.dot(np.diff(b),y[:-1]+y[1:])/2/(e-s)
def cycles(v):
    return np.array([avg(v,s,e) for s,e in zip(times,times[1:])])
pc,ac=cycles(p),cycles(a)
tc=(times[1:]+times[:-1])/2
save("revolution_means.csv",[dict(start_s=s,end_s=e,shaft_kW=h,aero_kW=j) for s,e,h,j in zip(times,times[1:],pc,ac)])
rows=[]
for end in (60,120,180,240,300):
    k=np.searchsorted(times,end,side="right")-1
    s,m,e=times[[k-34,k-17,k]]
    mask=(t>=s)&(t<=e)
    rows.append(dict(window_end_s=end,start_s=s,stop_s=e,shaft_34rev_kW=avg(p,s,e),
        first17_kW=avg(p,s,m),last17_kW=avg(p,m,e),aero_34rev_kW=avg(a,s,e),
        rotor_rpm=avg(r,s,e),gen_rpm_sd=np.std(g[mask]),shaft_kW_sd=np.std(p[mask]),
        revolution_power_range_kW=np.ptp(pc[k-34:k])))
    print(np.round(list(rows[-1].values()),4))
save("stability.csv",rows)
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(3,1,figsize=(7.4,7.5),layout="constrained")
blue,red,green="#156295","#cf5316","#168573"
startup=[]
for name,y,color in [("Baseline",x[:200],blue),("Speed Matched",read(out/"matched_speed"),red),
                    ("Speed and Torque Matched",read(out/"matched_speed_preload"),green)]:
    u=y["generator_rpm"]
    assert len(u)==200
    startup.append(dict(case=name,min_rpm=min(u),max_rpm=max(u),peak_error_rpm=max(abs(u-37.5))))
    axes[0].plot(y["time_s"],u,color=color,label=name,lw=1.3)
save("startup.csv",startup)
print(startup)
axes[0].set(xlim=(0,10),ylabel="Shaft Speed (rpm)")
axes[0].legend(frameon=False,fontsize=9,loc="upper right")
for v,c,l in [(pc,red,"Generator Shaft"),(ac,blue,"Rotor Aerodynamic")]:
    axes[1].plot(tc,v,color=c,label=l,lw=1.4)
axes[1].set(xlim=(20,300),ylim=(180,260),ylabel="Power (kW)")
axes[1].legend(frameon=False,fontsize=9)
axes[2].plot(t[t>=292],p[t>=292],color=red)
axes[2].set(xlim=(292,300),ylabel="Power (kW)")
for ax,label in zip(axes,["(a) Generator Speed During Startup","(b) Mean Power per Revolution","(c) Instantaneous Generator Shaft Power"]):
    ax.set_title(label,loc="left",fontsize=11)
    ax.set_xlabel("Time (s)")
    ax.grid(axis="y",color="0.9")
fig.savefig(out/"shaft_diagnosis.png",dpi=360)
for v in [r,g,p,a]:
    y=v[-1200:]
    q=abs(np.fft.rfft((y-y.mean())*np.hanning(len(y))))
    print("Final 60 s: min, max, dominant Hz",min(y),max(y),(np.argmax(q[1:])+1)/60)

