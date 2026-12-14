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

out = Path(__file__).resolve().parents[1] / "results"
rows = []
for rpm in np.arange(36, 38.01, 0.25):
    x = np.genfromtxt(out / f"rpm_{rpm}" / "baseline.csv", names=True, delimiter=",")
    assert len(x)==6000 and all(np.isfinite(x[k]).all() for k in x.dtype.names)
    t, angle = x["time_s"], x["azimuth_rad"]
    assert np.allclose(t, np.arange(1, 6001)*0.05) and np.all(np.diff(angle)>0)
    assert np.allclose(x["target_rpm"], rpm)
    power = x["generator_mechanical_power_kW"]
    assert np.allclose(power, x["generator_torque_kNm"]*x["generator_rpm"]*np.pi/30)
    # End at the last full revolution and compare 34 complete revolutions after startup.
    n = np.floor(angle[-1]/(2*np.pi))
    start, mid, end = np.interp((n-np.array([34,17,0]))*2*np.pi, angle, t)
    assert start >= 240
    def avg(v, a=start, b=end):
        ts = np.r_[a,t[(t>a)&(t<b)],b]
        y = np.interp(ts,t,v)
        return np.sum(np.diff(ts)*(y[1:]+y[:-1])/2)/(b-a)
    actual = x["actual_rpm"]
    mask = (t>=240)
    # Compare equal windows and distinguish target speed from measured overshoot.
    earlier = np.interp((n-68)*2*np.pi, angle, t)
    driveshaft = x["driveshaft_torque_kNm"] * x["generator_rpm"] * np.pi/30
    rows.append(dict(target_rpm=rpm,wind_m_s=10,mean_rotor_rpm=avg(actual),
        max_rotor_rpm_240_300s=actual[mask].max(),max_rotor_rpm_full=actual.max(),
        above_38_full=bool(actual.max()>38),above_38_final_60s=bool(actual[mask].max()>38),
        previous_34_rev_kW=avg(power,earlier,start),
        split_difference_kW=abs(avg(power,start,mid)-avg(power,mid,end)),
        shaft_balance_difference_kW=avg(driveshaft-power),
        start_s=start,end_s=end,revolutions=34,mean_generator_shaft_kW=avg(power),
        first_17_rev_kW=avg(power,start,mid),last_17_rev_kW=avg(power,mid,end),
        mean_shaft_kW_240_300s=avg(power,240,300),mean_aerodynamic_kW=avg(x["aerodynamic_power_kW"]),
        generator_rpm_min_240_300s=x["generator_rpm"][mask].min(),
        generator_rpm_max_240_300s=x["generator_rpm"][mask].max()))
with (out/"mechanical_summary.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
plt.rcParams.update({"font.size":10,
                     "axes.spines.top":False,"axes.spines.right":False})
fig,ax=plt.subplots(figsize=(6.1,3.5),layout="constrained")
r=np.array([v["target_rpm"] for v in rows])
p=np.array([v["mean_generator_shaft_kW"] for v in rows])
ax.plot(r,p,"o-",color="#166899",ms=6,lw=1.4,label="Last 34 Revolutions")
i=p.argmax()
ax.plot(r,[v["last_17_rev_kW"] for v in rows],"s--",color="#cf541b",ms=4,mfc="white",lw=0.9,label="Last 17 Revolutions")
ax.legend(frameon=False,loc="lower right",fontsize=9)
ax.set(xticks=r,xlabel="Target Rotor Speed (rpm)",ylabel="Mean Generator Shaft Power (kW)")
ax.ticklabel_format(axis="y",useOffset=False)
ax.margins(y=.15)
ax.grid(axis="y",color="0.9",lw=.55)
ax.set_axisbelow(True)
fig.savefig(out/"mechanical_sweep.png",dpi=600)
print(rows[i])

