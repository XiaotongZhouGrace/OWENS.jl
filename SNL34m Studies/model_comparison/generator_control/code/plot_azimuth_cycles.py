"""Reproduce the blade 1 profiles for three complete GX/OLAF turns."""
from pathlib import Path
from shutil import copyfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()

folder=Path(__file__).resolve().parents[1]/"results/duration_120s/GX/OLAF"
x=np.genfromtxt(folder/"baseline.csv",delimiter=",",names=True)
a=np.degrees(x["azimuth_rad"])
assert np.all(np.diff(a)>0) and a[-1] >= 67*360
fig,axes=plt.subplots(3,1,sharex=True,figsize=(7.2,5.8))
fig.subplots_adjust(left=.13,right=.98,top=.88,bottom=.1,hspace=.54)
for ax,(title,unit,y) in zip(axes,[
    ("(a) Aerodynamic Torque","kN m",x["aerodynamic_torque_kNm"]),
    ("(b) Generator Shaft Power","kW",x["generator_mechanical_power_kW"]),
    ("(c) Blade Flapwise Curvature",r"$10^{-3}$ m$^{-1}$",1000*x["blade1_flapwise_curvature_per_m"])]):
    for n,c,ls in zip([65,66,67],["#0072B2","#D55E00","#008B73"],["-","--",":"]):
        start=360*(n-1)
        grid=np.r_[start,a[(a>start)&(a<start+360)],start+360]
        ax.plot(grid-start,np.interp(grid,a,y),color=c,ls=ls,lw=1.35,label=f"Revolution {n}")
    ax.set_title(title,loc="left",fontsize=11)
    ax.set_ylabel(unit)
    ax.grid(alpha=.22)
    ax.spines[["top","right"]].set_visible(False)
axes[-1].set(xlim=(0,360),xticks=np.arange(0,361,60),xlabel="Rotor Azimuth (°)")
fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",ncol=3,frameon=False)
fig.savefig(folder/"snl34m_azimuth_cycles.png",dpi=600)
if (folder/"snl34m_azimuth_cycles_副本.png").exists():
    copyfile(folder/"snl34m_azimuth_cycles.png",folder/"snl34m_azimuth_cycles_副本.png")
