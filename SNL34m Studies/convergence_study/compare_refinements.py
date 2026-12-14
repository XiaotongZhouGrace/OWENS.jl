"""Compare relative changes across three independent refinement directions."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from study_typography import apply_typography
apply_typography()
from matplotlib.colors import LogNorm

root=Path(__file__).resolve().parent
dest=root/"Overview"
dest.mkdir(exist_ok=True)
cases={}
results={}
for tag,name in zip("TAV",["Time Step","Azimuthal Discretization","Vertical Discretization"]):
    folder=root/name/"results"
    with (folder/"summary.csv").open() as f:
        for row in csv.DictReader(f):
            cases[row["level"]]=row
    with (folder/"changes.csv").open() as f:
        for row in csv.DictReader(f):
            entry=results.setdefault(row["metric"],{"metric":row["metric"],"limit_pct":float(row["screening_limit_pct"])})
            assert float(row["screening_limit_pct"])==entry["limit_pct"]
            for i in [1,2]:
                k=f"{tag}{i}_{tag}{i+1}_pct"
                entry[k]=float(row[k])
assert len(cases)==9 and len(results)==10
for a,b in [("T2","A2"),("A3","V1")]:
    assert all(np.isclose(float(v),float(cases[b][k])) for k,v in cases[a].items() if k!="level")
def save(name,rows):
    with (dest/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=next(iter(rows)).keys())
        w.writeheader()
        w.writerows(rows)
save("cases.csv",cases.values())
save("refinement.csv",results.values())
names=["Aerodynamic Power","Generator Shaft Power","Aerodynamic Torque","Torque Fluctuation RMS",
       "Blade Curvature RMS","Peak Absolute Curvature","Curvature Fluctuation RMS","Shaft Power Fluctuation RMS",
       "Driveshaft Torque DEL","Equivalent Curvature Range"]
vals=np.array([list(v.values())[2:] for v in results.values()])
plt.rcParams.update({"font.size":10})
fig,ax=plt.subplots(figsize=(8.8,4.9),layout="constrained")
norm=LogNorm(vmin=.001,vmax=max(2,vals.max()),clip=True)
cmap=plt.get_cmap("Blues")
ax.imshow(np.maximum(vals,.001),norm=norm,cmap=cmap,aspect="auto")
for (j,i),v in np.ndenumerate(vals):
    ax.text(i,j,"<0.001" if v<.001 else f"{v:.3f}",ha="center",va="center",fontsize=9,
            color="white" if norm(max(.001,v))>.66 else "#142638")
ax.set_yticks(range(10),names)
ax.set_xticks(range(6),["T1–T2","T2–T3","A1–A2","A2–A3","V1–V2","V2–V3"])
ax.xaxis.tick_top()
ax.tick_params(length=0,pad=6)
for x,name in zip([.5,2.5,4.5],["Time Step","Azimuthal Grid","Vertical Grid"]):
    ax.text(x,1.09,name,transform=ax.get_xaxis_transform(),ha="center",weight="bold")
for x in [1.5,3.5]:
    ax.axvline(x,color="white",lw=3)
for s in ax.spines.values():s.set_visible(False)
ax.set_xlabel("Absolute Relative Change (%)",labelpad=9)
fig.savefig(dest/"refinement.png",dpi=450)

