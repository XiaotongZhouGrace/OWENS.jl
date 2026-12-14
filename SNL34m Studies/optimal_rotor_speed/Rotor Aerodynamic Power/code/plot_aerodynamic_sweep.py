"""Render the SNL34m steady aerodynamic screening curve from Julia output."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()

out = Path(__file__).resolve().parents[1] / "results"
data = np.genfromtxt(out / "aerodynamic_sweep.csv", names=True, delimiter=",")
rpm, power = data["rotor_rpm"], data["aero_power_kW"]
assert np.allclose(rpm, np.arange(28, 38.01, 0.25))
assert np.all(data["wind_m_s"] == 10)
assert np.allclose(power, data["aero_torque_kNm"] * rpm * np.pi / 30)
peak = power.argmax()
print(data[peak])
plt.rcParams.update({"font.size":10,
                     "axes.spines.top":False, "axes.spines.right":False})
fig, ax = plt.subplots(figsize=(5.3,3.35),layout="constrained")
ax.plot(rpm, power, "o-", color="#166899", lw=1.45, ms=2.6)
ax.scatter(rpm[peak],power[peak],marker="D",s=45,color="#d4511b",zorder=3,
           label=f"Peak at {rpm[peak]:.2f} rpm")
ax.set(xlabel="Rotor Speed (rpm)", ylabel="Aerodynamic Power (kW)",
       xticks=np.arange(28,38.01,1))
ax.margins(y=0.12)
ax.grid(axis="y", color="0.90", lw=0.55)
ax.set_axisbelow(True)
ax.legend(frameon=False,loc="upper left",fontsize=9)
fig.savefig(out / "aerodynamic_sweep.png",dpi=600)
