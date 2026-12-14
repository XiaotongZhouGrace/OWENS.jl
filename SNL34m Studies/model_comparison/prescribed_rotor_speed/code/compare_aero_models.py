"""Compare the three fixed-speed rotor-power results over identical complete turns."""

import argparse
import csv
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()
import numpy as np
from PIL import Image


def load_case(folder, model):
    data = np.genfromtxt(folder / model / "baseline.csv", delimiter=",", names=True)
    if not np.allclose(data["actual_rpm"], 33.92871, atol=1e-5, rtol=0):
        raise ValueError(f"{model} rotor speed was not held at the reference RPM")
    turns = data["azimuth_rad"] / (2 * np.pi)
    if not np.all(np.diff(turns) > 0):
        raise ValueError(f"{model} rotor azimuth did not increase monotonically")
    return turns, data["time_s"], data["aerodynamic_power_kW"]


def complete_turn_window(turns, time, power, first, last):
    within = (turns > first) & (turns < last)
    turn_window = np.r_[first, turns[within], last]
    time_window = np.r_[np.interp(first, turns, time), time[within], np.interp(last, turns, time)]
    power_window = np.r_[np.interp(first, turns, power), power[within], np.interp(last, turns, power)]
    elapsed = time_window[-1] - time_window[0]
    energy_kJ = np.sum(np.diff(time_window) * (power_window[:-1] + power_window[1:]) / 2)
    return turn_window, power_window, elapsed, energy_kJ


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_results = Path(__file__).resolve().parents[1] / "results"
    parser.add_argument("results", type=Path, nargs="?", default=default_results,
                        help="Results folder, or an explicit folder containing DMS, AC and OLAF")
    parser.add_argument("--ground-clearance", type=float, help="Rotor clearance in meters for the figure caption")
    args = parser.parse_args()
    folder = args.results
    ground_clearance = args.ground_clearance
    case_folder = folder
    if folder.resolve() == default_results:
        case_folder = default_results / "ROM"
        if ground_clearance is None:
            ground_clearance = 7.0
    models = ("DMS", "AC", "OLAF")
    results = {model: load_case(case_folder, model) for model in models}
    first = 3
    last = min(int(np.floor(turns[-1])) for turns, _, _ in results.values())
    if last <= first:
        raise ValueError("The runs do not share a complete revolution after startup")

    plt.rcParams.update({
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.linewidth": 0.7,
        "legend.fontsize": 9,
        "pdf.fonttype": 42,
    })
    fig, axis = plt.subplots(figsize=(190 / 25.4, 98 / 25.4))
    fig.subplots_adjust(left=0.12, right=0.97, top=0.86, bottom=0.17)
    azimuth_deg = np.arange(361)
    rows = []
    styles = (("#202020", "-"), ("#0072B2", (0, (6, 2.4))), ("#D55E00", (0, (4, 2, 1, 2))))
    for (model, (turns, time, power)), (color, linestyle) in zip(results.items(), styles):
        turn_window, power_window, elapsed, energy = complete_turn_window(turns, time, power, first, last)
        cycles = [np.interp(turn + azimuth_deg / 360, turn_window, power_window)
                  for turn in range(first, last)]
        mean_power = energy / elapsed
        axis.plot(azimuth_deg, np.mean(cycles, axis=0), color=color, linestyle=linestyle,
                  linewidth=1.5, label="AeroDyn/OLAF" if model == "OLAF" else model)
        rows.append((model, first + 1, last, elapsed, energy, mean_power))

    axis.legend(loc="lower center", bbox_to_anchor=(0.5, 1.035), frameon=False, ncols=3,
                handlelength=3.2, columnspacing=2.5, borderaxespad=0)
    axis.set(xlabel="Rotor azimuth (°)", ylabel="Rotor aerodynamic power (kW)",
             xlim=(0, 360), xticks=np.arange(0, 361, 45))
    axis.set_axisbelow(True)
    axis.grid(axis="y", color="#E1E4E7", linewidth=0.45)
    axis.axhline(0, color="#939AA2", linewidth=0.65, zorder=1)
    axis.spines[["top", "right"]].set_visible(False)
    axis.tick_params(direction="out", length=3.2, width=0.65, pad=4)
    fig.savefig(folder / "aero_model_comparison.pdf")
    fig.savefig(folder / "aero_model_comparison.png", dpi=240)
    with BytesIO() as raster:
        fig.savefig(raster, format="png", dpi=1000)
        raster.seek(0)
        with Image.open(raster) as image:
            image.convert("RGB").save(folder / "aero_model_comparison.tiff",
                                      compression="tiff_lzw", dpi=(1000, 1000))
    plt.close(fig)

    clearance = f" with a rotor ground clearance of {ground_clearance:g} m" if ground_clearance is not None else ""
    mean_values = ", ".join(f"{row[-1]:.2f}" for row in rows)
    caption = (
        "Phase-averaged rotor aerodynamic power of the Sandia 34 m vertical-axis wind turbine "
        f"at 33.92871 rpm and an inflow speed of 10.1 m/s{clearance}. "
        f"For each model, the power traces from revolutions {first + 1}-{last} were linearly "
        "interpolated onto a common rotor-azimuth grid and averaged at each azimuth. "
        f"The corresponding time-averaged powers for DMS, AC, and AeroDyn/OLAF were {mean_values} kW, respectively. "
        "DMS denotes the double-multiple streamtube model, AC the actuator-cylinder model, "
        "and AeroDyn/OLAF the free-vortex-wake model."
    )
    (folder / "aero_model_comparison_caption.txt").write_text(caption + "\n", encoding="utf-8")

    with (folder / "aero_model_summary.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["model", "first_revolution", "last_revolution",
                         "duration_s", "aerodynamic_energy_kJ", "mean_aerodynamic_power_kW",
                         "difference_vs_dms_pct"])
        dms = rows[0][-1]
        for row in rows:
            writer.writerow([*row, 100 * (row[-1] / dms - 1)])
            print(f"{row[0]}: {row[-1]:.6f} kW")


if __name__ == "__main__":
    main()
