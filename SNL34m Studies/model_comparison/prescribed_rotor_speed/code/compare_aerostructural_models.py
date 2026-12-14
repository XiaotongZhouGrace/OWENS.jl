"""Plot the fixed-speed SNL34m aerodynamic–structural model comparison."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from study_typography import apply_typography
apply_typography()
from matplotlib.lines import Line2D
import numpy as np

from compare_aero_models import complete_turn_window

AERO_MODELS = ("DMS", "AC", "OLAF")
STRUCTURAL_MODELS = ("ROM", "TNB", "GX")
FIRST_TURN, LAST_TURN = 3, 11


def summarize_case(path):
    data = np.genfromtxt(path, names=True, delimiter=",")
    if data.size != 399 or not np.isfinite(data.view(float)).all():
        raise ValueError(f"Unexpected or incomplete history in {path}")
    time = data["time_s"]
    turns = data["azimuth_rad"] / (2 * np.pi)
    if (not np.allclose(data["actual_rpm"], 33.92871, rtol=0, atol=1e-5)
            or not np.allclose(time, np.arange(1, 400) * 0.05, rtol=0, atol=1e-9)
            or not np.all(np.diff(turns) > 0)
            or turns[0] > FIRST_TURN or turns[-1] < LAST_TURN):
        raise ValueError(f"Unexpected speed or comparison window in {path}")

    turn_window, _, duration, energy = complete_turn_window(
        turns, time, data["aerodynamic_power_kW"], FIRST_TURN, LAST_TURN
    )
    sample_time = np.interp(turn_window, turns, time)
    curvature = np.interp(turn_window, turns, data["blade1_flapwise_curvature_per_m"])
    curvature_mean = np.trapezoid(curvature, sample_time) / duration
    curvature_fluctuation = np.sqrt(
        np.trapezoid((curvature - curvature_mean) ** 2, sample_time) / duration
    )
    reaction = np.interp(turn_window, turns, data["support_reaction_kNm"])
    reaction_rms = np.sqrt(np.trapezoid(reaction**2, sample_time) / duration)
    aero_torque = np.interp(turn_window, turns, data["aerodynamic_torque_kNm"])
    mean_aero_torque = np.trapezoid(aero_torque, sample_time) / duration
    torque_fluctuation = np.sqrt(np.trapezoid((aero_torque - mean_aero_torque)**2, sample_time) / duration)
    return (energy / duration, curvature_fluctuation, reaction_rms, mean_aero_torque,
            torque_fluctuation, np.ptp(curvature))


def draw_panel(fig, axis, values, title, unit, cmap, decimals):
    edges = np.arange(-0.5, 3, 1)
    scale = axis.pcolormesh(edges, edges, values, cmap=cmap)
    axis.set_aspect("equal")
    axis.invert_yaxis()
    axis.set_title(title, loc="left", pad=11, weight="semibold")
    axis.set_xticks(range(3), ("DMS", "AC", "OLAF"))
    axis.set_yticks(range(3), ("ROM", "TNB", "GXBeam"))
    axis.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    axis.set_yticks(np.arange(-0.5, 3, 1), minor=True)
    axis.grid(which="minor", color="white", linewidth=1)
    axis.tick_params(which="both", length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)
    for (row, column), value in np.ndenumerate(values):
        rgba = scale.cmap(scale.norm(value))
        brightness = np.dot(rgba[:3], (0.2126, 0.7152, 0.0722))
        axis.text(column, row, f"{value:.{decimals}f}", ha="center", va="center",
                  color="black" if brightness > 0.58 else "white")
    bar = fig.colorbar(scale, ax=axis, fraction=0.047, pad=0.065)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor("face")
    bar.set_label(unit)
    bar.outline.set_linewidth(0.5)


def plot_grouped_metrics(folder, values, fit_warnings):
    """Compare discrete model combinations as labeled points on native scales."""
    fig, axes = plt.subplots(2, 2, figsize=(190 / 25.4, 146 / 25.4))
    fig.subplots_adjust(left=0.10, right=0.975, top=0.87, bottom=0.11, hspace=0.52, wspace=0.28)
    panels = (
        ("(a) Rotor aerodynamic power", "Mean power (kW)", values[:, :, 0], 2),
        ("(b) Rotor aerodynamic torque", "Mean torque (kN m)", values[:, :, 3], 2),
        ("(c) Support reaction torque", "Torque RMS (kN m)", values[:, :, 2], 2),
        ("(d) Blade flapwise curvature", r"Fluctuation RMS ($10^{-3}$ m$^{-1}$)", values[:, :, 1] * 1000, 3),
    )
    styles = (
        ("ROM", "#202020", "o", -0.21),
        ("TNB", "#0072B2", "s", 0.0),
        ("GXBeam", "#D55E00", "^", 0.21),
    )
    groups = np.arange(len(AERO_MODELS))
    for axis, (title, xlabel, metric, decimals) in zip(axes.flat, panels):
        for row, (name, color, marker, offset) in enumerate(styles):
            positions = groups + offset
            axis.scatter(metric[row], positions, label=name, color=color, marker=marker,
                         s=22, linewidths=0, zorder=3)
            for value, position in zip(metric[row], positions):
                axis.annotate(f"{value:.{decimals}f}", (value, position),
                              xytext=(5, 0), textcoords="offset points", va="center",
                              fontsize=7.5, color="#202020")
        axis.axhspan(0.5, 1.5, color="#F2F4F6", zorder=0)
        axis.set(xlabel=xlabel, ylim=(len(groups) - 0.53, -0.47), yticks=groups, yticklabels=AERO_MODELS)
        axis.set_title(title, loc="left", pad=8)
        axis.tick_params(axis="y", length=0)
        axis.grid(axis="x", color="#E1E4E7", linewidth=0.45)
        axis.set_axisbelow(True)
        axis.spines[["top", "right", "left"]].set_visible(False)
        span = np.ptp(metric)
        axis.set_xlim(metric.min() - 0.10 * span, metric.max() + 0.25 * span)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center",
               ncols=3, frameon=False, columnspacing=2.2, bbox_to_anchor=(0.53, 0.98))
    fig.savefig(folder / "aerostructural_metrics_comparison.pdf")
    fig.savefig(folder / "aerostructural_metrics_comparison.png", dpi=240)
    plt.close(fig)

    caption = (
        "Fixed-speed aerodynamic and structural model comparison for the Sandia 34 m "
        "vertical-axis wind turbine at 33.92871 rpm, 10.1 m/s uniform inflow and 7 m rotor ground clearance. "
        "All metrics use revolutions 4-11 of the two-way coupled simulations. Each labeled marker represents one model combination. "
        "(a) Mean rotor aerodynamic power. (b) Mean rotor aerodynamic torque. "
        "Power is proportional to torque at the prescribed speed. "
        "(c) Time-weighted RMS of the reported support reaction torque. "
        "(d) Time-weighted RMS of the flapwise curvature fluctuation about its mean at blade 1, element 100. "
        "The generator is disabled. The plotted load statistics characterize short-duration structural "
        "response. Fatigue assessment requires load cycles and a fatigue model."
    )
    if fit_warnings.any():
        caption += " The AC aerodynamic induction fit reported early termination in all three AC cases."
    (folder / "aerostructural_metrics_comparison_caption.txt").write_text(
        caption + "\n", encoding="utf-8"
    )


def plot_power_response(folder, values, fit_warnings):
    """Compare power against a different response measure in each panel."""
    fig, axes = plt.subplots(2, 2, sharey=True, figsize=(190 / 25.4, 142 / 25.4))
    fig.subplots_adjust(left=0.11, right=0.97, top=0.82, bottom=0.11, wspace=0.23, hspace=0.54)
    power = values[:, :, 0]
    panels = (
        ("(a) Blade curvature fluctuation", r"Curvature fluctuation RMS ($10^{-3}$ m$^{-1}$)", values[:, :, 1] * 1000),
        ("(b) Support reaction torque", "Support reaction torque RMS (kN m)", values[:, :, 2]),
        ("(c) Rotor aerodynamic torque fluctuation", "Torque fluctuation RMS (kN m)", values[:, :, 4]),
        ("(d) Blade curvature range", r"Peak-to-peak curvature ($10^{-3}$ m$^{-1}$)", values[:, :, 5] * 1000),
    )
    colors = ("#252525", "#0072B2", "#D55E00")
    styles = (("ROM", "o", 68, False), ("TNB", "s", 20, True), ("GXBeam", "^", 34, False))
    for axis, (title, xlabel, response) in zip(axes.flat, panels):
        for row, (_, marker, size, filled) in enumerate(styles):
            for column, color in enumerate(colors):
                axis.scatter(response[row, column], power[row, column], s=size, marker=marker,
                             edgecolors=color, facecolors=color if filled else "none",
                             linewidths=1.2, zorder=3)
        axis.set_title(title, loc="left", pad=8)
        axis.set_xlabel(xlabel)
        axis.grid(color="#E4E7EB", linewidth=0.55)
        axis.set_axisbelow(True)
        axis.spines[["top", "right"]].set_visible(False)
        axis.margins(x=0.10, y=0.14)
    for axis in axes[:, 0]:
        axis.set_ylabel("Mean aerodynamic power (kW)")
    aero_handles = [Line2D([], [], color=color, marker="o", linestyle="none", markersize=5, label=name)
                    for name, color in zip(AERO_MODELS, colors)]
    structure_handles = [
        Line2D([], [], color="#323232", marker=marker, linestyle="none", markersize=5.5,
               markerfacecolor="#323232" if filled else "none", label=name)
        for name, marker, _, filled in styles
    ]
    for x, title, handles in ((0.30, "Aerodynamic model", aero_handles),
                              (0.75, "Structural solver", structure_handles)):
        fig.legend(handles=handles, title=title, loc="upper center", bbox_to_anchor=(x, 0.98),
                   ncols=3, frameon=False, columnspacing=1.25, handletextpad=0.4)
    fig.savefig(folder / "aerostructural_power_response_comparison.pdf")
    fig.savefig(folder / "aerostructural_power_response_comparison.png", dpi=240)
    plt.close(fig)

    caption = (
        "Mean rotor aerodynamic power versus four response measures for nine coupled model "
        "combinations of the Sandia 34 m vertical-axis wind turbine. Each marker represents one "
        "combination at 33.92871 rpm, 10.1 m/s uniform inflow and 7 m rotor ground clearance. "
        "All statistics use revolutions 4-11. (a) Time-weighted RMS of flapwise curvature fluctuations "
        "about their mean. (b) Time-weighted RMS of reported support reaction torque. "
        "(c) Time-weighted RMS of rotor aerodynamic torque fluctuations about their mean. "
        "(d) Peak-to-peak flapwise curvature over the window, evaluated as maximum minus minimum. "
        "Both curvature measures refer to blade 1, element 100. The generator is disabled. "
        "The load statistics characterize short-duration response."
    )
    if fit_warnings.any():
        caption += " The AC induction fit reported early termination in all three AC cases."
    (folder / "aerostructural_power_response_comparison_caption.txt").write_text(
        caption + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_results = Path(__file__).resolve().parents[1] / "results"
    parser.add_argument("results", type=Path, nargs="?", default=default_results,
                        help="Directory containing ROM, TNB and GX results")
    parser.add_argument("--rom-results", type=Path, help="Directory containing the existing ROM benchmark")
    args = parser.parse_args()
    rom = args.rom_results or args.results / "ROM"
    values = np.empty((3, 3, 6))
    fit_warnings = np.zeros((3, 3), dtype=int)
    for row, structure in enumerate(STRUCTURAL_MODELS):
        folder = rom if structure == "ROM" else args.results / structure
        for column, aero in enumerate(AERO_MODELS):
            case = folder / aero
            values[row, column] = summarize_case(case / "baseline.csv")
            fit_warnings[row, column] = (case / "run.log").read_text(errors="replace").count(
                "LMFIT terminated prematurely"
            )

    with (args.results / "aerostructural_model_summary.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["structural_model", "aerodynamic_model", "first_revolution", "last_revolution",
                         "mean_rotor_aerodynamic_power_kW", "rms_flapwise_curvature_fluctuation_per_m",
                         "rms_reported_support_reaction_torque_kNm", "ac_induction_fit_warning_count",
                         "rms_aerodynamic_torque_fluctuation_kNm", "peak_to_peak_flapwise_curvature_per_m"])
        for row, structure in enumerate(STRUCTURAL_MODELS):
            for column, aero in enumerate(AERO_MODELS):
                writer.writerow([structure, aero, FIRST_TURN + 1, LAST_TURN,
                                 *values[row, column, :3], fit_warnings[row, column], *values[row, column, 4:]])

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(190 / 25.4, 98 / 25.4))
    fig.subplots_adjust(left=0.11, right=0.89, top=0.85, bottom=0.18, wspace=0.55)
    draw_panel(fig, axes[0], values[:, :, 0], "(a) Mean rotor aerodynamic power", "kW", "Blues", 1)
    draw_panel(fig, axes[1], values[:, :, 1] * 1000,
               "(b) Flapwise curvature fluctuation", r"$10^{-3}$ m$^{-1}$", "Purples", 3)
    fig.supxlabel("Aerodynamic model", y=0.065, fontsize=10)
    fig.supylabel("Structural solver", x=0.022, fontsize=10)
    fig.savefig(args.results / "aerostructural_model_comparison.pdf")
    fig.savefig(args.results / "aerostructural_model_comparison.png", dpi=240)
    plt.close(fig)
    plot_grouped_metrics(args.results, values, fit_warnings)
    plot_power_response(args.results, values, fit_warnings)

    caption = (
        "Coupled aerodynamic and structural model comparison for the Sandia 34 m vertical-axis "
        "wind turbine at 7 m rotor ground clearance, 33.92871 rpm and a uniform inflow of 10.1 m/s. "
        "All cases use two-way coupling and a 0.05 s time step. "
        "(a) Time-averaged rotor aerodynamic power over revolutions 4-11. "
        "(b) Time-weighted root-mean-square fluctuation of the flapwise curvature about its mean "
        "at blade 1, structural element 100, over the same revolutions. "
        "The comparisons use the native damping and linearization settings of each structural solver."
    )
    if fit_warnings.any():
        caption += " The AC aerodynamic induction fit reported early termination in all three AC cases."
    (args.results / "aerostructural_model_comparison_caption.txt").write_text(
        caption + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
