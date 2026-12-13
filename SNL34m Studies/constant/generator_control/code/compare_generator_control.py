"""Render the nine 120-second SNL34m generator-control cases as a comparison PNG."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
import numpy as np

STRUCTURAL_MODELS = ("ROM", "TNB", "GX")
AERODYNAMIC_MODELS = ("DMS", "AC", "OLAF")
FILENAME = "snl34m_generator_control_comparison.png"
PANELS = (
    ("Mean Generator Shaft Power", "kW", ".1f", (210, 270), (210, 230, 250, 270),
     ("#f5f9ff", "#b2d6ff", "#357bd3", "#073575")),
    ("Flapwise Curvature Fluctuation RMS", r"$10^{-3}$ m$^{-1}$", ".3f", (.15, .65), (.2, .4, .6),
     ("#f6fcf3", "#b6dfab", "#479451", "#063f25")),
    ("Driveshaft Torque Fluctuation RMS", r"kN m", ".2f", (1.7, 2.7), (1.8, 2.2, 2.6),
     ("#faf5ff", "#ddc6f2", "#995cc2", "#4a176b")),
    ("Generator Speed Fluctuation RMS", "rpm", ".2f", (9, 13), (9, 11, 13),
     ("#fff7ef", "#ffd1a5", "#e47d3d", "#8d2409")),
)


def summarize_case(path):
    """Compute time-weighted power and fluctuations from the common 60–120 s window."""
    history = np.genfromtxt(path, names=True, delimiter=",")
    samples = 0.05 * np.arange(1, 2401)
    if len(history) != samples.size or not np.allclose(history["time_s"], samples, rtol=0, atol=1e-9):
        raise ValueError(f"Expected a complete 120 s history sampled at 0.05 s in {path}")
    subset = history[(history["time_s"] >= 60.0) & (history["time_s"] <= 120.0)]
    time = subset["time_s"]
    if len(subset) != 1201 or not np.isfinite(subset.view(float)).all():
        raise ValueError(f"Missing or nonfinite data in the 60–120 s comparison window in {path}")

    def mean(series):
        return np.trapezoid(series, time) / (time[-1] - time[0])

    def fluctuation(series):
        return np.sqrt(mean((series - mean(series)) ** 2))

    rotor_speed = subset["actual_rpm"]
    generator_speed = subset["generator_rpm"]
    tracking_error = rotor_speed - subset["target_rpm"]
    aerodynamic_power = subset["aerodynamic_power_kW"]
    shaft_power = subset["generator_mechanical_power_kW"]
    curvature = subset["blade1_flapwise_curvature_per_m"]

    metrics = {
        "time_start_s": time[0],
        "time_end_s": time[-1],
        "target_rotor_speed_rpm": subset["target_rpm"][0],
        "mean_rotor_speed_rpm": mean(rotor_speed),
        "rotor_speed_tracking_rmse_rpm": np.sqrt(mean(tracking_error ** 2)),
        "rotor_speed_tracking_max_abs_error_rpm": np.max(np.abs(tracking_error)),
        "mean_generator_speed_rpm": mean(generator_speed),
        "generator_speed_fluctuation_rms_rpm": fluctuation(generator_speed),
        "min_generator_speed_rpm": np.min(generator_speed),
        "max_generator_speed_rpm": np.max(generator_speed),
        "mean_aerodynamic_power_kW": mean(aerodynamic_power),
        "aerodynamic_power_fluctuation_rms_kW": fluctuation(aerodynamic_power),
        "mean_generator_shaft_power_kW": mean(shaft_power),
        "generator_shaft_power_fluctuation_rms_kW": fluctuation(shaft_power),
        "generator_shaft_energy_kWh": np.trapezoid(shaft_power, time) / 3600.0,
    }
    for signal in ("aerodynamic_torque", "generator_torque", "driveshaft_torque", "support_reaction"):
        torque = subset[f"{signal}_kNm"]
        name = "support_reaction_torque" if signal == "support_reaction" else signal
        metrics[f"mean_{name}_kNm"] = mean(torque)
        metrics[f"{name}_fluctuation_rms_kNm"] = fluctuation(torque)
        metrics[f"{name}_peak_to_peak_kNm"] = np.ptp(torque)
    metrics["blade1_flapwise_curvature_fluctuation_rms_per_m"] = fluctuation(curvature)
    metrics["blade1_flapwise_curvature_peak_to_peak_per_m"] = np.ptp(curvature)
    return metrics


def plot_comparison(summaries, output):
    """Save the annotated four-panel comparison at 600 dpi."""
    ink = "#171717"
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 9,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": ink,
        "ytick.color": ink,
    })
    fig, axes = plt.subplots(2, 2, figsize=(180 / 25.4, 131 / 25.4))
    fig.subplots_adjust(left=.107, right=.905, top=.868, bottom=.101, wspace=.6, hspace=.55)
    for index, (ax, panel) in enumerate(zip(axes.flat, PANELS)):
        title, unit, fmt, bounds, ticks, colors = panel
        ax.set_title(f"({chr(97 + index)}) {title}", loc="left", pad=8, fontsize=9.5, weight="normal")
        cmap = LinearSegmentedColormap.from_list(f"panel_{index}", colors)
        data = summaries[index]
        assert np.min(data) >= bounds[0] and np.max(data) <= bounds[1]
        cells = ax.imshow(data, cmap=cmap, vmin=bounds[0], vmax=bounds[1], aspect="auto",
                          interpolation="nearest")
        ax.set_xticks(range(3), AERODYNAMIC_MODELS)
        ax.set_yticks(range(3), ("ROM", "TNB", "GXBeam"))
        ax.tick_params(length=0, pad=4)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for divider in (0.5, 1.5):
            ax.axhline(divider, color="white", lw=1.05)
            ax.axvline(divider, color="white", lw=1.05)
        for (r, c), number in np.ndenumerate(data):
            rgb = np.array(cells.cmap(cells.norm(number))[:3])
            linear_rgb = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055) ** 2.4)
            luminance = np.dot(linear_rgb, [.2126, .7152, .0722])
            ax.text(c, r, format(number, fmt), ha="center", va="center", fontsize=9,
                    color="white" if luminance < .18 else "black")
        bar = fig.colorbar(cells, ax=ax, ticks=ticks, fraction=.037, pad=.039)
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=2.2, width=.5, labelsize=8)
        bar.ax.set_xlabel(unit, fontsize=8.5, labelpad=4)

    fig.supxlabel("Aerodynamic model", y=.025, fontsize=9.5)
    fig.supylabel("Structural solver", x=.014, fontsize=9.5)
    fig.savefig(output, dpi=600, facecolor="white", metadata={
        "Title": "SNL34m generator-control comparison",
        "Description": "Nine combinations. Time-weighted statistics from 60-120 s. Generator shaft power is mechanical.",
    })
    plt.close(fig)


PERFORMANCE_PANELS = (
    ("mean_aerodynamic_power_kW", "Mean Aerodynamic Power", "kW", 1),
    ("mean_generator_shaft_power_kW", "Mean Generator Shaft Power", "kW", 1),
    ("generator_shaft_power_fluctuation_rms_kW", "Shaft Power Fluctuation RMS", "kW", 1),
    ("aerodynamic_power_fluctuation_rms_kW", "Aerodynamic Power Fluctuation RMS", "kW", 1),
    ("rotor_speed_tracking_rmse_rpm", "Rotor Speed Tracking RMSE", "rpm", 1),
    ("generator_speed_fluctuation_rms_rpm", "Generator Speed Fluctuation RMS", "rpm", 1),
)
LOAD_PANELS = (
    ("aerodynamic_torque_fluctuation_rms_kNm", "Aerodynamic Torque Fluctuation RMS", "kN m", 1),
    ("driveshaft_torque_fluctuation_rms_kNm", "Driveshaft Torque Fluctuation RMS", "kN m", 1),
    ("generator_torque_fluctuation_rms_kNm", "Generator Torque Fluctuation RMS", "kN m", 1),
    ("support_reaction_torque_fluctuation_rms_kNm", "Support Reaction Torque Fluctuation RMS", "kN m", 1),
    ("blade1_flapwise_curvature_fluctuation_rms_per_m", "Flapwise Curvature Fluctuation RMS", r"$10^{-3}$ m$^{-1}$", 1000),
    ("blade1_flapwise_curvature_peak_to_peak_per_m", "Flapwise Curvature Peak-to-Peak", r"$10^{-3}$ m$^{-1}$", 1000),
)


def plot_dot_panels(cases, panels, output):
    """Compare aero models in rows with staggered symbols for each structural model."""
    fig, axes = plt.subplots(3, 2, figsize=(180 / 25.4, 157 / 25.4), sharey=True)
    fig.subplots_adjust(left=.135, right=.975, bottom=.09, top=.885, wspace=.27, hspace=.7)
    groups = np.arange(len(AERODYNAMIC_MODELS))
    styles = (
        ("ROM", "o", "#75b8ef", "#2868a1", -.24),
        ("TNB", "s", "#ffad75", "#ac5428", 0.0),
        ("GXBeam", "^", "#71cfa8", "#24765a", .24),
    )
    for index, (ax, (key, title, unit, multiplier)) in enumerate(zip(axes.flat, panels)):
        for offset in (0.5, 1.5):
            ax.axhline(offset, color="#e1e1e1", linewidth=0.55, zorder=0)
        for structure, (label, marker, fill_color, edge_color, offset) in zip(STRUCTURAL_MODELS, styles):
            series = [cases[structure, aero][key] * multiplier for aero in AERODYNAMIC_MODELS]
            ax.scatter(series, groups + offset, marker=marker, s=36, color=fill_color, label=label,
                       linewidths=.55, edgecolors=edge_color, zorder=3)
        ax.set_ylim(2.47, -.47)
        ax.set_yticks(groups, AERODYNAMIC_MODELS)
        ax.tick_params(axis="y", length=0, pad=5)
        ax.tick_params(axis="x", length=2.5, width=.6)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
        ax.set_xlabel(unit, fontsize=8.5, labelpad=3)
        ax.set_title(f"({chr(97 + index)}) {title}", loc="left", fontsize=8.8, pad=5)
        ax.grid(axis="x", color="#e5e5e5", linewidth=.5)
        ax.set_axisbelow(True)
        for spine in ("top", "right", "left"):
            ax.spines[spine].set_visible(False)
        ax.spines["bottom"].set_linewidth(.55)
        ax.margins(x=.10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=3, loc="upper center", bbox_to_anchor=(.55, .98), frameon=False,
               handletextpad=.35, columnspacing=1.6)
    fig.supylabel("Aerodynamic model", x=.018, fontsize=9.5)
    fig.savefig(output, dpi=600, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default_results = Path(__file__).resolve().parents[1] / "results" / "duration_120s"
    parser.add_argument("results", nargs="?", type=Path, default=default_results,
                        help="Directory containing ROM, TNB and GX case results")
    parser.add_argument("--output", type=Path, help="PNG destination (defaults to the results directory)")
    parser.add_argument("--extended", action="store_true",
                        help="Also save the grouped dot plots and nine-case summary CSV")
    args = parser.parse_args()
    output = args.output or args.results / FILENAME
    if output.suffix.lower() != ".png":
        parser.error("--output must be a PNG file")

    summaries = np.empty((len(PANELS), len(STRUCTURAL_MODELS), len(AERODYNAMIC_MODELS)))
    cases = {}
    for row, structure in enumerate(STRUCTURAL_MODELS):
        for column, aero in enumerate(AERODYNAMIC_MODELS):
            directory = args.results / structure / aero
            metrics = summarize_case(directory / "baseline.csv")
            summaries[:, row, column] = (
                metrics["mean_generator_shaft_power_kW"],
                1000 * metrics["blade1_flapwise_curvature_fluctuation_rms_per_m"],
                metrics["driveshaft_torque_fluctuation_rms_kNm"],
                metrics["generator_speed_fluctuation_rms_rpm"],
            )
            if args.extended:
                warnings = (directory / "run.log").read_text(errors="replace").count("LMFIT terminated prematurely")
                cases[structure, aero] = {
                    "structural_model": "GXBeam" if structure == "GX" else structure,
                    "aerodynamic_model": aero,
                    **metrics,
                    "ac_induction_fit_warning_count_full_run": warnings,
                }

    plot_comparison(summaries, output)
    if args.extended:
        summary = output.parent / "snl34m_generator_control_summary.csv"
        with summary.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(next(iter(cases.values()))))
            writer.writeheader()
            writer.writerows(cases.values())
        plot_dot_panels(cases, PERFORMANCE_PANELS, output.parent / "snl34m_power_and_speed.png")
        plot_dot_panels(cases, LOAD_PANELS, output.parent / "snl34m_torque_and_curvature.png")
    print(output)


if __name__ == "__main__":
    main()
