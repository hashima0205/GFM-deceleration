"""Plot the computed rectangular basin section and optional fault trajectories."""
import argparse
from pathlib import Path
import tomllib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUTCOMES = {
    "recovery": ("#c3dfed", "Recovery"),
    "negative_running": ("#f7d1ad", "Negative running"),
    "positive_running": ("#d6c8e6", "Positive running"),
    "unresolved": ("#d9d9d9", "Unresolved"),
    "numerical_failure": ("#efb4b4", "Numerical failure"),
}
COLORS = ["#006c79", "#962644"]
VIEW = (-2.25, -0.2, -0.55, 0.08)


def basin(ax, points):
    """Color each cell by its own center simulation, with no triangulation/interpolation."""
    if points.empty or points.duplicated(["angle_index", "frequency_index"]).any():
        raise ValueError("Section must contain distinct grid cells")
    unknown = set(points.classification) - OUTCOMES.keys()
    if unknown:
        raise ValueError(f"Unknown classifications: {sorted(unknown)}")
    bounds = points[["angle_lower_rad", "angle_upper_rad", "frequency_lower_hz", "frequency_upper_hz"]].to_numpy()
    if not np.isfinite(bounds).all() or (bounds[:, 0] >= bounds[:, 1]).any() or (bounds[:, 2] >= bounds[:, 3]).any():
        raise ValueError("Invalid cell bounds")
    vertices = [[(x0, y0), (x1, y0), (x1, y1), (x0, y1)] for x0, x1, y0, y1 in bounds]
    colors = [OUTCOMES[label][0] for label in points.classification]
    ax.add_collection(PolyCollection(vertices, facecolors=colors, edgecolors="none",
                                    antialiaseds=False, rasterized=True))


def trace_plot(ax, trace, color, marker, view, draw_fault=True):
    for stage, style in (("fault", "--"), ("post", "-")):
        if stage == "fault" and not draw_fault:
            continue
        part = trace[trace.stage == stage]
        if stage == "post":
            part = part[part.t_post_s <= 30]
        ax.plot(part.theta_rad, part.df_Hz, color=color, ls=style, lw=1.7, zorder=4)
        if stage == "post":
            x, y = part.theta_rad.to_numpy(), part.df_Hz.to_numpy()
            for level in (-0.97, -1.39, -1.96):
                passed = np.flatnonzero((x[:-1] > level) & (x[1:] <= level))
                if len(passed) == 0:
                    continue
                i = int(passed[0])
                distance = ((x-x[i])/(view[1]-view[0]))**2 + ((y-y[i])/1.33)**2
                ends = np.flatnonzero((np.arange(len(x)) > i) & (distance > .00065))
                if len(ends) == 0:
                    continue
                j = int(ends[0])
                if view[0] < x[j] < view[1] and view[2] < y[j] < view[3]:
                    ax.annotate("", xy=(x[j], y[j]), xytext=(x[i], y[i]),
                                arrowprops={"arrowstyle": "-|>", "color": color,
                                            "lw": 1.25, "mutation_scale": 10}, zorder=5)
    clearing = trace.loc[trace.stage.eq("post")].iloc[0]
    ax.scatter(clearing.theta_rad, clearing.df_Hz, s=34, marker=marker,
               facecolor="white", edgecolor=color, linewidth=1.25, zorder=7)
    ax.annotate(rf"$T_\mathrm{{f}}={clearing.duration_s:.2f}\,\mathrm{{s}}$",
                xy=(clearing.theta_rad, clearing.df_Hz), xytext=(-5, 10),
                textcoords="offset points", ha="right", color=color, fontsize=9)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", default="vsm")
    parser.add_argument("--data", type=Path, default=HERE/"data", help="Parent directory containing the case folder")
    parser.add_argument("--figures", type=Path, default=HERE/"figures")
    args = parser.parse_args()
    directory = args.data/args.case
    required = [directory/name for name in ("section.csv", "roots.csv", "run_record.toml")]
    if any(not path.is_file() for path in required):
        parser.error("Missing computed grid data. Run Julia studies/basin/compute_basin.jl first (see the study README).")
    points, roots = [pd.read_csv(path) for path in required[:2]]
    with required[2].open("rb") as stream:
        settings = tomllib.load(stream)["options"]["effective_settings"]
    grid = settings["grid"]
    view = (grid["angle_min_rad"], grid["angle_max_rad"], grid["frequency_min_hz"], grid["frequency_max_hz"])
    expected = grid["angle_cells"]*grid["frequency_cells"]
    if len(points) > expected:
        raise ValueError("More cells than specified in the run record")
    partial = len(points) < expected
    print(f"Grid: {len(points)}/{expected} cells; outcomes: {points.classification.value_counts().to_dict()}")
    if partial:
        print("Incomplete calculation: uncomputed cells remain white.")
    traces = []
    summary = directory/"trajectories.csv"
    if summary.is_file():
        for row in pd.read_csv(summary).sort_values("duration_s", ascending=False).itertuples():
            if row.retcode != "Success":
                raise ValueError(f"Failed fault trajectory: {row.filename}")
            frame = pd.read_csv(directory/row.filename)
            if set(frame.stage) != {"fault", "post"}:
                raise ValueError(f"Incomplete fault trajectory: {row.filename}")
            traces.append(frame)
    else:
        print("No trajectories.csv: drawing the basin section and equilibria only.")
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(6.5, 4.85))
    fig.subplots_adjust(bottom=.15, left=.13, right=.975, top=.975)
    basin(ax, points)
    for stage, marker, color, size in (("pre", "^", "#292620", 44), ("post", "*", "#ffd859", 118)):
        root = roots.loc[roots.stage.eq(stage)].iloc[0]
        ax.scatter(root.angle_rad, root.frequency_deviation_hz, marker=marker, s=size,
                   facecolor=color, edgecolor="#292620" if stage == "post" else "white", linewidth=.8, zorder=8)
    shared_fault = bool(traces) and len({float(frame.iloc[0].fault_G_pu) for frame in traces}) == 1
    cutoff = min((float(frame.iloc[0].duration_s) for frame in traces), default=0)
    for i, frame in enumerate(traces):
        color, marker = COLORS[i % len(COLORS)], ("o", "s")[i % 2]
        if shared_fault:
            part = frame.loc[frame.stage.eq("fault")]
            remaining = part[part.t_post_s + frame.iloc[0].duration_s >= cutoff - 1e-11]
            ax.plot(remaining.theta_rad, remaining.df_Hz, ls="--", lw=1.7, color=color, zorder=4)
        trace_plot(ax, frame, color, marker, view, draw_fault=not shared_fault)
    if shared_fault:
        short = min(traces, key=lambda frame: frame.iloc[0].duration_s)
        part = short[short.stage.eq("fault")]
        ax.plot(part.theta_rad, part.df_Hz, ls="--", lw=1.7, color="#545354", zorder=4)
    ax.set(xlim=view[:2], ylim=view[2:], xlabel="Mean internal angle relative to Bus 6 [rad]",
           ylabel="Mean frequency deviation [Hz]")
    ax.yaxis.set_major_locator(MultipleLocator(.1))
    ax.grid(alpha=.18, color="#505051")
    semantics = [Patch(facecolor=color, label=label) for key, (color, label) in OUTCOMES.items()
                 if key in set(points.classification)]
    if partial:
        semantics.append(Patch(facecolor="white", edgecolor="#777777", label="Uncomputed"))
    if traces:
        semantics += [Line2D([], [], color="#555555", ls="--", label="Fault-on path"),
                      Line2D([], [], color="#555555", label="Post-fault path")]
    semantics += [Line2D([], [], marker="^", ls="", color="#292620", label="Pre-fault equilibrium"),
                  Line2D([], [], marker="*", ls="", mfc="#ffd859", mec="#292620", ms=10, label="Post-fault equilibrium")]
    ax.legend(handles=semantics, ncol=3, loc="lower center", frameon=True,
              facecolor="white", framealpha=1, edgecolor="#d7d5d2",
              bbox_to_anchor=(.5, .015), fontsize=8, columnspacing=1)
    destination = args.figures.resolve()
    protected = [HERE/"data", args.data.resolve()]
    if any(destination.is_relative_to(path.resolve()) for path in protected):
        raise ValueError("Figure output cannot replace numerical data")
    destination.mkdir(parents=True, exist_ok=True)
    name = "vsm_basin_grid" if args.case == "vsm" else f"basin_{args.case}_grid"
    for suffix in ("png", "pdf"):
        fig.savefig(destination/f"{name}.{suffix}", dpi=350, bbox_inches="tight", pad_inches=.09)
    plt.close(fig)


if __name__ == "__main__":
    main()
