"""Overlay two simulated fault paths on the archived Case C initial-state section."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
ROOTS = HERE / "data/roots.csv"
OUTCOMES = {
    "recovery": "#c3dfed",
    "negative_running": "#f7d1ad",
    "mixed": "#ecebe8",
}
COLORS = ["#006c79", "#962644"]
VIEW = (-2.25, -0.2, -0.55, 0.08)


def basin(ax, points):
    xy = points[["angle_rad", "frequency_deviation_hz"]].to_numpy()
    classes = points["classification"].to_numpy()
    assert len(xy) == 376 and set(classes) == {"recovery", "negative_running"}
    faces = Delaunay(xy / [2.05, 1.33]).simplices
    labels = classes[faces]
    mixed = np.any(labels != labels[:, :1], axis=1)
    for name in ("recovery", "negative_running"):
        ax.add_collection(PolyCollection(xy[faces[(~mixed) & (labels[:, 0] == name)]],
                          color=OUTCOMES[name], edgecolors="face", linewidths=0.25))
    ax.add_collection(PolyCollection(xy[faces[mixed]], facecolors=OUTCOMES["mixed"],
                      edgecolors="#a3a39c", linewidths=0.18, hatch="////"))


def trace_plot(ax, trace, color, marker, draw_fault=True):
    for stage, style in (("fault", "--"), ("post", "-")):
        if stage == "fault" and not draw_fault:
            continue
        part = trace[trace.stage == stage]
        if stage == "post":
            part = part[part.t_post_s <= 30]
        ax.plot(part.theta_rad, part.df_Hz, color=color, ls=style, lw=1.7, zorder=4)
        # Place post-fault arrows at distinct angles in this fixed view.
        if stage == "post":
            x = part.theta_rad.to_numpy()
            y = part.df_Hz.to_numpy()
            for level in (-0.97, -1.39, -1.96):
                passed = np.flatnonzero((x[:-1] > level) & (x[1:] <= level))
                if len(passed) == 0:
                    continue
                i = int(passed[0])
                screen_delta = ((x - x[i]) / 2.05)**2 + ((y - y[i]) / 1.33)**2
                ends = np.flatnonzero((np.arange(len(x)) > i) & (screen_delta > 0.00065))
                if len(ends) == 0:
                    continue
                j = int(ends[0])
                if VIEW[0] < x[j] < VIEW[1] and VIEW[2] < y[j] < VIEW[3]:
                    ax.annotate("", xy=(x[j], y[j]), xytext=(x[i], y[i]),
                                arrowprops={"arrowstyle": "-|>", "color": color,
                                            "lw": 1.25, "mutation_scale": 10}, zorder=5)
    clearing = trace.loc[trace.stage.eq("post")].iloc[0]
    ax.scatter(clearing.theta_rad, clearing.df_Hz, s=34, marker=marker,
               facecolor="white", edgecolor=color, linewidth=1.25, zorder=7)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("recover", nargs="?", default=HERE/"data/recovery.csv")
    parser.add_argument("rotate", nargs="?", default=HERE/"data/negative_rotation.csv")
    parser.add_argument("output", nargs="?", type=Path, default=HERE/"outputs/vsm_basin_fault_duration", help="Output path without a file extension")
    parser.add_argument("--states", type=Path, default=HERE/"data/points.csv", help="Case C initial-state classification CSV")
    args = parser.parse_args()
    for path in [args.states,args.recover,args.rotate]:
        if not Path(path).is_file():
            parser.error("Missing publication CSVs. Run: python studies/basin/import_data.py ARCHIVE. The saved PDF/PNG is available in studies/basin/figures/; the old 43-point section is not a substitute.")
    points = pd.read_csv(args.states).query("case == 'C'")
    recover, rotate = [pd.read_csv(path) for path in (args.recover, args.rotate)]
    plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "hatch.linewidth": 0.4,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(6.5, 4.85))
    fig.subplots_adjust(bottom=.25, left=.13, right=.975, top=.89)
    basin(ax, points)
    roots = pd.read_csv(ROOTS)
    stable = roots.query("kind == 'stable'").iloc[0]
    saddle = roots.query("kind == 'saddle'").iloc[0]
    ax.scatter(stable.remote_angle_rad, stable.remote_df_Hz, marker="*", s=118,
               facecolor="#ffd859", edgecolor="#292620", linewidth=.95, zorder=8)
    ax.scatter(saddle.remote_angle_rad, saddle.remote_df_Hz, marker="X", s=42,
               facecolor="#47483f", edgecolor="white", linewidth=.4, zorder=7)
    first = recover.iloc[0]
    assert np.allclose([first.theta_rad,first.df_Hz],rotate.iloc[0][["theta_rad","df_Hz"]].astype(float))
    ax.scatter(first.theta_rad, first.df_Hz, s=44, marker="^",
               c="#292620", edgecolor="white", linewidth=.6, zorder=8)
    shared_fault = recover.iloc[0].fault_G_pu == rotate.iloc[0].fault_G_pu
    for frame, color, marker in zip((recover,rotate),COLORS,("o","s")):
        if shared_fault:
            part = frame.loc[frame.stage.eq("fault"),["t_post_s","theta_rad","df_Hz"]]
            elapsed = part.t_post_s + frame.iloc[0].duration_s
            cutoff = min(recover.iloc[0].duration_s,rotate.iloc[0].duration_s)
            remaining = part[elapsed >= cutoff - 1e-11]
            ax.plot(remaining.theta_rad,remaining.df_Hz,ls="--",lw=1.7,color=color,zorder=4)
        trace_plot(ax,frame,color,marker,draw_fault=not shared_fault)
    if shared_fault:
        short = min((recover,rotate),key=lambda d: d.iloc[0].duration_s)
        segment = short[short.stage.eq("fault")]
        ax.plot(segment.theta_rad,segment.df_Hz,ls="--",lw=1.7,color="#545354",zorder=4)
    ax.set(xlim=VIEW[:2], ylim=VIEW[2:], xlabel="Mean internal angle relative to Bus 6 [rad]",
           ylabel="Mean frequency deviation [Hz]")
    ax.yaxis.set_major_locator(MultipleLocator(0.1))
    ax.grid(alpha=.18, color="#505051")
    ax.set_title("Case C  |  VSM recovery and negative rotation",loc="left",fontsize=13, pad=10)
    paths = []
    for frame, color, marker, name in zip((recover,rotate),COLORS,("o","s"),("Recovery","Negative rotation")):
        r = frame.iloc[0]
        paths.append(Line2D([],[],color=color,marker=marker,markerfacecolor="white",
                     label=rf"{name}  ($T_f={r.duration_s:.3f}$ s, $G_f={r.fault_G_pu:g}$ pu)"))
    ax.legend(handles=paths,loc="lower right",facecolor="white",framealpha=.95,
              edgecolor="#d7d5d2",fontsize=9)
    semantics = [
        Patch(facecolor=OUTCOMES["recovery"],label="Recovery"),
        Patch(facecolor=OUTCOMES["negative_running"],label="Negative running"),
        Patch(facecolor=OUTCOMES["mixed"],edgecolor="#a3a39c",hatch="////",label="Mixed vertices"),
        Line2D([],[],color="#555555",ls="--",label="Fault-on path"),
        Line2D([],[],color="#555555",ls="-",label="Post-fault path"),
        Line2D([],[],marker="^",ls="",color="#292620",label="Pre-fault point"),
        Line2D([],[],marker="*",ls="",mfc="#ffd859",mec="#292620",ms=10,label="Stable equilibrium"),
        Line2D([],[],marker="X",ls="",color="#47483f",label="Saddle projection"),
    ]
    fig.legend(handles=semantics,ncol=4,loc="lower center",frameon=False,
               bbox_to_anchor=(.53,.056),fontsize=8.0,columnspacing=1.0)
    fig.text(.53,.033,"Markers on paths indicate clearing. Background: 376 initial states, classified at 1,000 s.",
             ha="center",fontsize=7.8)
    fig.text(.53,.009,"Curves are projections of full-state trajectories. Coordinates are means over buses 2, 3 and 7.",
             ha="center",fontsize=7.8)
    destination=args.output.resolve()
    for protected in [HERE/'data',HERE/'figures']:
        if destination.is_relative_to(protected.resolve()):raise ValueError('Choose an output outside reference data/figures')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".png",".pdf"):
        fig.savefig(str(args.output)+suffix,dpi=350,bbox_inches="tight",pad_inches=.09)
    plt.close(fig)


if __name__ == "__main__":
    main()
