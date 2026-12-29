#!/usr/bin/env python3
"""Rebuild Figure 8: computational performance across the 15-species benchmark.

Panels:
  A  same-container per-sample wall time versus per-strain depth (four tools)
  B  same-container peak RSS versus depth (four tools)
  C  per-species database-build time as a dumbbell chart (log scale)
  D  multi-species community throughput with speedup annotations

The previous version was exported at 100 dpi, which made it the lowest-resolution
figure in the set. This version is 183 mm wide with 600 dpi PNG and vector PDF.
"""

from __future__ import annotations

import csv
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/computational_performance"
DEPTHS = [0.5, 1, 3, 5, 10]


def rows(path):
    return list(csv.DictReader(open(ROOT / path), delimiter="\t"))


def median_by_depth(records, key):
    out = []
    for d in DEPTHS:
        vals = [r[key] for r in records if float(r["depth"]) == d]
        if vals:
            out.append((d, statistics.median(vals)))
    return out


def main():
    fs.setup(7.0)
    blue, grey, green, purple = (fs.PALETTE["blue_main"], fs.PALETTE["neutral"],
                                 fs.PALETTE["green"], fs.PALETTE["purple"])
    ink, muted = fs.PALETTE["ink"], fs.PALETTE["muted"]

    same = rows("results/sim_headtohead_profile_sameenv.tsv")
    s2b_time = [(float(r["depth"]), float(r["s2b_emu_wall_s"])) for r in same]
    ss_time = [(float(r["depth"]), float(r["ss_wall_s"])) for r in same]
    s2b_mem = [(float(r["depth"]), float(r["s2b_emu_rss_mb"]) / 1024) for r in same]
    ss_mem = [(float(r["depth"]), float(r["ss_rss_mb"]) / 1024) for r in same]

    sg = [{"depth": float(r["depth"]), "wall": float(r["total_wall_s"]),
           "rss": float(r["maxrss_bytes"]) / 1e9}
          for r in rows("results/strainge_rerun/simulation_run_efficiency.tsv")
          if r["kind"] == "single" and r["status"] == "completed"]
    isn = [{"depth": float(r["depth"]), "wall": float(r["wall_s"]),
            "rss": float(r["maxrss_mb"]) / 1024}
           for r in rows("results/instrain_sim225/profiling_runtime.tsv")]
    isn_multi = []
    for level in ("low", "med", "high"):
        vals = [float(r["wall_s"]) for r in rows("results/instrain_sim225/multi_profiling_runtime.tsv")
                if r["gradient"] == level]
        isn_multi.append(statistics.median(vals))

    sg_time = median_by_depth(sg, "wall")
    sg_mem = median_by_depth(sg, "rss")
    isn_time = median_by_depth(isn, "wall")
    isn_mem = median_by_depth(isn, "rss")

    build = rows("results/sim_headtohead_build_cost.tsv")
    sg_build = {r["species"]: float(r["build_wall_s"])
                for r in rows("results/strainge_rerun/simulation_database_build.tsv")
                if r["scope"] == "simulation_15_species"}

    multi = rows("results/sim_headtohead_multi.tsv")
    sg_multi_records = [r for r in rows("results/strainge_rerun/simulation_run_efficiency.tsv")
                        if r["kind"] == "multi" and r["status"] == "completed"]
    sg_multi = []
    for level in ("low", "med", "high"):
        vals = [float(r["total_wall_s"]) for r in sg_multi_records
                if r["sample"].startswith(f"depth_{level}_")]
        sg_multi.append(statistics.median(vals))

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(150)))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.95, bottom=0.105,
                          wspace=0.30, hspace=0.72)

    # ---------------- A wall time ----------------
    ax = fig.add_subplot(gs[0, 0])
    series = [
        ("Strain2bScan", s2b_time, blue, "o", "-"),
        ("StrainScan", ss_time, grey, "s", "--"),
        ("StrainGST", sg_time, green, "^", "-."),
        ("inStrain", isn_time, purple, "v", ":"),
    ]
    for name, xy, color, marker, ls in series:
        if not xy:
            continue
        ax.plot([p[0] for p in xy], [p[1] for p in xy], marker=marker, color=color,
                ls=ls, ms=3.0, lw=1.0, label=name, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(DEPTHS)
    ax.set_xticklabels([str(d) for d in DEPTHS])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(FixedLocator([1, 10, 100]))
    ax.yaxis.set_major_formatter(FixedFormatter(["1", "10", "100"]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Per-strain depth ($\\times$)")
    ax.set_ylabel("Median wall time (s)")
    ax.set_title("Per-sample profiling time", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "both")
    fs.panel_label(ax, "A")
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.36), ncol=2,
              handlelength=1.2, labelspacing=0.1, borderaxespad=0, frameon=False)

    # ---------------- B peak memory ----------------
    ax = fig.add_subplot(gs[0, 1])
    series = [
        ("Strain2bScan", s2b_mem, blue, "o", "-"),
        ("StrainScan", ss_mem, grey, "s", "--"),
        ("StrainGST", sg_mem, green, "^", "-."),
        ("inStrain", isn_mem, purple, "v", ":"),
    ]
    for name, xy, color, marker, ls in series:
        if not xy:
            continue
        ax.plot([p[0] for p in xy], [p[1] for p in xy], marker=marker, color=color,
                ls=ls, ms=3.0, lw=1.0, label=name, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(DEPTHS)
    ax.set_xticklabels([str(d) for d in DEPTHS])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(FixedLocator([0.1, 1, 10]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.1", "1", "10"]))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Per-strain depth ($\\times$)")
    ax.set_ylabel("Median peak RSS (GiB)")
    ax.set_title("Peak memory", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "both")
    fs.panel_label(ax, "B")
    ax.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.36), ncol=2,
              handlelength=1.2, labelspacing=0.1, borderaxespad=0, frameon=False)

    # ---------------- C database build dumbbell ----------------
    ax = fig.add_subplot(gs[1, 0])
    build = sorted(build, key=lambda r: float(r["s2b_build_s"]))
    y = np.arange(len(build))
    for i, r in enumerate(build):
        x1 = float(r["s2b_build_s"])
        x2 = float(r["ss_build_s"]) if r["ss_build_s"] not in ("NA", "") else np.nan
        if np.isfinite(x2):
            ax.plot([x1, x2], [i, i], color=fs.PALETTE["neutral_light"], lw=0.9, zorder=1)
        ax.scatter(x1, i, s=16, marker="o", color=blue, zorder=3,
                   edgecolor="white", linewidth=0.3)
        if np.isfinite(x2):
            ax.scatter(x2, i, s=16, marker="s", color=grey, zorder=3,
                       edgecolor="white", linewidth=0.3)
        if r["species"] in sg_build:
            ax.scatter(sg_build[r["species"]], i, s=16, marker="^", color=green,
                       zorder=3, edgecolor="white", linewidth=0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([r["species"].replace("_", " ") for r in build],
                       fontsize=6, style="italic")
    ax.set_xscale("log")
    ax.set_xlim(0.5, 40000)
    ax.xaxis.set_major_locator(FixedLocator([1, 10, 100, 1000, 10000]))
    ax.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1000", "10000"]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("Database-build wall time (s)")
    ax.set_title("Database build, 15 species panels", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "C")
    handles = [
        Line2D([], [], marker="o", color=blue, ls="", ms=3.5, label="Strain2bScan"),
        Line2D([], [], marker="s", color=grey, ls="", ms=3.5, label="StrainScan"),
        Line2D([], [], marker="^", color=green, ls="", ms=3.5, label="StrainGST"),
    ]
    ax.legend(handles=handles, fontsize=6, loc="upper center",
              bbox_to_anchor=(0.5, -0.36), ncol=3, handletextpad=0.5,
              columnspacing=0.9, labelspacing=0.2, borderaxespad=0,
              frameon=False)

    ax = fig.add_subplot(gs[1, 1])
    labels = ["low", "medium", "high"]
    y = np.arange(len(multi))[::-1]
    s2b = [float(r["s2b_wall_s"]) for r in multi]
    ss = [float(r["ss_total_wall_s"]) for r in multi]
    for yi, a, b, c, d in zip(y, s2b, ss, sg_multi, isn_multi):
        vals = (a, b, c, d)
        ax.plot([min(vals), max(vals)], [yi, yi],
                color=fs.PALETTE["neutral_light"], lw=0.9, zorder=1)
        ax.scatter(a, yi, s=22, marker="o", color=blue, zorder=3,
                   edgecolor="white", linewidth=0.3)
        ax.scatter(b, yi, s=22, marker="s", color=grey, zorder=3,
                   edgecolor="white", linewidth=0.3)
        ax.scatter(c, yi, s=22, marker="^", color=green, zorder=3,
                   edgecolor="white", linewidth=0.3)
        ax.scatter(d, yi, s=22, marker="v", color=purple, zorder=3,
                   edgecolor="white", linewidth=0.3)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Wall time per community (s)")
    ax.set_xlim(0.5, 2500)
    ax.set_title("Multi-species community profiling", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "D")
    handles = [Line2D([], [], marker="o", color=blue, ls="", ms=3.5, label="Strain2bScan"),
               Line2D([], [], marker="s", color=grey, ls="", ms=3.5, label="StrainScan"),
               Line2D([], [], marker="^", color=green, ls="", ms=3.5, label="StrainGST"),
               Line2D([], [], marker="v", color=purple, ls="", ms=3.5, label="inStrain")]
    ax.xaxis.set_major_locator(FixedLocator([1, 10, 100, 1000]))
    ax.xaxis.set_major_formatter(FixedFormatter(["1", "10", "100", "1000"]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend(handles=handles, fontsize=6, loc="upper center",
              bbox_to_anchor=(0.5, -0.36), ncol=3, handletextpad=0.5,
              columnspacing=0.9, labelspacing=0.2, borderaxespad=0,
              frameon=False)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
