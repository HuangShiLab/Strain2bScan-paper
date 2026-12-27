#!/usr/bin/env python3
"""Rebuild Supplementary Fig S5: Strain2bScan vs StrainScan on three curated panels."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/species_expansion.tsv"
OUT = ROOT / "figures/source_panels/species_expansion"

LABELS = {
    "Akkermansia_muciniphila": "A. muciniphila",
    "Prevotella_copri": "P. copri",
    "Mycobacterium_tuberculosis": "M. tuberculosis",
}


def main():
    fs.setup(7.0)
    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    blue, grey = fs.PALETTE["blue_main"], fs.PALETTE["neutral"]
    ink = fs.PALETTE["ink"]

    fig, axes = plt.subplots(1, 3, figsize=(fs.mm(183), fs.mm(72)))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.20, wspace=0.42)

    x = np.arange(len(rows))
    width = 0.34

    # ---- A precision / recall ----
    ax = axes[0]
    s2b_p = [float(r["s2b_precision"]) for r in rows]
    ss_p = [float(r["ss_precision"]) if r["ss_precision"] not in ("DNF", "") else np.nan
            for r in rows]
    s2b_r = [float(r["s2b_recall"]) for r in rows]
    ss_r = [float(r["ss_recall"]) if r["ss_recall"] not in ("DNF", "") else np.nan
            for r in rows]
    ax.bar(x - width / 2, s2b_p, width, color=blue, edgecolor="white", linewidth=0.4,
           label="Precision", zorder=2)
    ax.bar(x + width / 2, ss_p, width, color=grey, edgecolor="white", linewidth=0.4,
           label="Precision (StrainScan)", zorder=2)
    ax.scatter(x - width / 2, s2b_r, marker="o", s=14, facecolor="white",
               edgecolor=blue, linewidth=0.7, zorder=4, label="Recall")
    ax.scatter(x + width / 2, ss_r, marker="s", s=14, facecolor="white",
               edgecolor=grey, linewidth=0.7, zorder=4, label="Recall (StrainScan)")
    for xi, v in zip(x, s2b_p):
        ax.annotate(f"{v:.2f}", (xi - width / 2, v), textcoords="offset points",
                    xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
    for xi, v in zip(x, ss_p):
        if np.isfinite(v):
            ax.annotate(f"{v:.2f}", (xi + width / 2, v), textcoords="offset points",
                        xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS.get(r["species"], r["species"]) for r in rows], style="italic")
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.18)
    ax.set_xlim(-0.55, len(rows) - 0.22)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title("Accuracy", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "A")

    # ---- B profiling time ----
    ax = axes[1]
    s2b_t = [float(r["s2b_profile_s"]) for r in rows]
    ss_t = [float(r["ss_profile_s"]) if r["ss_profile_s"].startswith("DNF") is False
            and r["ss_profile_s"] not in ("",) else np.nan for r in rows]
    ax.bar(x - width / 2, s2b_t, width, color=blue, edgecolor="white", linewidth=0.4,
           zorder=2)
    ax.bar(x + width / 2, ss_t, width, color=grey, edgecolor="white", linewidth=0.4,
           zorder=2)
    for xi, v in zip(x, s2b_t):
        ax.annotate(f"{v:.2f}", (xi - width / 2, v), textcoords="offset points",
                    xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
    for xi, v in zip(x, ss_t):
        if np.isfinite(v):
            ax.annotate(f"{v:.1f}", (xi + width / 2, v), textcoords="offset points",
                        xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
        else:
            ax.scatter([xi + width / 2], [0.55], marker="x", s=20, color=fs.PALETTE["red"],
                       linewidth=0.9, zorder=5)
            ax.annotate("DNF", (xi + width / 2, 0.62), ha="center", va="bottom",
                        fontsize=5.0, color=fs.PALETTE["red"], zorder=6,
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none"))
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS.get(r["species"], r["species"]) for r in rows], style="italic")
    ax.set_ylabel("Profiling time (s)")
    ax.set_ylim(0.4, 80)
    ax.set_xlim(-0.55, len(rows) - 0.22)
    ax.set_title("Profiling time", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "B")

    # ---- C peak memory ----
    ax = axes[2]
    s2b_m = [float(r["s2b_rss_mb"]) for r in rows]
    ss_m = [float(r["ss_rss_mb"]) if r["ss_rss_mb"] not in ("DNF", "") else np.nan
            for r in rows]
    ax.bar(x - width / 2, s2b_m, width, color=blue, edgecolor="white", linewidth=0.4,
           zorder=2)
    ax.bar(x + width / 2, ss_m, width, color=grey, edgecolor="white", linewidth=0.4,
           zorder=2)
    for xi, v in zip(x, s2b_m):
        ax.annotate(f"{v:.0f}", (xi - width / 2, v), textcoords="offset points",
                    xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
    for xi, v in zip(x, ss_m):
        if np.isfinite(v):
            ax.annotate(f"{v:.0f}", (xi + width / 2, v), textcoords="offset points",
                        xytext=(0, 2), ha="center", fontsize=5.0, color=ink)
        else:
            ax.scatter([xi + width / 2], [62], marker="x", s=20, color=fs.PALETTE["red"],
                       linewidth=0.9, zorder=5)
            ax.annotate("DNF", (xi + width / 2, 72), ha="center", va="bottom",
                        fontsize=5.0, color=fs.PALETTE["red"], zorder=6,
                        bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none"))
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([LABELS.get(r["species"], r["species"]) for r in rows], style="italic")
    ax.set_ylabel("Peak RSS (MiB)")
    ax.set_ylim(40, 5000)
    ax.set_xlim(-0.55, len(rows) - 0.22)
    ax.set_title("Peak memory", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "C")

    handles = [
        Line2D([], [], marker="s", color=blue, ls="", ms=4, label="Precision, Strain2bScan"),
        Line2D([], [], marker="s", color=grey, ls="", ms=4, label="Precision, StrainScan"),
        Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor=blue,
               color="none", ms=4, label="Recall, Strain2bScan"),
        Line2D([], [], marker="s", markerfacecolor="white", markeredgecolor=grey,
               color="none", ms=4, label="Recall, StrainScan"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4,
               fontsize=5.6, handlelength=1.2, columnspacing=1.0)

    paths = fs.save(fig, OUT, width_mm=183)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
