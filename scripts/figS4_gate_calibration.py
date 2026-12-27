#!/usr/bin/env python3
"""Rebuild Supplementary Fig S4: species-gate calibration on the 55-species panel."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/gate_calibration"


def load(name):
    return list(csv.DictReader(open(ROOT / f"results/{name}"), delimiter="\t"))


def xy(rows, key):
    return [float(r["frac"]) for r in rows], [float(r[key]) for r in rows]


def main():
    fs.setup(7.0)
    normal = load("gate_calibration_normaldepth.tsv")
    low = load("gate_calibration_lowdepth.tsv")
    floor50 = load("gate_calibration_floor50.tsv")

    green, blue, orange = fs.PALETTE["green"], fs.PALETTE["blue_main"], fs.PALETTE["orange"]
    ink = fs.PALETTE["ink"]

    fig, axes = plt.subplots(1, 2, figsize=(fs.mm(176), fs.mm(75)))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.84, bottom=0.20, wspace=0.32)

    # ---- A: normal depth, floor 200 vs floor 50 ----
    ax = axes[0]
    for rows, ls, lw, alpha in ((normal, "-", 1.1, 1.0), (floor50, "--", 0.9, 0.75)):
        x, y = xy(rows, "sp_precision")
        ax.plot(x, y, ls, color=green, lw=lw, marker="o", ms=2.4, alpha=alpha, zorder=3)
        x, y = xy(rows, "sp_recall")
        ax.plot(x, y, ls, color=blue, lw=lw, marker="s", ms=2.4, alpha=alpha, zorder=3)
    ax.axvspan(-0.005, 0.065, color=fs.PALETTE["blue_light"], alpha=0.16, lw=0, zorder=0)
    ax.set_xlim(-0.01, 0.31)
    ax.set_ylim(0.65, 1.03)
    ax.set_yticks([0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Breadth fraction (--min-species-marker-frac)")
    ax.set_ylabel("Species score")
    ax.set_title("Normal depth: floor 200 vs 50", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "A")
    # The note sits in the empty lower-left corner with a near-vertical leader so
    # that it never crosses the recall curve.
    ax.annotate("floor 50 at breadth 0:\nprecision 0.968, 8 false species",
                xy=(0.004, 0.958), xytext=(0.012, 0.668), fontsize=6, color=fs.PALETTE["red"],
                ha="left", va="bottom",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-|>", color=fs.PALETTE["red"], lw=0.5,
                                mutation_scale=4, shrinkA=2, shrinkB=1))

    # ---- B: low depth, floor 200 ----
    ax = axes[1]
    x, y = xy(low, "sp_precision")
    ax.plot(x, y, "-", color=green, lw=1.1, marker="o", ms=2.4, zorder=3)
    x, y = xy(low, "sp_recall")
    ax.plot(x, y, "-", color=blue, lw=1.1, marker="s", ms=2.4, zorder=3)
    x, y = xy(low, "strain_recall")
    ax.plot(x, y, "--", color=orange, lw=1.0, marker="^", ms=2.4, zorder=3)
    ax.axvspan(-0.005, 0.065, color=fs.PALETTE["blue_light"], alpha=0.16, lw=0, zorder=0)
    ax.set_xlim(-0.01, 0.31)
    ax.set_ylim(0.10, 1.03)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Breadth fraction (--min-species-marker-frac)")
    ax.set_ylabel("Score")
    ax.set_title("Low depth: breadth trades recall", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "B")
    ax.text(0.028, 0.115, "selected gate", rotation=90, ha="center", va="bottom",
            fontsize=6, color=fs.PALETTE["muted"])

    handles = [
        Line2D([], [], color=green, marker="o", ms=3, lw=1.1, label="Species precision"),
        Line2D([], [], color=blue, marker="s", ms=3, lw=1.1, label="Species recall"),
        Line2D([], [], color=orange, marker="^", ms=3, lw=1.0, ls="--", label="Strain recall"),
        Line2D([], [], color=fs.PALETTE["muted"], lw=0.9, ls="--", label="dashed = floor 50 (A)"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4,
               fontsize=6, handlelength=1.5, columnspacing=1.0)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
