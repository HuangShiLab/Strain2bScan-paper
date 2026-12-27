#!/usr/bin/env python3
"""Rebuild Figure 1: Strain2bScan overview.

Three panels:
  A  reference construction (genomes -> 2bRAD tags -> 0.95 clusters -> marker DB)
  B  the two data modes and the digest-once profiling workflow
  C  depth-breadth quality control separating a genuine low-depth strain from a
     partial-marker shadow
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/overview"


def box(ax, x, y, w, h, text, fc, ec, fontsize=6, lw=0.6):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012",
                           facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2)
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize,
            color=fs.PALETTE["ink"], zorder=3, linespacing=1.25)


def arrow(ax, x1, y1, x2, y2, color=None):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                 mutation_scale=6, linewidth=0.6,
                                 color=color or fs.PALETTE["muted"], zorder=1))


def main():
    fs.setup(7.0)
    ink = fs.PALETTE["ink"]
    fig = plt.figure(figsize=(fs.mm(176), fs.mm(92)))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.92, 1.32, 1.0], left=0.02, right=0.985,
                          top=0.90, bottom=0.04, wspace=0.14)

    # ---------------- A reference construction ----------------
    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Reference construction", loc="left", fontsize=7, color=ink, pad=4)
    ax.text(-0.06, 1.02, "A", transform=ax.transAxes, fontsize=8, fontweight="bold",
            color=ink, ha="left", va="bottom")

    ref_fc = "#E8F0FA"
    ref_ec = fs.PALETTE["blue_secondary"]
    steps = [
        (0.855, "Reference genomes\nper species"),
        (0.685, "Type-IIB digestion\nsingle-copy 2bRAD tags\n(25–33 bp)"),
        (0.515, "Within-species clustering\n0.95 Jaccard"),
        (0.345, "Marker classification\ncore / cluster-specific /\nstrain-specific"),
        (0.175, "Cluster × marker\ndatabase"),
    ]
    for y, text in steps:
        box(ax, 0.10, y, 0.80, 0.105, text, ref_fc, ref_ec)
    for y in (0.855, 0.685, 0.515, 0.345):
        arrow(ax, 0.50, y, 0.50, y - 0.065)
    ax.text(0.50, 0.08, "one build per species panel", ha="center", va="center",
            fontsize=6, color=fs.PALETTE["muted"], style="italic")

    # ---------------- B profiling workflow ----------------
    ax = fig.add_subplot(gs[0, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.set_title("Digest-once profiling", loc="left", fontsize=7, color=ink, pad=4)
    ax.text(-0.06, 1.02, "B", transform=ax.transAxes, fontsize=8, fontweight="bold",
            color=ink, ha="left", va="bottom")

    box(ax, 0.03, 0.855, 0.42, 0.105, "Native BcgI\n2bRAD-M reads", "#E6F2E6",
        fs.PALETTE["green"])
    box(ax, 0.55, 0.855, 0.42, 0.105, "In-silico digested\nshotgun reads", "#E6F2E6",
        fs.PALETTE["green"])
    arrow(ax, 0.24, 0.855, 0.42, 0.795)
    arrow(ax, 0.76, 0.855, 0.58, 0.795)

    prof_fc = "#FDF1DC"
    prof_ec = fs.PALETTE["orange"]
    box(ax, 0.12, 0.700, 0.76, 0.090, "One digest per sample", prof_fc, prof_ec)
    flow = [
        (0.560, "Species gate + cross-species\nmarker restriction"),
        (0.430, "Cluster detection on\nunique markers"),
        (0.300, "Depth–breadth\nconsistency filter"),
        (0.170, "Abundance estimation"),
    ]
    for y, text in flow:
        box(ax, 0.10, y, 0.80, 0.090, text, prof_fc, prof_ec)
    for y in (0.700, 0.560, 0.430, 0.300):
        arrow(ax, 0.50, y, 0.50, y - 0.050)
    ax.text(0.50, 0.095, "marginal cost of another species = one panel search",
            ha="center", va="center", fontsize=6, color=fs.PALETTE["muted"], style="italic")

    # ---------------- C depth-breadth QC ----------------
    ax = fig.add_subplot(gs[0, 2])
    x = np.linspace(0.25, 9, 300)
    y = 1 - np.exp(-1.35 * x)
    ax.plot(x, y, color=fs.PALETTE["blue_main"], lw=1.2, zorder=2)
    ax.set_xlim(0, 9.2)
    ax.set_ylim(0, 1.05)
    ax.set_xticks([0, 2, 4, 6, 8])
    ax.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
    ax.set_xlabel("Estimated depth $\\lambda$ (reads / tag)", labelpad=2)
    ax.set_ylabel("Observed breadth")
    ax.set_title("Depth–breadth quality control", loc="left", fontsize=7, color=ink, pad=4)
    fs.panel_label(ax, "C", x=-0.14, y=1.02)
    fs.light_grid(ax, "both")

    # genuine low-depth strain
    ax.scatter([0.44], [0.39], s=22, color=fs.PALETTE["green"], zorder=4,
               edgecolor="white", linewidth=0.4)
    ax.annotate("genuine low-depth strain\n0.44×, breadth 0.39",
                xy=(0.44, 0.39), xytext=(1.25, 0.25), fontsize=6,
                color=fs.PALETTE["green"],
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-", color=fs.PALETTE["green"], lw=0.5,
                                shrinkA=2, shrinkB=2))
    # partial-marker shadow
    ax.scatter([7.7], [0.35], s=24, marker="x", color=fs.PALETTE["red"], zorder=4,
               linewidth=0.9)
    ax.annotate("partial-marker shadow\n7.7×, breadth 0.35",
                xy=(7.7, 0.35), xytext=(4.6, 0.47), fontsize=6,
                color=fs.PALETTE["red"],
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-", color=fs.PALETTE["red"], lw=0.5,
                                shrinkA=2, shrinkB=2))
    ax.plot([7.7, 7.7], [0, 0.35], color=fs.PALETTE["red"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.plot([0, 7.7], [0.35, 0.35], color=fs.PALETTE["red"], lw=0.6, ls=(0, (3, 2)), zorder=1)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
