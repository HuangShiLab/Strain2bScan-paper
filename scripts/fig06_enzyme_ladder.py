#!/usr/bin/env python3
"""Rebuild Figure 6: the enzyme ladder as a marker-density control."""

from __future__ import annotations

import csv
import statistics
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
ACC = ROOT / "results/enzyme_sweep_225/by_species_enzyme.tsv"
PROV = ROOT / "results/enzyme_sweep_225/database_provenance.tsv"
OUT = ROOT / "figures/source_panels/enzyme_sweep"


def main():
    fs.setup(7.0)
    acc = list(csv.DictReader(open(ACC), delimiter="\t"))
    prov = list(csv.DictReader(open(PROV), delimiter="\t"))

    by_enz = defaultdict(list)
    for r in acc:
        by_enz[int(r["enzyme_count"])].append(r)
    enzymes = sorted(by_enz)

    precision = [statistics.median(float(r["median_precision"]) for r in by_enz[e]) for e in enzymes]
    recall = [statistics.median(float(r["median_recall"]) for r in by_enz[e]) for e in enzymes]
    f1 = [statistics.median(float(r["median_f1"]) for r in by_enz[e]) for e in enzymes]

    markers = []
    clusters = []
    for e in enzymes:
        vals = [int(r["strain_specific_markers"]) for r in prov if int(r["enzyme_count"]) == e]
        cl = [int(r["n_clusters"]) for r in prov if int(r["enzyme_count"]) == e]
        markers.append(statistics.median(vals))
        clusters.append(statistics.median(cl))

    blue, green, orange = fs.PALETTE["blue_main"], fs.PALETTE["green"], fs.PALETTE["orange"]
    ink = fs.PALETTE["ink"]

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(82)))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.05], left=0.08, right=0.93,
                          top=0.88, bottom=0.20, wspace=0.42)

    # ---- A accuracy ----
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(enzymes))
    ax.plot(x, precision, "-o", color=blue, ms=3.4, lw=1.2, label="Precision", zorder=3)
    ax.plot(x, recall, "-s", color=green, ms=3.2, lw=1.2, label="Recall", zorder=3)
    ax.plot(x, f1, "-^", color=orange, ms=3.2, lw=1.2, label="F1", zorder=3)
    for xi, yi in zip(x, f1):
        dx, dy = (9, -7) if xi in (1, 2) else ((10, 2) if xi == 3 else (0, -13))
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points", xytext=(dx, dy),
                    ha="left" if dx else "center", fontsize=6, color=orange)
    ax.set_xticks(x)
    ax.set_xticklabels([str(e) for e in enzymes])
    ax.set_xlabel("Number of enzymes")
    ax.set_ylabel("Median score across 15 species")
    ax.set_ylim(0.25, 1.08)
    ax.set_yticks([0.25, 0.50, 0.75, 1.00])
    ax.set_xlim(-0.35, len(enzymes) - 0.65)
    ax.set_title("Accuracy across the enzyme ladder", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "A")
    ax.legend(loc="lower right", fontsize=6, handlelength=1.4, labelspacing=0.2)

    # ---- B marker yield (single log axis; cluster count annotated, no twin axis) ----
    ax = fig.add_subplot(gs[0, 1])
    ax.plot(x, markers, "-o", color=fs.PALETTE["purple"], ms=3.4, lw=1.2,
            label="Strain-specific markers", zorder=3)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([str(e) for e in enzymes])
    ax.set_xlabel("Number of enzymes")
    ax.set_ylabel("Median strain-specific markers")
    ax.set_ylim(600, 40000)
    ax.set_xlim(-0.35, len(enzymes) - 0.65)
    fs.light_grid(ax, "y")
    for xi, yi, ci in zip(x, markers, clusters):
        ax.annotate(f"{yi:,}", (xi, yi), textcoords="offset points", xytext=(0, 6),
                    ha="center", fontsize=6, color=fs.PALETTE["purple"])
    # Cluster counts are a resolution annotation, not a data series: state them
    # once in the free upper-left corner instead of labelling each point, where
    # the labels sat on top of the rising curve.
    lo = [c for e, c in zip(enzymes, clusters) if e <= 8]
    hi = [c for e, c in zip(enzymes, clusters) if e > 8]
    cluster_note = (f"{lo[0]} clusters at 1\u20138 enzymes, "
                    f"{hi[0]} at {enzymes[-1]} enzymes")
    ax.text(0.02, 0.985, "Resolution: " + cluster_note, transform=ax.transAxes,
            fontsize=6, color=fs.PALETTE["neutral"], va="top", ha="left")
    ax.set_title("Marker yield", loc="left", fontsize=7, color=ink, pad=3)
    fs.panel_label(ax, "B")
    handles = [
        plt.Line2D([], [], color=fs.PALETTE["purple"], marker="o", ms=3, lw=1.2,
                   label="Strain-specific markers"),
    ]
    ax.legend(handles=handles, loc="lower right", fontsize=6, handlelength=1.4,
              labelspacing=0.2)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
