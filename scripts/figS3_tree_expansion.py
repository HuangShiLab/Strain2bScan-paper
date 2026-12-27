#!/usr/bin/env python3
"""Rebuild Supplementary Fig S3: effect of expanding the unified tree 20 -> 28 species.

Paired dot plots compare the 20-species (variant 120) and 28-species (variant 164)
containment trees on the native BcgI mocks. Coincident markers are the result:
expanding the tree leaves every sample on the same call profile, and the only
visible displacement (MSA-1003 replicate 2, \u0394 F1 = -0.085) sits inside the
marker-depth noise floor.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
METRICS = ROOT / "results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv"
OUT = ROOT / "figures/source_panels/figS_tree_expansion"


def load():
    rows = [r for r in csv.DictReader(open(METRICS), delimiter="\t")
            if r["kind"] == "2bRAD" and r["tool"] == "Strain2bScan"]
    out = {}
    for r in rows:
        out[(r["sample"], r["variant"])] = (float(r["f1_at_1e_4"]), 1 - float(r["bray_curtis"]))
    return out


def main():
    fs.setup(7.0)
    d = load()

    conditions = [
        ("MSA-1002  0.001 ng", "BcgI_MSA1002_0_0.001ng_1", "MSA-1002"),
        ("MSA-1002  0.01 ng", "BcgI_MSA1002_0_0.01ng_1", "MSA-1002"),
        ("MSA-1002  0.1 ng", "BcgI_MSA1002_0_0.1ng_1", "MSA-1002"),
        ("MSA-1002  1 ng", "BcgI_MSA1002_0_1ng_1", "MSA-1002"),
        ("MSA-1003  rep 1", "BcgI_MSA1003_0_100ng_1", "MSA-1003"),
        ("MSA-1003  rep 2", "BcgI_MSA1003_0_100ng_2", "MSA-1003"),
        ("MSA-1003  rep 3", "BcgI_MSA1003_0_100ng_3", "MSA-1003"),
    ]
    colours = {"MSA-1002": fs.PALETTE["blue_main"], "MSA-1003": fs.PALETTE["orange"]}

    fig, axes = plt.subplots(1, 2, figsize=(fs.mm(176), fs.mm(58)), sharey=True)
    fig.subplots_adjust(left=0.185, right=0.985, top=0.80, bottom=0.215, wspace=0.08)

    metrics = ((0, "F1", "A"), (1, "Bray\u2013Curtis similarity", "B"))
    for ax, (metric_index, xlabel, letter) in zip(axes, metrics):
        y = list(range(len(conditions)))[::-1]
        for yi, (label, sample, mock) in zip(y, conditions):
            v20 = d[(sample, "120")][metric_index]
            v28 = d[(sample, "164")][metric_index]
            ax.plot([v20, v28], [yi, yi], color=colours[mock], lw=0.9, alpha=0.45, zorder=2)
            # Nested marker sizes: where the two trees agree exactly, the filled
            # 28-species dot sits inside the open 20-species ring and both stay visible.
            ax.scatter(v20, yi, s=30, facecolors="white", edgecolors=colours[mock],
                       linewidths=0.8, zorder=3)
            ax.scatter(v28, yi, s=11, color=colours[mock], zorder=4)
        ax.set_yticks(y)
        ax.set_yticklabels([c[0] for c in conditions], fontsize=6.4)
        ax.set_xlabel(xlabel)
        ax.set_xlim(0.30, 1.06)
        ax.set_xticks([0.4, 0.6, 0.8, 1.0])
        fs.light_grid(ax, "x")
        fs.panel_label(ax, letter, x=-0.02 if letter == "B" else -0.42, y=1.04)

    # Annotate the one visible displacement.
    ax = axes[0]
    yi = 1  # MSA-1003 rep 2
    ax.annotate("\u0394 = \u22120.085", xy=(0.795, yi), xytext=(0.60, yi + 0.52),
                fontsize=6, color=fs.PALETTE["muted"], ha="center",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"),
                arrowprops=dict(arrowstyle="-", lw=0.5, color=fs.PALETTE["muted"],
                                shrinkA=1, shrinkB=2))

    handles = [Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor=".35",
                      markersize=6.2, lw=0, label="20-species tree"),
               Line2D([], [], marker="o", color=".35", markersize=3.4, lw=0,
                      label="28-species tree"),
               Line2D([], [], color=colours["MSA-1002"], lw=2.2, label="MSA-1002 titration"),
               Line2D([], [], color=colours["MSA-1003"], lw=2.2, label="MSA-1003 replicates")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.55, -0.02), ncol=4,
               fontsize=6, handlelength=1.1, columnspacing=1.2)

    fig.text(0.012, 0.975,
             "Reference-tree expansion: 20 \u2192 28 species",
             ha="left", va="top", fontsize=7, fontweight="bold", color=fs.PALETTE["ink"])

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
