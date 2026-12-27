#!/usr/bin/env python3
"""Rebuild Figure 5: accuracy across the complete 2,025-sample simulation pool."""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/sim2025_current/current_single_persample.tsv"
OUT = ROOT / "figures/source_panels/sim2025_summary"

SHORT = {
    "Akkermansia_muciniphila": "A. muciniphila",
    "Clostridioides_difficile": "C. difficile",
    "Cutibacterium_acnes": "C. acnes",
    "Escherichia_coli": "E. coli",
    "Fusobacterium_nucleatum": "F. nucleatum",
    "Klebsiella_pneumoniae": "K. pneumoniae",
    "Lactiplantibacillus_plantarum": "L. plantarum",
    "Mycobacterium_tuberculosis": "M. tuberculosis",
    "Phocaeicola_dorei": "P. dorei",
    "Porphyromonas_gingivalis": "P. gingivalis",
    "Prevotella_copri": "P. copri",
    "Salmonella_enterica": "S. enterica",
    "Staphylococcus_aureus": "S. aureus",
    "Staphylococcus_epidermidis": "S. epidermidis",
    "Streptococcus_pneumoniae": "S. pneumoniae",
}


def main():
    fs.setup(7.0)
    rows = list(csv.DictReader(open(DATA), delimiter="\t"))
    by_species = defaultdict(list)
    by_depth = defaultdict(list)
    by_strategy = defaultdict(list)
    for r in rows:
        by_species[r["species"]].append(r)
        by_depth[float(r["depth"])].append(r)
        by_strategy[r["strategy"]].append(r)

    ink, muted = fs.PALETTE["ink"], fs.PALETTE["muted"]
    blue, green, orange = fs.PALETTE["blue_main"], fs.PALETTE["green"], fs.PALETTE["orange"]

    fig = plt.figure(figsize=(fs.mm(183), fs.mm(88)))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 1.0, 0.80], left=0.145, right=0.985,
                          top=0.88, bottom=0.16, wspace=0.42)

    # ---- A per-species mean F1 ----
    ax = fig.add_subplot(gs[0, 0])
    order = sorted(by_species, key=lambda s: np.mean([float(r["f1"]) for r in by_species[s]]))
    vals = [np.mean([float(r["f1"]) for r in by_species[s]]) for s in order]
    y = np.arange(len(order))
    ax.barh(y, vals, height=0.68, color=blue, edgecolor="white", linewidth=0.3, zorder=2)
    for yi, v in zip(y, vals):
        ax.annotate(f"{v:.2f}", (v, yi), textcoords="offset points", xytext=(3, 0),
                    va="center", fontsize=5.2, color=ink)
    overall = np.mean([float(r["f1"]) for r in rows])
    ax.axvline(overall, color=muted, lw=0.6, ls=(0, (3, 2)), zorder=3)
    ax.plot([], [], color=muted, lw=0.6, ls=(0, (3, 2)),
            label=f"overall mean {overall:.3f}")
    ax.legend(loc="lower right", fontsize=5.2, handlelength=1.4, labelspacing=0.2,
              frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT.get(s, s) for s in order], fontsize=5.6, style="italic")
    ax.set_xlim(0, 1.12)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Mean F1")
    ax.set_title("Per-species accuracy (n = 2,025)", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "A", x=-0.22)

    # ---- B depth trend ----
    ax = fig.add_subplot(gs[0, 1])
    depths = [0.5, 1, 3, 5, 10]
    means, los, his = [], [], []
    for d in depths:
        v = np.array([float(r["f1"]) for r in by_depth[d]])
        means.append(v.mean())
        sem = v.std(ddof=1) / np.sqrt(len(v))
        los.append(v.mean() - 1.96 * sem)
        his.append(v.mean() + 1.96 * sem)
    ax.fill_between(depths, los, his, color=blue, alpha=0.18, lw=0, zorder=1)
    ax.plot(depths, means, "-o", color=blue, ms=3.4, lw=1.2, label="F1", zorder=4)
    for metric, color, marker in (("precision", green, "s"), ("recall", orange, "^")):
        vals = [np.mean([float(r[metric]) for r in by_depth[d]]) for d in depths]
        ax.plot(depths, vals, "--", color=color, lw=0.9, marker=marker, ms=2.4,
                label=metric.capitalize(), zorder=3)
    for d, m in zip(depths, means):
        if d in (depths[0], depths[-1]):
            dx, dy = (12, -2) if d == depths[0] else (0, -12)
            ax.annotate(f"{m:.3f}", (d, m), textcoords="offset points", xytext=(dx, dy),
                        ha="left" if dx else "center", fontsize=5.0, color=blue)
    ax.set_xscale("log")
    ax.set_xticks(depths)
    ax.set_xticklabels([str(d) for d in depths])
    ax.set_xlabel("Per-strain depth ($\\times$)")
    ax.set_ylabel("Mean score")
    ax.set_ylim(0.72, 0.92)
    ax.set_title("Depth trend", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "B")
    ax.legend(loc="lower right", fontsize=5.4, handlelength=1.4, labelspacing=0.2)

    # ---- C design contrast (dot-and-CI; avoids a truncated bar baseline) ----
    ax = fig.add_subplot(gs[0, 2])
    labels = ["Different\n0.95 clusters\n(n = 1,050)", "Same\n0.95 cluster\n(n = 975)"]
    keys = ["diff", "same"]
    vals = [np.array([float(r["f1"]) for r in by_strategy[k]]) for k in keys]
    rng = np.random.default_rng(7)
    for i, v in enumerate(vals):
        sem = v.std(ddof=1) / np.sqrt(len(v))
        # light vertical guide so each group reads as a unit
        ax.plot([i, i], [0.70, v.mean() - 1.96 * sem], color=fs.PALETTE["grid"],
                lw=2.2, solid_capstyle="butt", zorder=1)
        jitter = rng.normal(0, 0.035, size=min(200, len(v)))
        ax.scatter(i + jitter, rng.choice(v, size=len(jitter), replace=False), s=2.6,
                   color=fs.PALETTE["muted"], alpha=0.30, linewidth=0, zorder=2)
        ax.errorbar(i, v.mean(), yerr=1.96 * sem, color=ink, capsize=2.5, lw=0.6, zorder=4)
        ax.scatter(i, v.mean(), s=16, color=blue, edgecolor="white", linewidth=0.5, zorder=5)
        ax.annotate(f"{v.mean():.3f}", (i, v.mean() + 1.96 * sem + 0.006),
                    ha="center", va="bottom", fontsize=5.4, color=ink)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels)
    ax.set_ylabel("F1")
    ax.set_xlim(-0.5, 1.5)
    ax.set_ylim(0.70, 1.02)
    ax.set_title("Design contrast", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "C")

    paths = fs.save(fig, OUT, width_mm=183)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
