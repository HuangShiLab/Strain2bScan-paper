#!/usr/bin/env python3
"""Rebuild Figure 2: 2bRAD tags track genome-wide strain distance; 16S rRNA gene does not.

A  per-species Spearman rho with 95% CIs (forest plot)
B  rank-rank scatter for all 15 panels, ordered from lowest to highest 16S concordance
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
STAT = ROOT / "results/mash_2brad_vs_16s_recomputed.tsv"
PAIR = ROOT / "results/pairdist"
OUT = ROOT / "figures/source_panels/mash_2brad_vs_16s"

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


def rank(v):
    order = np.argsort(np.argsort(v))
    return order / max(len(v) - 1, 1)


def main():
    fs.setup(7.0)
    stat = [r for r in csv.DictReader(
        (ln for ln in open(STAT) if not ln.startswith("#")), delimiter="\t")]
    stat.sort(key=lambda r: float(r["sp_16s"]))

    blue, red = fs.PALETTE["blue_main"], fs.PALETTE["red"]
    ink, muted = fs.PALETTE["ink"], fs.PALETTE["muted"]

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(188)))
    gs = fig.add_gridspec(4, 5, height_ratios=[2.0, 1.0, 1.0, 1.0],
                          left=0.135, right=0.985, top=0.965, bottom=0.055,
                          hspace=0.42, wspace=0.34)

    # ---- A forest plot ----
    ax = fig.add_subplot(gs[0, :])
    y = np.arange(len(stat))[::-1]
    for yi, r in zip(y, stat):
        for key, lo, hi, color, marker in (
            ("sp_2brad", "2brad_lo", "2brad_hi", blue, "o"),
            ("sp_16s", "16s_lo", "16s_hi", red, "s"),
        ):
            v, l, h = float(r[key]), float(r[lo]), float(r[hi])
            ax.plot([l, h], [yi, yi], color=color, lw=0.8, alpha=0.8, zorder=2)
            ax.scatter([v], [yi], s=18, marker=marker, color=color, zorder=3,
                       edgecolor="white", linewidth=0.3)
    ax.set_yticks(y)
    ax.set_yticklabels([SHORT.get(r["species"], r["species"]) for r in stat],
                       fontsize=6, style="italic")
    ax.set_xlim(-0.35, 1.05)
    ax.set_xticks([-0.25, 0, 0.25, 0.50, 0.75, 1.00])
    ax.axvline(0, color=muted, lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xlabel("Spearman $\\rho$ versus whole-genome distance")
    ax.set_title("Per-species distance concordance (95% CI)", loc="left",
                 fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    ax.legend(handles=[
        plt.Line2D([], [], color=blue, marker="o", ms=3, lw=1, label="2bRAD tags"),
        plt.Line2D([], [], color=red, marker="s", ms=3, lw=1, label="16S rRNA gene"),
    ], loc="lower right", bbox_to_anchor=(1.0, 1.005), ncol=2, fontsize=6,
        handlelength=1.2, labelspacing=0.2, columnspacing=1.2, borderaxespad=0,
        borderpad=0.1)
    fs.panel_label(ax, "A", x=-0.11, y=1.02)

    # ---- B rank-rank grid ----
    for idx, r in enumerate(stat):
        row, col = 1 + idx // 5, idx % 5
        ax = fig.add_subplot(gs[row, col])
        species = r["species"]
        pairs = list(csv.DictReader(open(PAIR / f"{species}.tsv"), delimiter="\t"))
        wgs = np.array([float(p["wgs_dist"]) for p in pairs])
        brad = np.array([float(p["brad_dist"]) for p in pairs])
        s16 = np.array([float(p["s16_dist"]) for p in pairs])
        ax.scatter(rank(wgs), rank(brad), s=1.4, color=blue, alpha=0.35,
                   linewidth=0, rasterized=True, zorder=2)
        ax.scatter(rank(wgs), rank(s16), s=1.4, color=red, alpha=0.30,
                   linewidth=0, rasterized=True, zorder=2)
        ax.plot([0, 1], [0, 1], color=muted, lw=0.5, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xticks([0, 0.5, 1])
        ax.set_yticks([0, 0.5, 1])
        ax.tick_params(labelsize=6, width=0.4, length=1.6)
        ax.set_title(f"{SHORT.get(species, species)}\n"
                     f"$\\rho$ {float(r['sp_2brad']):.2f} / {float(r['sp_16s']):.2f}",
                     loc="left", fontsize=6, color=ink, pad=2, style="italic")
        if col == 0:
            ax.set_ylabel("Marker-distance rank", fontsize=6)
        if row == 3:
            ax.set_xlabel("Whole-genome-distance rank", fontsize=6)
        fs.light_grid(ax, "both")
        if idx == 0:
            fs.panel_label(ax, "B", x=-0.28, y=1.18)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
