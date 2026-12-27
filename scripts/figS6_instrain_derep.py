#!/usr/bin/env python3
"""Rebuild Supplementary Fig S6: inStrain requires a dereplicated reference."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/figS_instrain_derep"


def main():
    fs.setup(7.0)
    groups = ["Non-dereplicated\n164-genome reference", "Dereplicated\n98%-ANI reference"]
    values = np.array([[0.29, 1.00, 0.46], [0.97, 0.97, 0.99]])
    metrics = ["Precision", "Recall", "F1"]
    colors = [fs.PALETTE["blue_main"], fs.PALETTE["red"], fs.PALETTE["green"]]

    fig, ax = plt.subplots(figsize=(fs.mm(120), fs.mm(62)))
    fig.subplots_adjust(left=0.12, right=0.98, top=0.84, bottom=0.24)
    x = np.arange(len(groups))
    width = 0.24
    for i, (metric, color) in enumerate(zip(metrics, colors)):
        bars = ax.bar(x + (i - 1) * width, values[:, i], width, color=color,
                      edgecolor="white", linewidth=0.4, label=metric, zorder=2)
        for bar, value in zip(bars, values[:, i]):
            ax.text(bar.get_x() + bar.get_width() / 2, value + 0.02, f"{value:.2f}",
                    ha="center", va="bottom", fontsize=5.4, color=fs.PALETTE["ink"])
    ax.set_xticks(x)
    ax.set_xticklabels(groups)
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.16)
    ax.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
    ax.set_title("inStrain requires a dereplicated reference (MSA-1002 shotgun)",
                 loc="left", fontsize=7, color=fs.PALETTE["ink"], pad=3)
    fs.light_grid(ax, "y")
    ax.legend(loc="upper left", ncol=1, fontsize=5.6, handlelength=1.0,
              labelspacing=0.2)
    fs.panel_label(ax, "A")

    paths = fs.save(fig, OUT, width_mm=120)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
