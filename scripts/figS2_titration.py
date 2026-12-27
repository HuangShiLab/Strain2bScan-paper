#!/usr/bin/env python3
"""Rebuild Supplementary Fig S2: MSA-1002 DNA-input titration."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/mock_msa1002_titration.tsv"
OUT = ROOT / "figures/source_panels/mock_msa1002_titration"


def main():
    fs.setup(7.0)
    lines = [ln for ln in open(DATA) if not ln.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    x = np.arange(len(rows))
    ing = [float(r["dna_input_ng"]) for r in rows]
    prec = [float(r["species_precision"]) for r in rows]
    rec = [float(r["species_recall"]) for r in rows]
    reads = [int(r["reads"]) for r in rows]
    detected = [int(r["n_detected"]) for r in rows]

    fig, ax = plt.subplots(figsize=(fs.mm(114), fs.mm(62)))
    fig.subplots_adjust(left=0.12, right=0.97, top=0.86, bottom=0.20)

    blue, green = fs.PALETTE["blue_main"], fs.PALETTE["green"]
    ax.plot(x, prec, "-s", color=green, ms=3.6, lw=1.1, label="Species precision", zorder=3)
    ax.plot(x, rec, "-o", color=blue, ms=3.6, lw=1.1, label="Species recall", zorder=3)
    # Precision is flat at 1.00, so it is labelled once at the last point instead
    # of repeating 1.00 over every marker.
    ax.annotate(f"{prec[-1]:.2f}", (x[-1], prec[-1]), textcoords="offset points",
                xytext=(0, 7), ha="center", fontsize=6, color=green)
    for xi, yi in zip(x, rec):
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points", xytext=(0, -11),
                    ha="center", fontsize=6, color=blue)
    for xi, r, d in zip(x, reads, detected):
        ax.annotate(f"{r/1e6:.2f} M reads\n{d}/20 species" if r >= 1e6 else
                    f"{r/1e3:.0f}k reads\n{d}/20 species",
                    (xi, 0.06), ha="center", va="bottom", fontsize=6,
                    color=fs.PALETTE["muted"])
    ax.axvspan(-0.4, 0.4, color=fs.PALETTE["red_light"], alpha=0.25, lw=0, zorder=0)
    ax.text(0.0, 1.145, "below detection", ha="center", va="top", fontsize=6,
            color=fs.PALETTE["red"])
    ax.set_xticks(x)
    ax.set_xticklabels(["0.001", "0.01", "0.1", "1"])
    ax.set_xlabel("DNA input (ng)")
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.18)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlim(-0.5, len(rows) - 0.5)
    ax.set_title("MSA-1002 native BcgI 2bRAD-M input titration", loc="left",
                 fontsize=7, color=fs.PALETTE["ink"], pad=3)
    fs.light_grid(ax, "y")
    ax.legend(loc="center right", fontsize=6, handlelength=1.4, labelspacing=0.2)

    paths = fs.save(fig, OUT, width_mm=114)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
