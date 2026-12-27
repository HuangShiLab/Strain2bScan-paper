#!/usr/bin/env python3
"""Rebuild Figure 3: native BcgI 2bRAD-M performance on the four ATCC DNA mocks.

The previous version rendered the metric columns as unlabelled grey bars. This
version replaces them with four quantitative panels:
  A  MSA-1002 host-DNA ladder (0, 90, 95, 99, 99.9% human)
  B  MSA-1002 DNA-input titration (0.001-1 ng)
  C  clean mocks MSA-1003/1005/1007 (F1 bars, BC-similarity points)
  D  species-level abundance recovery at 0% versus 99% host

Source: results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv and
        data/fig6_fig12_profiles.json
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
METRICS = ROOT / "results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv"
PROFILES = ROOT / "data/fig6_fig12_profiles.json"
OUT = ROOT / "figures/source_panels/fig06_native_2brad_mocks"


def load_native():
    rows = [r for r in csv.DictReader(open(METRICS), delimiter="\t")
            if r["kind"] == "2bRAD" and r["tool"] == "Strain2bScan" and r["variant"] == "164"]
    by_sample = {r["sample"]: r for r in rows}
    return by_sample


def f1_bc(r):
    return float(r["f1_at_1e_4"]), 1.0 - float(r["bray_curtis"])


def species_of(genome: str) -> str:
    parts = genome.split("__")[0].split("_")
    return " ".join(parts[:2])


def species_profile(key):
    prof = json.load(open(PROFILES)).get(key, {})
    agg = defaultdict(float)
    for genome, value in prof.items():
        if value > 0:
            agg[species_of(genome)] += value
    total = sum(agg.values()) or 1.0
    return {k: v / total for k, v in agg.items()}


def main():
    fs.setup(7.0)
    by = load_native()

    # ---- panel A: host ladder -------------------------------------------
    host_levels = [
        ("BcgI_MSA1002_0_1ng_1", "0"),
        ("BcgI_MSA1002_90_100ng_1", "90"),
        ("BcgI_MSA1002_95_100ng_1", "95"),
        ("BcgI_MSA1002_99_100ng_1", "99"),
        ("BcgI_MSA1002_99.9_100ng_1", "99.9"),
    ]
    host_rows = []
    for key, label in host_levels:
        r = by[key]
        host_rows.append((label, *f1_bc(r)))

    # ---- panel B: input titration ---------------------------------------
    inputs = [("0.001", 0.001), ("0.01", 0.01), ("0.1", 0.1), ("1", 1.0)]
    titr_rows = []
    for code, ng in inputs:
        r = by[f"BcgI_MSA1002_0_{code}ng_1"]
        titr_rows.append((ng, *f1_bc(r)))

    # ---- panel C: clean mocks -------------------------------------------
    clean = []
    for mock in ("MSA1003", "MSA1005", "MSA1007"):
        for rep in (1, 2, 3):
            r = by[f"BcgI_{mock}_0_100ng_{rep}"]
            clean.append((mock, rep, *f1_bc(r)))

    # ---- panel D: abundance recovery ------------------------------------
    truth = species_profile("BcgI_MSA1002_0_1ng_1|truth|164")
    obs0 = species_profile("BcgI_MSA1002_0_1ng_1|Strain2bScan|164")
    obs99 = species_profile("BcgI_MSA1002_99_100ng_1|Strain2bScan|164")
    species = sorted(set(truth) | set(obs0) | set(obs99))

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(152)))
    gs = fig.add_gridspec(2, 2, left=0.075, right=0.985, top=0.94, bottom=0.105,
                          wspace=0.30, hspace=0.42)

    blue, orange = fs.PALETTE["blue_main"], fs.PALETTE["orange"]
    ink, muted = fs.PALETTE["ink"], fs.PALETTE["muted"]

    # ---------------- A ----------------
    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(host_rows))
    f1 = [r[1] for r in host_rows]
    bc = [r[2] for r in host_rows]
    ax.axvspan(3.55, 4.45, color=fs.PALETTE["red_light"], alpha=0.25, lw=0, zorder=0)
    ax.plot(x, f1, "-o", color=blue, ms=3.4, lw=1.1, label="F1", zorder=3)
    ax.plot(x, bc, "-s", color=orange, ms=3.2, lw=1.1, label="Bray-Curtis similarity", zorder=3)
    for xi, yi in zip(x, f1):
        dx, dy, ha = (0, 5.5, "center")
        if xi == x[-1]:
            dx, dy, ha = (-8, -9, "right")
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points", xytext=(dx, dy),
                    ha=ha, fontsize=6, color=blue, zorder=6,
                    bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none"))
    ax.set_xticks(x)
    ax.set_xticklabels([r[0] for r in host_rows])
    ax.set_xlabel("Human DNA (%)")
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.13)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlim(-0.4, 4.4)
    fs.light_grid(ax, "y")
    ax.text(4.0, 1.09, "detection floor", ha="center", va="top",
            fontsize=6, color=fs.PALETTE["red"])
    fs.panel_label(ax, "A")
    ax.set_title("MSA-1002 host-DNA ladder", loc="left", fontsize=7, color=ink, pad=3)
    ax.legend(loc="lower left", fontsize=6, handlelength=1.2, labelspacing=0.2)

    # ---------------- B ----------------
    ax = fig.add_subplot(gs[0, 1])
    x = np.arange(len(titr_rows))
    f1 = [r[1] for r in titr_rows]
    bc = [r[2] for r in titr_rows]
    ax.axvspan(-0.45, 0.45, color=fs.PALETTE["red_light"], alpha=0.25, lw=0, zorder=0)
    ax.plot(x, f1, "-o", color=blue, ms=3.4, lw=1.1, label="F1", zorder=3)
    ax.plot(x, bc, "-s", color=orange, ms=3.2, lw=1.1, label="Bray-Curtis similarity", zorder=3)
    for xi, yi in zip(x, f1):
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points", xytext=(0, 5.5),
                    ha="center", fontsize=6, color=blue, zorder=6,
                    bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none"))
    ax.set_xticks(x)
    ax.set_xticklabels(["0.001", "0.01", "0.1", "1"])
    ax.set_xlabel("DNA input (ng)")
    ax.set_ylabel("Score")
    ax.set_ylim(0, 1.13)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlim(-0.4, 3.4)
    fs.light_grid(ax, "y")
    ax.text(0.0, 1.09, "below detection", ha="center", va="top",
            fontsize=6, color=fs.PALETTE["red"])
    fs.panel_label(ax, "B")
    ax.set_title("MSA-1002 input titration", loc="left", fontsize=7, color=ink, pad=3)

    # ---------------- C ----------------
    ax = fig.add_subplot(gs[1, 0])
    xs, labels, f1s, bcs = [], [], [], []
    pos = 0
    ticks, ticklabels = [], []
    for mock in ("MSA1003", "MSA1005", "MSA1007"):
        start = pos
        for _, rep, a, b in [r for r in clean if r[0] == mock]:
            xs.append(pos)
            f1s.append(a)
            bcs.append(b)
            pos += 1
        ticks.append((start + pos - 1) / 2)
        ticklabels.append(mock.replace("MSA", "MSA-"))
        pos += 0.8
    ax.bar(xs, f1s, width=0.72, color=fs.PALETTE["blue_secondary"], edgecolor="white",
           linewidth=0.3, label="F1", zorder=2)
    ax.scatter(xs, bcs, marker="D", s=11, color=orange, edgecolor="white", linewidth=0.3,
               zorder=4, label="Bray-Curtis similarity")
    for xi, yi in zip(xs, f1s):
        ax.annotate(f"{yi:.2f}", (xi, yi), textcoords="offset points", xytext=(0, 2.5),
                    ha="center", fontsize=6, color=ink, zorder=6,
                    bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none"))
    ax.axhline(0.9, color=muted, lw=0.5, ls=(0, (3, 2)), zorder=1)
    ax.set_xticks(ticks)
    ax.set_xticklabels(ticklabels)
    ax.set_ylim(0, 1.13)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("Score")
    ax.set_xlim(-0.8, pos - 0.6)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "C")
    ax.set_title("Clean mocks, three replicates", loc="left", fontsize=7, color=ink, pad=3)
    ax.legend(loc="upper left", fontsize=6, handlelength=1.2, labelspacing=0.2)

    # ---------------- D ----------------
    ax = fig.add_subplot(gs[1, 1])
    for sp, marker, color, label in (
        (obs0, "o", blue, "0% host"),
        (obs99, "s", orange, "99% host"),
    ):
        xs = [truth.get(s, 1e-6) for s in species]
        ys = [sp.get(s, 1e-6) for s in species]
        ax.scatter(xs, ys, s=11, marker=marker, facecolor=color, edgecolor="white",
                   linewidth=0.3, alpha=0.9, label=label, zorder=3)
    lim = (0.006, 0.2)
    ax.plot(lim, lim, color=muted, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("Truth species relative abundance")
    ax.set_ylabel("Observed relative abundance")
    fs.light_grid(ax, "both")
    fs.panel_label(ax, "D")
    ax.set_title("MSA-1002 composition, 0% vs 99% host", loc="left", fontsize=7, color=ink, pad=3)
    ax.legend(loc="upper left", fontsize=6, handletextpad=0.3, labelspacing=0.2)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
