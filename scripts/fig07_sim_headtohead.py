#!/usr/bin/env python3
"""Rebuild Figure 7: matched 225-sample head-to-head.

A-C  precision / recall / F1 across per-strain depth for four tools
D    paired mean differences with bootstrap 95% CIs (completed pairs and
     failure-as-absence sensitivity)
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/sim_headtohead"


def rows(path):
    return list(csv.DictReader(open(ROOT / path), delimiter="\t"))


def main():
    fs.setup(7.0)
    pair = rows("results/strainscan_rerun/current_single_by_depth.tsv")
    sg = rows("results/strainge_rerun/simulation_single_by_depth.tsv")
    isn = rows("results/instrain_sim225/by_depth.tsv")
    unc = rows("results/strainscan_rerun/current_uncertainty_summary.tsv")

    d_pair = [float(r["group"]) for r in pair]
    d_sg = [float(r["depth"]) for r in sg]
    d_isn = [float(r["group"]) for r in isn]

    series = {
        "Strain2bScan": (d_pair, [float(r["s2b_precision"]) for r in pair],
                         [float(r["s2b_recall"]) for r in pair],
                         [float(r["s2b_f1"]) for r in pair], fs.PALETTE["blue_main"], "o", "-"),
        "StrainScan": (d_pair, [float(r["ss_precision"]) for r in pair],
                       [float(r["ss_recall"]) for r in pair],
                       [float(r["ss_f1"]) for r in pair], fs.PALETTE["neutral"], "s", "--"),
        "StrainGST": (d_sg, [float(r["precision"]) for r in sg],
                      [float(r["recall"]) for r in sg], [float(r["f1"]) for r in sg],
                      fs.PALETTE["green"], "^", "-."),
        "inStrain": (d_isn, [float(r["median_precision"]) for r in isn],
                     [float(r["median_recall"]) for r in isn],
                     [float(r["median_f1"]) for r in isn], fs.PALETTE["purple"], "v", ":"),
    }

    ink = fs.PALETTE["ink"]
    # Coincident points (e.g. precision 1.000 for three tools) are drawn with
    # nested marker sizes so that every series stays visible instead of the last
    # one drawn hiding the others.
    MS = {"Strain2bScan": 6.2, "StrainScan": 4.6, "StrainGST": 3.1, "inStrain": 3.1}
    ZO = {"Strain2bScan": 3.0, "StrainScan": 3.4, "StrainGST": 3.8, "inStrain": 4.2}
    fig = plt.figure(figsize=(fs.mm(176), fs.mm(118)))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.88, bottom=0.10,
                          wspace=0.30, hspace=0.40)

    for idx, (letter, metric, title) in enumerate(
            (("A", 1, "Precision"), ("B", 2, "Recall"), ("C", 3, "F1"))):
        ax = fig.add_subplot(gs[idx // 2, idx % 2])
        for name, (ds, p, r, f, color, marker, ls) in series.items():
            y = p if metric == 1 else r if metric == 2 else f
            ax.plot(ds, y, marker=marker, color=color, ls=ls, ms=MS[name], lw=1.0,
                    label=name, zorder=ZO[name],
                    markeredgecolor="white", markeredgewidth=0.25)
        ax.set_xscale("log")
        ax.set_xticks([0.5, 1, 3, 5, 10])
        ax.set_xticklabels(["0.5", "1", "3", "5", "10"])
        ax.set_xlim(0.42, 11.8)
        ax.set_xlabel("Per-strain depth ($\\times$)")
        ax.set_ylabel(title)
        ax.set_ylim(0, 1.08)
        ax.set_yticks([0, 0.25, 0.50, 0.75, 1.00])
        ax.set_title(title, loc="left", fontsize=7, color=ink, pad=3)
        fs.light_grid(ax, "y")
        fs.panel_label(ax, letter)


    # ---- D forest plot ----
    ax = fig.add_subplot(gs[1, 1])
    labels = [
        "Recall\n(completed)",
        "F1\n(completed)",
        "Recall\n(failure-as-absence)",
    ]
    keys = [
        "current_completed_single_species:recall_difference",
        "current_completed_single_species:f1_difference",
        "current_failure_as_absence:recall_difference",
    ]
    vals = {r["analysis"]: (float(r["point"]), float(r["ci_low"]), float(r["ci_high"]))
            for r in unc if r["point"] not in ("nan", "")}
    y = np.arange(len(keys))[::-1]
    for yi, key, label in zip(y, keys, labels):
        point, lo, hi = vals[key]
        significant = lo > 0
        color = fs.PALETTE["blue_main"] if significant else fs.PALETTE["neutral"]
        ax.plot([lo, hi], [yi, yi], color=color, lw=1.0, zorder=2)
        ax.scatter([point], [yi], s=24, color=color, zorder=3,
                   edgecolor="white", linewidth=0.4)
        ax.annotate(f"{point:+.3f} ({lo:+.3f} to {hi:+.3f})",
                    (hi, yi), textcoords="offset points", xytext=(6, 0),
                    va="center", fontsize=6, color=ink)
    ax.axvline(0, color=fs.PALETTE["red"], lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6)
    ax.tick_params(axis="y", pad=1)
    ax.set_xlim(-0.16, 0.40)
    ax.set_xlabel("Strain2bScan minus StrainScan (paired mean difference)")
    ax.set_title("Paired differences, 95% CI", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "D")

    handles = [
        Line2D([], [], color=fs.PALETTE["blue_main"], marker="o", ms=MS["Strain2bScan"],
               lw=1.0, label="Strain2bScan"),
        Line2D([], [], color=fs.PALETTE["neutral"], marker="s", ms=MS["StrainScan"],
               lw=1.0, ls="--", label="StrainScan"),
        Line2D([], [], color=fs.PALETTE["green"], marker="^", ms=MS["StrainGST"],
               lw=1.0, ls="-.", label="StrainGST"),
        Line2D([], [], color=fs.PALETTE["purple"], marker="v", ms=MS["inStrain"],
               lw=1.0, ls=":", label="inStrain"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4,
               fontsize=6, handlelength=1.5, columnspacing=1.4)
    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
