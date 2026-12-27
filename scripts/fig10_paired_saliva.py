#!/usr/bin/env python3
"""Rebuild Figure 10: full-depth paired WMS / native 2bRAD saliva reanalysis."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/saliva_fig08"


def rows(path):
    return list(csv.DictReader(open(ROOT / path), delimiter="\t"))


def main():
    fs.setup(7.0)
    per = rows("results/wms32_rebuild/per_sample_summary.tsv")
    abundance = rows("results/wms32_rebuild/call_class_abundance_summary.tsv")
    wms_ml = rows("results/wms32_rebuild/wms32_temporal_ml.tsv")
    nat_ml = rows("results/saliva_permanova.tsv")
    species = rows("results/wms32_rebuild/wms32_perspecies_subject.tsv")

    blue, orange, grey = fs.PALETTE["blue_main"], fs.PALETTE["orange"], fs.PALETTE["neutral"]
    ink = fs.PALETTE["ink"]

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(132)))
    gs = fig.add_gridspec(2, 3, left=0.08, right=0.985, top=0.94, bottom=0.10,
                          wspace=0.42, hspace=0.45)

    # ---- A WMS vs native calls per sample ----
    ax = fig.add_subplot(gs[0, 0])
    wms = np.array([int(r["wms_calls"]) for r in per])
    nat = np.array([int(r["native_calls"]) for r in per])
    shared = np.array([int(r["shared_calls"]) for r in per])
    ax.scatter(wms, nat, s=12 + 40 * shared / max(shared.max(), 1), color=blue,
               alpha=0.75, edgecolor="white", linewidth=0.3, zorder=3)
    lim = (0, max(wms.max(), nat.max()) * 1.08)
    ax.plot(lim, lim, color=grey, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("WMS strain-cluster calls")
    ax.set_ylabel("Native 2bRAD calls")
    ax.set_title("Paired calls per library", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "both")
    fs.panel_label(ax, "A")
    ax.text(0.03, 0.96, f"point size = shared calls ({shared.min()}\u2013{shared.max()})",
            transform=ax.transAxes,
            fontsize=6, color=fs.PALETTE["muted"], va="top",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none"))

    # ---- B modality-detected abundance partition ----
    ax = fig.add_subplot(gs[0, 1])
    mods = ["WMS", "native_2bRAD"]
    labels = ["WMS", "Native 2bRAD"]
    shared_frac = []
    unique_frac = []
    for mod in mods:
        sh = [float(r["fraction_of_modality_detected_abundance"]) for r in abundance
              if r["modality"] == mod and r["group"] == "shared"][0]
        shared_frac.append(sh)
        unique_frac.append(1 - sh)
    y = np.arange(len(mods))[::-1]
    ax.barh(y, shared_frac, height=0.5, color=blue, edgecolor="white", linewidth=0.4,
            label="Shared", zorder=2)
    ax.barh(y, unique_frac, left=shared_frac, height=0.5, color=orange,
            edgecolor="white", linewidth=0.4, label="Unique", zorder=2)
    for yi, sh in zip(y, shared_frac):
        ax.annotate(f"{sh*100:.1f}% shared", (sh / 2, yi), ha="center", va="center",
                    fontsize=6, color="white", fontweight="bold")
        ax.annotate(f"{(1-sh)*100:.1f}%\nunique", (sh + (1 - sh) / 2, yi), ha="center",
                    va="center", fontsize=6, color=fs.PALETTE["ink"], linespacing=0.9)

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Fraction of modality-detected abundance")
    ax.set_title("Shared versus unique abundance", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "B")


    # ---- C R2 ----
    ax = fig.add_subplot(gs[0, 2])
    metrics = ["species", "strain"]
    x = np.arange(len(metrics))
    width = 0.34
    nat_r2 = [float(next(r for r in nat_ml if r["factor"] == "subject" and r["level"] == m)["R2"])
              for m in metrics]
    wms_r2 = [float(next(r for r in wms_ml if r["factor"] == "subject" and r["level"] == m)["R2"])
              for m in metrics]
    ax.bar(x - width / 2, nat_r2, width, color=blue, edgecolor="white", linewidth=0.4,
           label="Native 2bRAD", zorder=2)
    ax.bar(x + width / 2, wms_r2, width, color=orange, edgecolor="white", linewidth=0.4,
           label="Full-depth WMS", zorder=2)
    for xi, v in zip(x - width / 2, nat_r2):
        ax.annotate(f"{v:.2f}", (xi, v), textcoords="offset points", xytext=(0, 2),
                    ha="center", fontsize=6, color=ink)
    for xi, v in zip(x + width / 2, wms_r2):
        ax.annotate(f"{v:.2f}", (xi, v), textcoords="offset points", xytext=(0, 2),
                    ha="center", fontsize=6, color=ink)
    ax.set_xticks(x)
    ax.set_xticklabels(["Species", "Strain"])
    ax.set_ylabel("PERMANOVA $R^2$")
    ax.set_ylim(0, 0.95)
    ax.set_title("Subject structure", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "C")
    ax.legend(loc="upper right", fontsize=6, handlelength=1.2, labelspacing=0.2)

    # ---- D LOTO accuracy ----
    ax = fig.add_subplot(gs[1, 0])
    nat_loto = [float(next(r for r in nat_ml if r["factor"] == "subject" and r["level"] == m)["LOO_1NN_acc"])
                for m in metrics]
    wms_loto = [float(next(r for r in wms_ml if r["factor"] == "subject" and r["level"] == m)["LOO_1NN_acc"])
                for m in metrics]
    ax.bar(x - width / 2, nat_loto, width, color=blue, edgecolor="white", linewidth=0.4,
           label="Native 2bRAD", zorder=2)
    ax.bar(x + width / 2, wms_loto, width, color=orange, edgecolor="white", linewidth=0.4,
           label="Full-depth WMS", zorder=2)
    for xi, v in zip(x - width / 2, nat_loto):
        ax.annotate(f"{v:.2f}", (xi, v), textcoords="offset points", xytext=(0, 2),
                    ha="center", fontsize=6, color=ink)
    for xi, v in zip(x + width / 2, wms_loto):
        ax.annotate(f"{v:.2f}", (xi, v), textcoords="offset points", xytext=(0, 2),
                    ha="center", fontsize=6, color=ink)
    ax.axhline(1 / 8, color=grey, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.text(0.52, 1 / 8 + 0.012, "chance", fontsize=6, color=grey, ha="center",
            va="bottom")
    ax.set_xticks(x)
    ax.set_xticklabels(["Species", "Strain"])
    ax.set_ylabel("LOTO accuracy")
    ax.set_ylim(0, 1.12)
    ax.set_title("Leave-one-timepoint-out", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "D")
    ax.legend(loc="upper left", fontsize=6, handlelength=1.2, labelspacing=0.2)

    # ---- E top WMS species within-species R2 ----
    ax = fig.add_subplot(gs[1, 1:])
    species = sorted(species, key=lambda r: -float(r["strain_R2_subject"]))[:12][::-1]
    y = np.arange(len(species))
    vals = [float(r["strain_R2_subject"]) for r in species]
    ax.barh(y, vals, height=0.66, color=orange, edgecolor="white", linewidth=0.3, zorder=2)
    for yi, v in zip(y, vals):
        ax.annotate(f"{v:.2f}", (v, yi), textcoords="offset points", xytext=(3, 0),
                    va="center", fontsize=6, color=ink)
    ax.set_yticks(y)
    def short_name(species):
        parts = species.split("_")
        if len(parts) >= 2:
            return f"{parts[0][0]}. {parts[1]}"
        return species.replace("_", " ")

    ax.set_yticklabels([short_name(r["species"]) for r in species],
                       fontsize=6, style="italic")
    ax.set_xlim(0, 1.02)
    ax.set_xlabel("Within-species strain-level subject $R^2$")
    ax.set_title("Top full-depth WMS species", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "x")
    fs.panel_label(ax, "E")

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
