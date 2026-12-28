#!/usr/bin/env python3
"""Rebuild Figure 9: shotgun DNA mocks under host contamination.

A  MSA-1002 host ladder, F1
B  MSA-1002 host ladder, Bray-Curtis similarity
C  clean mocks MSA-1003/1005/1007, F1 by tool
D  true versus false-positive abundance at 99% host (truth, Strain2bScan, StrainScan)

inStrain uses the 98%-ANI dereplicated reference generated for each mock:
MSA-1002/1003 use `derep98`; MSA-1005/1007 use `derep164` (164 inputs dereplicated
to 47 references).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedFormatter, FixedLocator, NullFormatter

import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
METRICS = ROOT / "results/mock_benchmark_f26f234/fig6_fig12_metrics.tsv"
PROFILES = ROOT / "data/fig6_fig12_profiles.json"
OUT = ROOT / "figures/source_panels/fig11_wms_toolcompare"


def load():
    rows = [r for r in csv.DictReader(open(METRICS), delimiter="\t") if r["kind"] == "WMS"]
    out = {}
    for r in rows:
        out[(r["sample"], r["tool"], r["variant"])] = r
    return out


def score(r):
    return float(r["f1_at_1e_4"]), 1 - float(r["bray_curtis"])


def instrain_variant(mock):
    return "derep164" if mock in ("MSA1005", "MSA1007") else "derep98"


def main():
    fs.setup(7.0)
    d = load()
    blue, grey, purple = fs.PALETTE["blue_main"], fs.PALETTE["neutral"], fs.PALETTE["purple"]
    ink = fs.PALETTE["ink"]

    fig = plt.figure(figsize=(fs.mm(176), fs.mm(128)))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.94, bottom=0.11,
                          wspace=0.32, hspace=0.42)

    host_levels = [("0", "0"), ("90", "90"), ("95", "95"), ("99", "99")]
    tools = [("Strain2bScan", "164", blue, "o", "-"),
             ("StrainScan", "-", grey, "s", "--"),
             ("inStrain", "derep98", purple, "v", ":")]

    # ---- A F1 host ladder ----
    ax = fig.add_subplot(gs[0, 0])
    for name, variant, color, marker, ls in tools:
        xs, ys = [], []
        for i, (code, label) in enumerate(host_levels):
            key = (f"WMS_MSA1002_{code}_100ng_1", name, variant)
            if key in d:
                xs.append(i)
                ys.append(score(d[key])[0])
        ax.plot(xs, ys, marker=marker, color=color, ls=ls, ms=3.2, lw=1.1,
                label=name, zorder=3)
    ax.set_xticks(range(len(host_levels)))
    ax.set_xticklabels([h[1] for h in host_levels])
    ax.set_xlabel("Human DNA (%)")
    ax.set_ylabel("F1")
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title("MSA-1002 host ladder: F1", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "A")
    ax.legend(loc="lower left", fontsize=6, handlelength=1.5, labelspacing=0.2)

    # ---- B BC similarity host ladder ----
    ax = fig.add_subplot(gs[0, 1])
    for name, variant, color, marker, ls in tools:
        xs, ys = [], []
        for i, (code, label) in enumerate(host_levels):
            key = (f"WMS_MSA1002_{code}_100ng_1", name, variant)
            if key in d:
                xs.append(i)
                ys.append(score(d[key])[1])
        ax.plot(xs, ys, marker=marker, color=color, ls=ls, ms=3.2, lw=1.1,
                label=name, zorder=3)
    ax.set_xticks(range(len(host_levels)))
    ax.set_xticklabels([h[1] for h in host_levels])
    ax.set_xlabel("Human DNA (%)")
    ax.set_ylabel("Bray-Curtis similarity")
    ax.set_ylim(0, 1.02)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title("MSA-1002 host ladder: composition", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "B")

    # ---- C clean mocks ----
    ax = fig.add_subplot(gs[1, 0])
    mocks = ["MSA1003", "MSA1005", "MSA1007"]
    width = 0.24
    x = np.arange(len(mocks))
    for k, (name, variant, color, marker, ls) in enumerate(tools):
        vals = []
        for mock in mocks:
            lookup_variant = instrain_variant(mock) if name == "inStrain" else variant
            rows = [d[(s, name, lookup_variant)] for s in
                    [f"WMS_{mock}_0_100ng_{r}" for r in (1, 2, 3)]
                    if (s, name, lookup_variant) in d]
            vals.append(np.mean([score(r)[0] for r in rows]) if rows else np.nan)
        ax.bar(x + (k - 1) * width, vals, width, color=color, edgecolor="white",
               linewidth=0.4, label=name, zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace("MSA", "MSA-") for m in mocks])
    ax.set_ylabel("F1")
    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_title("Clean mocks, mean of three replicates", loc="left", fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "y")
    fs.panel_label(ax, "C")

    # ---- D species abundance recovery at 99% host ----
    ax = fig.add_subplot(gs[1, 1])
    profiles = json.load(open(PROFILES))

    def species_of(genome):
        return " ".join(genome.split("__")[0].split("_")[:2])

    def species_profile(key):
        agg = {}
        for genome, value in profiles.get(key, {}).items():
            if value > 0:
                agg[species_of(genome)] = agg.get(species_of(genome), 0.0) + value
        total = sum(agg.values()) or 1.0
        return {k: v / total for k, v in agg.items()}

    key0 = "WMS_MSA1002_99_100ng_1"
    truth = species_profile(f"{key0}|truth|-")
    s2b = species_profile(f"{key0}|Strain2bScan|164")
    ss = species_profile(f"{key0}|StrainScan|-")
    ins = species_profile(f"{key0}|inStrain|derep98")
    species = sorted(set(truth) | set(s2b) | set(ss) | set(ins))
    for prof, color, marker, label in ((s2b, blue, "o", "Strain2bScan"),
                                        (ss, grey, "s", "StrainScan"),
                                        (ins, purple, "v", "inStrain")):
        xs = [truth.get(sp, 1e-6) for sp in species]
        ys = [prof.get(sp, 1e-6) for sp in species]
        ax.scatter(xs, ys, s=13, marker=marker, facecolor=color, edgecolor="white",
                    linewidth=0.3, alpha=0.9, label=label, zorder=3)
    lim = (3e-5, 0.4)
    ax.plot(lim, lim, color=fs.PALETTE["muted"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel("Truth species relative abundance")
    ax.set_ylabel("Observed relative abundance")
    ticks = [1e-4, 1e-3, 1e-2, 1e-1]
    labels = ["0.0001", "0.001", "0.01", "0.1"]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FixedFormatter(labels))
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_major_formatter(FixedFormatter(labels))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_title("MSA-1002, 99% host: abundance recovery", loc="left",
                 fontsize=7, color=ink, pad=3)
    fs.light_grid(ax, "both")
    fs.panel_label(ax, "D")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=3,
              fontsize=6, handletextpad=0.5, columnspacing=0.9,
              labelspacing=0.2, borderaxespad=0, frameon=False)

    paths = fs.save(fig, OUT, width_mm=176)
    print("wrote", *[p.name for p in paths])


if __name__ == "__main__":
    main()
