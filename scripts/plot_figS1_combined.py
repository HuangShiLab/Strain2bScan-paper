#!/usr/bin/env python3
"""Generate vector 183-mm FigS1: containment mechanism plus reference-quality benchmark."""
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/figS1_reference_quality_containment"

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
    "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 5.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .65, "legend.frameon": False,
})

fig = plt.figure(figsize=(7.2, 6.7))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1.0], left=.075, right=.985,
                      top=.90, bottom=.08, wspace=.24, hspace=.55)
schematic = fig.add_subplot(gs[0, :])
schematic.set_xlim(0, 100); schematic.set_ylim(0, 100); schematic.axis("off")

def panel_box(x, y, w, h, fc, ec):
    schematic.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.5,rounding_size=2",
                                       fc=fc, ec=ec, lw=.75))

def tag_row(x, y, shared=6, extra=4):
    for i in range(shared):
        schematic.scatter(x + i*2.1, y, s=7, marker="s", color="#4C78A8",
                          edgecolors="white", linewidths=.2, zorder=3)
    for i in range(extra):
        schematic.scatter(x + (shared+i)*2.1, y, s=7, marker="s", color="#59A14F",
                          edgecolors="white", linewidths=.2, zorder=3)

schematic.text(24, 95, "Default Jaccard", ha="center", fontsize=6.5, fontweight="bold")
schematic.text(76, 95, "Max-containment", ha="center", fontsize=6.5, fontweight="bold", color="#2E8B57")
schematic.plot([50, 50], [4, 90], color=".85", lw=.5, ls=":")
for x0 in (0, 50):
    panel_box(x0+4, 78, 40, 12, "#EEF4FB", "#4C78A8")
    schematic.text(x0+6, 87, "complete genome", fontsize=6)
    tag_row(x0+7, 82)
    panel_box(x0+4, 62, 40, 12, "#FDF0DC", "#C8791A")
    schematic.text(x0+6, 71, "incomplete genome", fontsize=6)
    tag_row(x0+7, 66, shared=6, extra=0)
schematic.text(24, 56, "Jaccard 0.60 < 0.95: split", ha="center", fontsize=6, color="#D62728", fontweight="bold")
panel_box(5, 38, 33, 12, "#FFFFFF", ".70")
schematic.text(21.5, 47, "split clusters", ha="center", fontsize=6)
tag_row(8, 42, shared=6, extra=4)
schematic.text(24, 31, "shared markers demoted", ha="center", fontsize=6, color="#D62728")
schematic.text(76, 56, "Containment 1.00: merge", ha="center", fontsize=6, color="#2E8B57", fontweight="bold")
panel_box(58, 38, 34, 12, "#F0FAF0", "#2E8B57")
schematic.text(75, 47, "one correct cluster", ha="center", fontsize=6)
tag_row(62, 42)
schematic.text(76, 31, "union preserves specificity", ha="center", fontsize=6, color="#2E8B57")
schematic.scatter(42, 11, s=7, marker="s", color="#4C78A8", edgecolors="white", linewidths=.2)
schematic.text(43.2, 11, "shared tag", va="center", fontsize=6)
schematic.scatter(55, 11, s=7, marker="s", color="#59A14F", edgecolors="white", linewidths=.2)
schematic.text(56.2, 11, "complete-genome tag", va="center", fontsize=6)
schematic.set_title("A Containment clustering repairs incomplete references", loc="left", fontweight="bold")

def load(path):
    precision, recall = defaultdict(dict), defaultdict(dict)
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if not fields[0] or fields[0] in {"#", "species"}:
                continue
            species = fields[0]
            completeness = float(fields[3])
            precision[species][completeness] = float(fields[7])
            recall[species][completeness] = float(fields[8])
    return precision, recall

jaccard_precision, jaccard_recall = load(ROOT / "results/refqual_15species.tsv")
containment_precision, containment_recall = load(ROOT / "results/refqual_15species_containment.tsv")
completeness = sorted(set(next(iter(jaccard_precision.values()))), reverse=True)
x = [value * 100 for value in completeness]
excluded = "Mycobacterium_tuberculosis"
species = [name for name in jaccard_precision if name != excluded]

def median(values):
    return float(np.median(values))

for column, (data_j, data_c, label, color) in enumerate([
    (jaccard_precision, containment_precision, "precision", "#4C78A8"),
    (jaccard_recall, containment_recall, "recall", "#59A14F"),
]):
    ax = fig.add_subplot(gs[1, column])
    for name in species:
        ax.plot(x, [data_c[name][value] for value in completeness], color=color,
                lw=.35, alpha=.18)
    med_j = [median([data_j[name][value] for name in species]) for value in completeness]
    med_c = [median([data_c[name][value] for name in species]) for value in completeness]
    ax.plot(x, med_j, "--o", color=".55", lw=.9, ms=2.0, label="Jaccard")
    ax.plot(x, med_c, "-o", color=color, lw=1.2, ms=2.2, label="Containment")
    ax.fill_between(x, med_j, med_c, color=color, alpha=.12)
    ax.plot(x, [data_c[excluded][value] for value in completeness], "-", color="#D62728",
            lw=.8, alpha=.65, label="M. tuberculosis")
    ax.set_xlabel("Reference completeness (%)")
    ax.set_ylabel(f"Median {label} (14 species)")
    ax.set_ylim(0, 1.05)
    ax.set_xticks(x)
    ax.grid(color=".92", lw=.45)
    ax.set_title(f"{'B' if column == 0 else 'C'} {label.capitalize()}", loc="left", fontweight="bold")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 1.22), ncols=2,
              columnspacing=.6, handlelength=.9)

OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT.with_suffix(".png"), dpi=600)
fig.savefig(OUT.with_suffix(".pdf"))
fig.savefig(OUT.with_suffix(".svg"))
print("wrote vector 183-mm FigS1")
