#!/usr/bin/env python3
"""Generate vector 183-mm FigS1: containment mechanism plus reference-quality benchmark."""
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as fs

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/figS1_reference_quality_containment"

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
    "axes.titlesize": 7, "axes.labelsize": 7, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 6, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .65, "legend.frameon": False,
})

BLUE, GREEN, ORANGE, RED, GREY = "#0F4D92", "#4C9A4C", "#E69F00", "#B64342", "#555555"

fig = plt.figure(figsize=(7.2, 4.35))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], left=.075, right=.985,
                      top=.935, bottom=.105, wspace=.26, hspace=.38)

# ---------------------------------------------------------------- panel A
schematic = fig.add_subplot(gs[0, :])
schematic.set_xlim(0, 100); schematic.set_ylim(22, 100); schematic.axis("off")

def panel_box(ax, x, y, w, h, fc, ec):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.5,rounding_size=2",
                                fc=fc, ec=ec, lw=.75, zorder=2))

def tag_row(ax, x, y, shared=6, extra=4):
    for i in range(shared):
        ax.scatter(x + i * 2.1, y, s=7, marker="s", color=BLUE,
                   edgecolors="white", linewidths=.2, zorder=3)
    for i in range(extra):
        ax.scatter(x + (shared + i) * 2.1, y, s=7, marker="s", color=GREEN,
                   edgecolors="white", linewidths=.2, zorder=3)

schematic.text(25, 94, "Default Jaccard", ha="center", fontsize=6.5, fontweight="bold")
schematic.text(75, 94, "Max-containment", ha="center", fontsize=6.5,
               fontweight="bold", color=GREEN)
schematic.plot([50, 50], [30, 91], color=".85", lw=.5, ls=":")

for x0 in (0, 50):
    panel_box(schematic, x0 + 5, 80, 40, 12, "#EEF4FB", BLUE)
    schematic.text(x0 + 7, 89, "complete genome", fontsize=6, va="center")
    tag_row(schematic, x0 + 8, 84)
    panel_box(schematic, x0 + 5, 64, 40, 12, "#FDF0DC", "#C8791A")
    schematic.text(x0 + 7, 73, "incomplete genome", fontsize=6, va="center")
    tag_row(schematic, x0 + 8, 68, shared=6, extra=0)

schematic.text(25, 59, "Jaccard 0.60 < 0.95: split", ha="center", fontsize=6,
               color=RED, fontweight="bold")
panel_box(schematic, 6, 40, 38, 12, "#FFFFFF", ".70")
schematic.text(25, 49, "split clusters", ha="center", fontsize=6, va="center")
tag_row(schematic, 9, 44)
schematic.text(25, 34, "shared markers demoted", ha="center", fontsize=6, color=RED)

schematic.text(75, 59, "Containment 1.00: merge", ha="center", fontsize=6,
               color=GREEN, fontweight="bold")
panel_box(schematic, 57, 40, 36, 12, "#F0FAF0", GREEN)
schematic.text(75, 49, "one correct cluster", ha="center", fontsize=6, va="center")
tag_row(schematic, 60, 44)
schematic.text(75, 34, "union preserves specificity", ha="center", fontsize=6, color=GREEN)

schematic.text(41, 26, "\u25a0", fontsize=6, color=BLUE, ha="center", va="center")
schematic.text(43, 26, "shared tag", va="center", fontsize=6)
schematic.text(56, 26, "\u25a0", fontsize=6, color=GREEN, ha="center", va="center")
schematic.text(58, 26, "complete-genome tag", va="center", fontsize=6)

schematic.set_title("A  Containment clustering repairs incomplete references",
                    loc="left", fontweight="bold", pad=9)

# ---------------------------------------------------------------- data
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

for column, (data_j, data_c, label, colour) in enumerate([
    (jaccard_precision, containment_precision, "precision", BLUE),
    (jaccard_recall, containment_recall, "recall", GREEN),
]):
    ax = fig.add_subplot(gs[1, column])
    for name in species:
        ax.plot(x, [data_c[name][value] for value in completeness], color=colour,
                lw=.35, alpha=.20, zorder=1,
                label="individual species" if name == species[0] else None)
    med_j = [median([data_j[name][value] for name in species]) for value in completeness]
    med_c = [median([data_c[name][value] for name in species]) for value in completeness]
    ax.fill_between(x, med_j, med_c, color=colour, alpha=.12, lw=0, zorder=2)
    ax.plot(x, med_j, "--o", color=GREY, lw=.9, ms=2.0, label="Jaccard", zorder=4)
    ax.plot(x, med_c, "-o", color=colour, lw=1.25, ms=2.2, label="Containment", zorder=5)
    ax.plot(x, [data_c[excluded][value] for value in completeness], "-", color=RED,
            lw=.9, alpha=.80, label="M. tuberculosis (excluded)", zorder=3)
    ax.set_xlabel("Reference completeness (%)")
    ax.set_ylabel(f"Median {label} (14 species)")
    ax.set_ylim(0, 1.06)
    ax.set_xlim(48, 102)
    ax.set_xticks(x)
    ax.grid(color=".92", lw=.45, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(f"{'B' if column == 0 else 'C'}  {label.capitalize()}",
                 loc="left", fontweight="bold", pad=4)
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index("individual species"), labels.index("Jaccard"),
             labels.index("Containment"), labels.index("M. tuberculosis (excluded)")]
    ax.legend([handles[i] for i in order], [labels[i] for i in order],
              loc="lower right", handlelength=1.4, borderaxespad=.2,
              labelspacing=.2, fontsize=6, frameon=True, facecolor="white",
              edgecolor="none", framealpha=0.92)

OUT.parent.mkdir(parents=True, exist_ok=True)
fs.fit_width(fig, 176)
fig.savefig(OUT.with_suffix(".png"), dpi=600)
fig.savefig(OUT.with_suffix(".pdf"))
fig.savefig(OUT.with_suffix(".svg"))
print("wrote vector 183-mm FigS1")
