#!/usr/bin/env python3
"""Nature-style Fig 5: all 2,025 single-species simulations at 183 mm."""
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "figures/source_panels"
NUMBERED = ROOT / "figures/numbered"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "font.size": 7,
    "axes.titlesize": 7,
    "axes.labelsize": 7,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "legend.frameon": False,
})

rows = list(csv.DictReader(open(ROOT / "results/sim2025_current/current_single_persample.tsv"), delimiter="\t"))

def aggregate(key, order=None):
    groups = defaultdict(list)
    for row in rows:
        groups[row[key]].append(row)
    keys = order or sorted(groups)
    out = []
    for key in keys:
        selected = groups[key]
        values = [np.array([float(row[m]) for m in ("precision", "recall", "f1")]) for row in selected]
        values = np.vstack(values)
        out.append({
            "group": key,
            "n": len(selected),
            "mean": values.mean(axis=0),
            "median": np.median(values, axis=0),
        })
    return out

by_species = aggregate("species")
by_depth = aggregate("depth", ["0.5", "1", "3", "5", "10"])
by_strategy = aggregate("strategy", ["diff", "same"])
metrics = [("precision", "Precision"), ("recall", "Recall"), ("f1", "F1")]
colors = {"precision": "#4C78A8", "recall": "#59A14F", "f1": "#F28E2B"}
short_species = {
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

fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.35), layout="constrained",
                         gridspec_kw={"width_ratios": [1.55, 1.05, 1.05]})

# A: horizontal bars keep 15 taxonomic labels horizontal and collision-free.
ax = axes[0]
y = np.arange(len(by_species))[::-1]
height = 0.24
for j, (metric, label) in enumerate(metrics):
    ax.barh(y + (j - 1) * height, [item["mean"][j] for item in by_species], height,
            color=colors[metric], label=label)
ax.set_yticks(y)
ax.set_yticklabels([short_species.get(item["group"], item["group"].replace("_", " ")) for item in by_species],
                   fontsize=6.5)
ax.set_ylim(-0.65, len(by_species) - 0.15)
ax.set_title("A Per-species accuracy", loc="left", fontweight="bold")
ax.set_xlabel("Mean score")
ax.set_xlim(0, 1.06)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
ax.grid(axis="x", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)

# B: depth trends; keep only the three mean curves and direct labels.
ax = axes[1]
x = np.arange(len(by_depth))
offsets = {"precision": -0.055, "recall": 0.0, "f1": 0.055}
for metric, label in metrics:
    ax.plot(x + offsets[metric], [item["mean"][j] for item in by_depth], "o-", ms=2.8,
            lw=0.9, color=colors[metric], label=f"Mean {label.lower()}")
ax.set_title("B Depth trend", loc="left", fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels([item["group"] + "×" for item in by_depth])
ax.set_xlabel("Per-strain depth")
ax.set_ylabel("Mean score")
ax.set_ylim(0.70, 1.01)
ax.set_yticks([0.7, 0.8, 0.9, 1.0])
ax.grid(axis="y", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)
ax.legend(loc="lower right", fontsize=6.5, handlelength=1.1, labelspacing=0.25)

# C: design contrast, retaining one compact shared legend.
ax = axes[2]
strategy_labels = {"diff": "Different\n0.95 clusters", "same": "Same\n0.95 cluster"}
x = np.arange(len(by_strategy))
width = 0.24
for j, (metric, label) in enumerate(metrics):
    ax.bar(x + (j - 1) * width, [item["mean"][j] for item in by_strategy], width,
           color=colors[metric], label=label)
for item, xi in zip(by_strategy, x):
    ax.text(xi, 1.02, f"n = {item['n']}", ha="center", va="bottom", fontsize=6.5)
ax.set_title("C Design contrast", loc="left", fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels([strategy_labels[item["group"]] for item in by_strategy])
ax.set_ylabel("Mean score")
ax.set_ylim(0, 1.09)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.grid(axis="y", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)

fig.legend(handles=axes[0].get_legend_handles_labels()[0], loc="outside lower center", ncols=3,
           columnspacing=1.0, handlelength=1.0, handletextpad=0.35, fontsize=6.5)

SOURCE.mkdir(parents=True, exist_ok=True)
NUMBERED.mkdir(parents=True, exist_ok=True)
for path in (SOURCE / "sim2025_summary.png", NUMBERED / "Fig05_sim2025_summary.png"):
    fig.savefig(path, dpi=600)
for path in (SOURCE / "sim2025_summary.pdf", NUMBERED / "Fig05_sim2025_summary.pdf"):
    fig.savefig(path)
for path in (SOURCE / "sim2025_summary.svg", NUMBERED / "Fig05_sim2025_summary.svg"):
    fig.savefig(path)
print(f"wrote 183-mm Fig 5 ({len(rows)} simulations)")
