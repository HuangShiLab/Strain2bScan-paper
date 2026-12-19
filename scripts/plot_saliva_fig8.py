#!/usr/bin/env python3
"""Nature-style Fig 10: paired full-depth saliva WMS/2bRAD comparison at 183 mm."""
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures/source_panels/saliva_fig08"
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
    "legend.fontsize": 6.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.65,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "legend.frameon": False,
})


def read_tsv(path):
    with (ROOT / path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


pairs = read_tsv("results/wms32_rebuild/per_sample_summary.tsv")
if len(pairs) != 32:
    raise SystemExit("expected the complete 32-pair full-depth rebuild")

def sort_key(row):
    prefix, subject = row["sample"].split("-", 1)
    return int(subject), int(prefix.removeprefix("S"))

pairs = sorted(pairs, key=sort_key)
labels = [row["sample"].replace("S", "S ").replace("-", "–") for row in pairs]
shared = np.array([int(row["shared_calls"]) for row in pairs])
wms_only = np.array([int(row["wms_only_calls"]) for row in pairs])
native_only = np.array([int(row["native_only_calls"]) for row in pairs])

class_rows = read_tsv("results/wms32_rebuild/call_class_abundance_summary.tsv")
lookup = {(row["modality"], row["group"]): row for row in class_rows}
bars = []
for modality, label in [
    ("WMS", "WMS"),
    ("native_2bRAD", "Native 2bRAD"),
]:
    shared_pct = float(lookup[(modality, "shared")]["fraction_of_modality_detected_abundance"]) * 100
    unique_pct = float(lookup[(modality, "WMS_only" if modality == "WMS" else "native_only")]["fraction_of_modality_detected_abundance"]) * 100
    shared_calls = int(lookup[(modality, "shared")]["n_calls"])
    unique_calls = int(lookup[(modality, "WMS_only" if modality == "WMS" else "native_only")]["n_calls"])
    bars.append((label, shared_pct, unique_pct, shared_calls, unique_calls))

native_perm = read_tsv("results/saliva_permanova.tsv")
native_map = {(row["factor"], row["level"]): row for row in native_perm if row["factor"] == "subject"}
wms_perm = read_tsv("results/wms32_rebuild/wms32_temporal_ml.tsv")
wms_map = {(row["factor"], row["level"]): row for row in wms_perm if row["factor"] == "subject"}
categories = ["Species R²", "Strain R²", "Species LOTO", "Strain LOTO"]
native_values = [
    float(native_map[("subject", "species")]["R2"]),
    float(native_map[("subject", "strain")]["R2"]),
    float(native_map[("subject", "species")]["LOO_1NN_acc"]),
    float(native_map[("subject", "strain")]["LOO_1NN_acc"]),
]
wms_values = [
    float(wms_map[("subject", "species")]["R2"]),
    float(wms_map[("subject", "strain")]["R2"]),
    float(wms_map[("subject", "species")]["LOO_1NN_acc"]),
    float(wms_map[("subject", "strain")]["LOO_1NN_acc"]),
]

perspecies = read_tsv("results/wms32_rebuild/wms32_perspecies_subject.tsv")
perspecies = sorted(perspecies, key=lambda row: float(row["strain_R2_subject"]), reverse=True)[:10][::-1]

fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.8), layout="constrained",
                         gridspec_kw={"width_ratios": [1.85, 1.0], "height_ratios": [1.45, 1.0]})
colors = {"Shared": "#4C78A8", "WMS only": "#A0CBE8", "Native 2bRAD only": "#F28E2B"}

# A: gate-matched per-pair calls.
ax = axes[0, 0]
x = np.arange(len(pairs))
ax.bar(x, shared, width=0.78, color=colors["Shared"], label="Shared")
ax.bar(x, wms_only, bottom=shared, width=0.78, color=colors["WMS only"], label="WMS only")
ax.bar(x, native_only, bottom=shared + wms_only, width=0.78,
       color=colors["Native 2bRAD only"], label="Native 2bRAD only")
ax.set_title("A Gate-matched paired calls", loc="left", fontweight="bold")
ax.set_ylabel("Strain-cluster calls")
ax.set_xticks(x)
ax.set_xticklabels(labels, rotation=90, fontsize=6.0)
ax.set_ylim(0, np.max(shared + wms_only + native_only) * 1.24)
ax.grid(axis="y", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)
ax.legend(loc="upper center", ncols=3, columnspacing=0.8, handlelength=1.0,
          handletextpad=0.35, fontsize=6.0)

# B: abundance partition; labels are outside the filled bars.
ax = axes[0, 1]
y = np.arange(len(bars))
shared_pct = np.array([row[1] for row in bars])
unique_pct = np.array([row[2] for row in bars])
ax.barh(y, shared_pct, height=0.50, color="#4C78A8")
ax.barh(y, unique_pct, left=shared_pct, height=0.50, color="#F28E2B")
for row, yi in zip(bars, y):
    ax.text(1.0, yi - 0.38, f"shared {row[1]:.1f}% ({row[3]:,} calls)", fontsize=6.0)
    ax.text(1.0, yi + 0.20, f"unique {row[2]:.1f}% ({row[4]:,} calls)", fontsize=6.0)
ax.set_yticks(y)
ax.set_yticklabels([row[0] for row in bars])
ax.set_ylim(-1.25, 1.55)
ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xticklabels(["0", "25", "50", "75", "100%"])
ax.set_title("B Unique calls are abundance-poor", loc="left", fontweight="bold")
ax.set_xlabel("Modality-detected abundance")

# C: subject structure, separate R^2 and accuracy groups.
ax = axes[1, 0]
x = np.arange(len(categories))
width = 0.34
ax.bar(x - width / 2, native_values, width, color="#4C78A8", label="Native 2bRAD")
ax.bar(x + width / 2, wms_values, width, color="#F28E2B", label="Full-depth WMS")
for xi, value in zip(x - width / 2, native_values):
    ax.text(xi, value + 0.045, f"{value:.2f}", ha="center", va="bottom", fontsize=6.0)
for xi, value in zip(x + width / 2, wms_values):
    ax.text(xi, value + 0.045, f"{value:.2f}", ha="center", va="bottom", fontsize=6.0)
ax.set_title("C Subject structure", loc="left", fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(categories)
ax.set_ylabel("PERMANOVA R² / LOTO accuracy")
ax.set_ylim(0, 1.14)
ax.grid(axis="y", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)
ax.legend(loc="upper left", ncols=2, columnspacing=0.8, handlelength=1.0,
          handletextpad=0.35, fontsize=6.0)

# D: top WMS species.
ax = axes[1, 1]
y = np.arange(len(perspecies))
values = [float(row["strain_R2_subject"]) for row in perspecies]
ax.barh(y, values, color="#4C78A8")
ax.set_yticks(y)
ax.set_yticklabels([row["species"].replace("_", " ") for row in perspecies], fontsize=6.0,
                   style="italic")
ax.set_xlim(0, 1.02)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_title("D Top full-depth WMS species", loc="left", fontweight="bold")
ax.set_xlabel("Within-species strain R²")
ax.grid(axis="x", color="0.90", linewidth=0.45)
ax.set_axisbelow(True)

OUT.parent.mkdir(parents=True, exist_ok=True)
NUMBERED.mkdir(parents=True, exist_ok=True)
for path in (OUT.with_suffix(".png"), NUMBERED / "Fig10_paired_saliva_wms_reanalysis.png"):
    fig.savefig(path, dpi=600)
for path in (OUT.with_suffix(".pdf"), NUMBERED / "Fig10_paired_saliva_wms_reanalysis.pdf"):
    fig.savefig(path)
for path in (OUT.with_suffix(".svg"), NUMBERED / "Fig10_paired_saliva_wms_reanalysis.svg"):
    fig.savefig(path)
print(f"wrote 183-mm Fig 10 ({len(pairs)} pairs)")
