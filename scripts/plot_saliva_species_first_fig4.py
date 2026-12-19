#!/usr/bin/env python3
"""Render Figure 4 from the species-first GTDB Method1 saliva profile."""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


INPUT = Path("results/species_first_gtdb_20261130/results/saliva32_method1_cap20_corrected_bcgI.tsv")
OUTDIR = Path("figures/source_panels")
NUMBERED = Path("figures/numbered")


def read_profile(path: Path):
    with path.open() as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle if line]


def matrix(rows, level="strain"):
    samples = sorted({row["sample"] for row in rows})
    features = sorted({row["species"] if level == "species" else
                       f'{row["species"]}|{row["cluster"]}' for row in rows})
    si = {s: i for i, s in enumerate(samples)}
    fi = {f: i for i, f in enumerate(features)}
    mat = np.zeros((len(samples), len(features)), dtype=float)
    for row in rows:
        feature = row["species"] if level == "species" else f'{row["species"]}|{row["cluster"]}'
        mat[si[row["sample"]], fi[feature]] += float(row["sample_fraction"])
    totals = mat.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1
    return samples, mat / totals


def bray_curtis(mat):
    n = len(mat)
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            den = (mat[i] + mat[j]).sum()
            d[i, j] = d[j, i] = np.abs(mat[i] - mat[j]).sum() / den if den else 0
    return d


def pcoa(distance):
    n = len(distance)
    h = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * h @ (distance ** 2) @ h
    values, vectors = np.linalg.eigh(b)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    positive = values > 0
    coords = vectors[:, positive] * np.sqrt(values[positive])
    explained = values[positive] / max(values[positive].sum(), 1)
    return coords, explained


def permanova(distance, labels, seed=42, permutations=4999):
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    n = len(labels)
    groups = np.unique(labels)
    squared = distance ** 2

    def sums(test):
        total = squared[np.triu_indices(n, 1)].sum() / n
        within = 0.0
        for group in np.unique(test):
            ix = np.where(test == group)[0]
            if len(ix) > 1:
                within += squared[np.ix_(ix, ix)][np.triu_indices(len(ix), 1)].sum() / len(ix)
        return total, within

    total, within = sums(labels)
    between = total - within
    between_df = len(groups) - 1
    within_df = n - len(groups)
    f = ((between / between_df) / (within / within_df)
         if within_df and within else np.inf)
    r2 = between / total
    greater = 1
    for _ in range(permutations):
        trial = rng.permutation(labels)
        trial_total, trial_within = sums(trial)
        trial_between = trial_total - trial_within
        trial_f = ((trial_between / between_df) / (trial_within / within_df)
                   if within_df and trial_within else np.inf)
        greater += trial_f >= f
    return r2, f, greater / (permutations + 1)


def loo(distance, labels):
    labels = np.asarray(labels)
    correct = 0
    for i in range(len(labels)):
        d = distance[i].copy(); d[i] = np.inf
        correct += labels[int(np.argmin(d))] == labels[i]
    return correct / len(labels)


def subject(sample): return sample.split("-")[1]
def timepoint(sample): return sample.split("-")[0]


def main():
    rows = read_profile(INPUT)
    samples, species_mat = matrix(rows, "species")
    _, strain_mat = matrix(rows, "strain")
    labels = np.array([subject(s) for s in samples])
    timepoints = np.array([timepoint(s) for s in samples])
    species_d = bray_curtis(species_mat)
    strain_d = bray_curtis(strain_mat)
    species_stats = permanova(species_d, labels)
    strain_stats = permanova(strain_d, labels)
    strain_coords, strain_exp = pcoa(strain_d)
    species_coords, species_exp = pcoa(species_d)

    # Per-species R2 from within-species abundance, using the manuscript gate.
    per_species = []
    for species in sorted({row["species"] for row in rows}):
        selected = [row for row in rows if row["species"] == species]
        present = sorted({row["sample"] for row in selected})
        clusters = sorted({row["cluster"] for row in selected})
        if len(present) < 10 or len(clusters) < 2:
            continue
        fi = {c: i for i, c in enumerate(clusters)}
        si = {s: i for i, s in enumerate(present)}
        mat = np.zeros((len(present), len(clusters)))
        for row in selected:
            mat[si[row["sample"]], fi[row["cluster"]]] += float(row["abundance"])
        totals = mat.sum(axis=1, keepdims=True); totals[totals == 0] = 1
        label = labels[[samples.index(s) for s in present]]
        r2, _, p = permanova(bray_curtis(mat / totals), label, permutations=1999)
        per_species.append((species, r2))
    per_species.sort(key=lambda x: x[1], reverse=True)
    per_species = per_species[:15]

    # Dominant-cluster and any-shared-cluster rates over common species.
    calls = defaultdict(lambda: defaultdict(dict))
    cluster_sets = defaultdict(lambda: defaultdict(set))
    for row in rows:
        calls[row["sample"]][row["species"]][row["cluster"]] = float(row["abundance"])
        cluster_sets[row["sample"]][row["species"]].add(row["cluster"])
    groups = {"Same subj": [], "Diff subj same TP": [], "Diff subj diff TPs": []}
    any_groups = {"Same subj": [], "Diff subj same TP": [], "Diff subj diff TPs": []}
    for i, a in enumerate(samples):
        for b in samples[i + 1:]:
            common = set(calls[a]) & set(calls[b])
            dominant = [
                max(calls[a][sp], key=calls[a][sp].get) ==
                max(calls[b][sp], key=calls[b][sp].get)
                for sp in common
            ]
            union_inter = []
            for sp in common:
                union = cluster_sets[a][sp] | cluster_sets[b][sp]
                union_inter.append(len(cluster_sets[a][sp] & cluster_sets[b][sp]) / len(union) if union else 0)
            if subject(a) == subject(b): key = "Same subj"
            elif timepoint(a) == timepoint(b): key = "Diff subj same TP"
            else: key = "Diff subj diff TPs"
            groups[key].append(float(np.mean(dominant)) if dominant else 0)
            any_groups[key].append(float(np.mean(union_inter)) if union_inter else 0)

    subject_colors = {s: color for s, color in zip(
        sorted(set(labels), key=lambda x: int(x)),
        ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#e377c2", "#17becf"])}

    plt.rcParams.update({"font.size": 15, "axes.titlesize": 15,
                         "axes.labelsize": 14.5, "legend.fontsize": 11})
    fig, axes = plt.subplots(2, 4, figsize=(18, 10), layout="constrained")
    ax = axes[0, 0]
    for label in np.unique(labels):
        ix = labels == label
        ax.scatter(species_coords[ix, 0], species_coords[ix, 1], s=95,
                   color=subject_colors[label], label=f"Subject {label}")
    ax.set_title(f"A Species PCoA (R²={species_stats[0]:.3f})")
    ax.set_xlabel(f"PCo1 ({species_exp[0]*100:.0f}%)"); ax.set_ylabel(f"PCo2 ({species_exp[1]*100:.0f}%)")
    ax.legend(ncol=4, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.20), fontsize=10)

    ax = axes[0, 1]
    for label in np.unique(labels):
        ix = labels == label
        ax.scatter(strain_coords[ix, 0], strain_coords[ix, 1], s=95,
                   color=subject_colors[label], label=f"Subject {label}")
    ax.set_title(f"B Strain PCoA (R²={strain_stats[0]:.3f})")
    ax.set_xlabel(f"PCo1 ({strain_exp[0]*100:.0f}%)"); ax.set_ylabel(f"PCo2 ({strain_exp[1]*100:.0f}%)")

    ax = axes[0, 2]
    names = [x[0].replace("_", " ") for x in per_species][::-1]
    vals = [x[1] for x in per_species][::-1]
    ax.barh(names, vals, color="#2878b5")
    ax.tick_params(axis="y", labelsize=11.5)
    ax.axvline(strain_stats[0], linestyle="--", color="black")
    ax.set_title("C Per-species strain signal\n(dashed: whole-community R²)")
    ax.set_xlabel("strain-level subject PERMANOVA R²")

    ax = axes[0, 3]
    ax.boxplot([species_d[np.triu_indices(len(samples), 1)], strain_d[np.triu_indices(len(samples), 1)]],
               tick_labels=["Species", "Strain"], patch_artist=True)
    ax.tick_params(axis="x", labelsize=13)
    ax.set_title("D Bray–Curtis distances")
    ax.set_ylabel("Bray–Curtis distance")

    ax = axes[1, 0]
    within = strain_d[np.triu_indices(len(samples), 1)]
    vals_within, vals_between = [], []
    for i, a in enumerate(samples):
        ia = samples.index(a)
        for b in samples[i + 1:]:
            ib = samples.index(b)
            (vals_within if subject(a) == subject(b) else vals_between).append(strain_d[ia, ib])
    ax.boxplot([vals_within, vals_between], tick_labels=["Within subject", "Between subjects"],
               patch_artist=True)
    ax.tick_params(axis="x", labelsize=9.5)
    ax.set_title("E Within vs between subject")
    ax.set_ylabel("Strain-profile Bray–Curtis distance")

    ax = axes[1, 1]
    accuracies = [loo(species_d, labels), loo(strain_d, labels)]
    bars = ax.bar(["Species", "Strain"], accuracies, color=["#9467bd", "#2878b5"])
    ax.axhline(.125, linestyle=":", color="black")
    ax.text(0.5, 1.035, "dotted line: chance = 1/8", fontsize=10, va="bottom", ha="center", color="black")
    for bar, acc in zip(bars, accuracies):
        ax.text(bar.get_x() + bar.get_width()/2, acc + .02, f"{acc*100:.1f}%", ha="center", fontweight="bold", fontsize=13)
    ax.set_ylim(0, 1.08); ax.set_title("F Leave-one-timepoint-out")
    ax.set_ylabel("Accuracy")

    ax = axes[1, 2]
    ax.boxplot(groups.values(), tick_labels=["Same", "Diff.\nsame TP", "Diff.\ndiff TP"], patch_artist=True,
               boxprops=dict(facecolor="#c6dbef"))
    ax.set_title("G Dominant-cluster sharing")
    ax.set_ylabel("Sharing rate")

    ax = axes[1, 3]
    ax.boxplot(any_groups.values(), tick_labels=["Same", "Diff.\nsame TP", "Diff.\ndiff TP"], patch_artist=True,
               boxprops=dict(facecolor="#fdd0a2"))
    ax.set_title("H Any-shared sharing")
    ax.set_ylabel("Sharing rate")

    fig.suptitle("Species-first GTDB r226 saliva strain profiles (8 subjects × 4 within-day timepoints)",
                 fontsize=17, fontweight="bold")
    OUTDIR.mkdir(parents=True, exist_ok=True); NUMBERED.mkdir(parents=True, exist_ok=True)
    for out in (OUTDIR / "saliva_fig07_species_first.png", NUMBERED / "Fig04_real_saliva_timecourse.png"):
        fig.savefig(out, dpi=300)
    for out in (OUTDIR / "saliva_fig07_species_first.pdf", NUMBERED / "Fig04_real_saliva_timecourse.pdf"):
        fig.savefig(out)
    summary = {"species_R2": species_stats[0], "species_p": species_stats[2],
               "strain_R2": strain_stats[0], "strain_p": strain_stats[2],
               "species_LOO": accuracies[0], "strain_LOO": accuracies[1],
               "features_species": species_mat.shape[1], "features_strain": strain_mat.shape[1]}
    with open("results/species_first_gtdb_20261130/results/saliva32_method1_fig4_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    print(summary)


if __name__ == "__main__":
    main()
