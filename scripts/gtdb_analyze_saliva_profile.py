#!/usr/bin/env python3
"""Analyze host discrimination from Strain2bScan real-saliva profiles."""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np


def read_profile(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in handle if line.strip()]


def squareform(entries, labels):
    matrix = np.zeros((len(labels), len(labels)), dtype=float)
    index = {label: position for position, label in enumerate(labels)}
    for (left, right), value in entries:
        matrix[index[left], index[right]] = matrix[index[right], index[left]] = value
    return matrix


def bray_curtis(matrix: np.ndarray) -> np.ndarray:
    n = len(matrix)
    distances = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            denominator = (matrix[i] + matrix[j]).sum()
            value = np.abs(matrix[i] - matrix[j]).sum() / denominator if denominator else 0.0
            distances[i, j] = distances[j, i] = value
    return distances


def permanova(distance: np.ndarray, labels: np.ndarray, permutations: int = 4999,
              seed: int = 42):
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    n = len(labels)
    groups = np.unique(labels)
    a = len(groups)
    squared = distance ** 2

    def sums(trial_labels):
        total = squared[np.triu_indices(n, 1)].sum() / n
        within = 0.0
        for group in np.unique(trial_labels):
            indices = np.where(trial_labels == group)[0]
            count = len(indices)
            if count > 1:
                within += squared[np.ix_(indices, indices)][
                    np.triu_indices(count, 1)].sum() / count
        return total, within

    total, within = sums(labels)
    between = total - within
    between_df = a - 1
    within_df = n - a
    f_stat = ((between / between_df) / (within / within_df)
              if within_df and within else np.inf)
    r2 = between / total
    greater = 1
    for _ in range(permutations):
        trial = rng.permutation(labels)
        trial_total, trial_within = sums(trial)
        trial_between = trial_total - trial_within
        trial_f = ((trial_between / between_df) / (trial_within / within_df)
                   if within_df and trial_within else np.inf)
        greater += trial_f >= f_stat
    return r2, f_stat, greater / (permutations + 1)


def nearest_subject(distance: np.ndarray, labels: np.ndarray) -> float:
    labels = np.asarray(labels)
    correct = 0
    for i in range(len(labels)):
        candidates = distance[i].copy()
        candidates[i] = np.inf
        correct += labels[int(np.argmin(candidates))] == labels[i]
    return correct / len(labels)


def profile_matrix(rows: list[dict[str, str]], level: str, samples: list[str]):
    features = sorted({row["species"] if level == "species"
                       else f'{row["species"]}|{row["cluster"]}' for row in rows})
    sample_index = {sample: i for i, sample in enumerate(samples)}
    feature_index = {feature: i for i, feature in enumerate(features)}
    matrix = np.zeros((len(samples), len(features)), dtype=float)
    for row in rows:
        feature = row["species"] if level == "species" else f'{row["species"]}|{row["cluster"]}'
        matrix[sample_index[row["sample"]], feature_index[feature]] += float(
            row.get("sample_fraction", row.get("abundance", "0")))
    totals = matrix.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    return matrix / totals


def benjamini_hochberg(pvalues: list[float]) -> np.ndarray:
    pvalues = np.asarray(pvalues)
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    output = np.empty_like(ranked)
    output[order] = np.minimum(ranked, 1.0)
    return output


def analyze_panel(name: str, rows: list[dict[str, str]], delimiter: str,
                  subject_index: int, output_dir: Path):
    samples = sorted({row["sample"] for row in rows})
    labels = np.asarray([sample.split(delimiter)[subject_index] for sample in samples])
    summary_rows = []
    for level in ("species", "strain"):
        matrix = profile_matrix(rows, level, samples)
        distance = bray_curtis(matrix)
        r2, pseudo_f, pvalue = permanova(distance, labels)
        accuracy = nearest_subject(distance, labels)
        summary_rows.append({
            "panel": name, "level": level, "n_samples": len(samples),
            "n_features": matrix.shape[1], "R2": r2, "pseudo_F": pseudo_f,
            "p_value": pvalue, "LOO_accuracy": accuracy,
        })
    with (output_dir / f"{name}_overall_host_discrimination.tsv").open(
            "w", newline="") as handle:
        fields = ["panel", "level", "n_samples", "n_features", "R2", "pseudo_F",
                  "p_value", "LOO_accuracy"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(summary_rows)

    species_rows = []
    for species in sorted({row["species"] for row in rows}):
        selected = [row for row in rows if row["species"] == species]
        species_samples = sorted({row["sample"] for row in selected})
        species_labels = labels[[samples.index(sample) for sample in species_samples]]
        clusters = sorted({row["cluster"] for row in selected})
        present = 0
        for sample in species_samples:
            if any(row["sample"] == sample for row in selected):
                present += 1
        if present < 10 or len(clusters) < 2:
            continue
        feature_matrix = np.zeros((len(species_samples), len(clusters)))
        cluster_index = {cluster: i for i, cluster in enumerate(clusters)}
        sample_index = {sample: i for i, sample in enumerate(species_samples)}
        for row in selected:
            feature_matrix[sample_index[row["sample"]],
                           cluster_index[row["cluster"]]] += float(row["abundance"])
        totals = feature_matrix.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        r2, pseudo_f, pvalue = permanova(bray_curtis(feature_matrix / totals),
                                         species_labels)
        species_rows.append({
            "species": species, "n_samples_present": present,
            "n_clusters": len(clusters), "strain_R2_subject": r2,
            "pseudo_F": pseudo_f, "p_value": pvalue,
        })
    qvalues = benjamini_hochberg([row["p_value"] for row in species_rows])
    for row, qvalue in zip(species_rows, qvalues):
        row["BH_q"] = qvalue
        row["significant"] = int(qvalue < 0.05)
    with (output_dir / f"{name}_perspecies_host_discrimination.tsv").open(
            "w", newline="") as handle:
        fields = ["species", "n_samples_present", "n_clusters",
                  "strain_R2_subject", "pseudo_F", "p_value", "BH_q", "significant"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(species_rows)
    return summary_rows


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("panels", nargs="+", help="name=path pairs")
    parser.add_argument("--sample-delimiter", default="_")
    parser.add_argument("--subject-field-index", type=int, default=0)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=True)
    for pair in args.panels:
        name, path = pair.split("=", 1)
        analyze_panel(name, read_profile(Path(path)), args.sample_delimiter,
                      args.subject_field_index, output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
