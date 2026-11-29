#!/usr/bin/env python3
"""Score Strain2bScan GTDB simulation profiles in their own cluster space."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import statistics
from collections import defaultdict
from pathlib import Path


METRICS = ("precision", "recall", "f1")


def metrics(truth: set[str], pred: set[str]) -> tuple[float, float, float, int, int, int]:
    tp, fp, fn = len(truth & pred), len(pred - truth), len(truth - pred)
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return precision, recall, f1, tp, fp, fn


def split_clusters(value: str) -> set[str]:
    return {component.strip() for component in value.split("|") if component.strip()}


def read_tabular(path: Path) -> list[dict[str, str]]:
    delimiter = "," if path.suffix.lower() == ".csv" else "\t"
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def truth_rows(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            rows.append(dict(zip(["strain", "cluster", "relative_abundance",
                                  "coverage", "mean_depth", "n_strains", "strategy"], fields)))
    return rows


def aggregate(rows: list[dict], group_field: str) -> list[dict]:
    grouped: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        grouped[row[group_field]].append(row)
    output = []
    for key in sorted(grouped):
        selected = grouped[key]
        values = [tuple(float(row[name]) for name in METRICS) for row in selected]
        means = [sum(value[index] for value in values) / len(values) for index in range(3)]
        medians = [statistics.median([value[index] for value in values]) for index in range(3)]
        output.append({
            "group": key,
            "n": len(selected),
            **{f"mean_{name}": means[index] for index, name in enumerate(METRICS)},
            **{f"median_{name}": medians[index] for index, name in enumerate(METRICS)},
            "fraction_perfect_f1": sum(float(row["f1"]) == 1.0 for row in selected) / len(selected),
        })
    return output


def write_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].keys()) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score_single(profile_path: Path, manifest_path: Path, outdir: Path) -> int:
    predictions: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    with profile_path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("#sample") or row.get("sample"):
                sample = row.get("#sample") or row.get("sample")
                predictions[sample][row["species"]].update(split_clusters(row["cluster"]))
    manifest = {row["sample"]: row for row in read_tabular(manifest_path)}
    output_rows = []
    for sample in sorted(manifest):
        species = manifest[sample]["species"]
        truth = {row["cluster"] for row in truth_rows(Path(manifest[sample]["truth"]))}
        pred = predictions.get(sample, {}).get(species, set())
        precision, recall, f1, tp, fp, fn = metrics(truth, pred)
        parts = sample.split("__", 1)[1].split("_")
        strategy = parts[0]
        strain_count = parts[1].removeprefix("k")
        replicate = parts[2].removeprefix("rep")
        depth = parts[3].removeprefix("d")
        output_rows.append({
            "species": species, "sample": sample, "strategy": strategy,
            "strain_count": strain_count, "replicate": replicate, "depth": depth,
            "n_truth_clusters": len(truth), "n_pred_clusters": len(pred),
            "TP": tp, "FP": fp, "FN": fn, "precision": precision,
            "recall": recall, "f1": f1,
        })
    write_tsv(outdir / "single_persample.tsv", output_rows)
    for field, filename in (("species", "single_by_species.tsv"),
                            ("depth", "single_by_depth.tsv"),
                            ("strategy", "single_by_strategy.tsv"),
                            ("strain_count", "single_by_strain_count.tsv")):
        write_tsv(outdir / filename, aggregate(output_rows, field))
    return len(output_rows)


def score_multi(profile_path: Path, manifest_path: Path, outdir: Path) -> int:
    predictions: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    with profile_path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sample = row.get("#sample") or row.get("sample")
            predictions[sample][row["species"]].update(split_clusters(row["cluster"]))
    manifest = {row["sample"]: row for row in read_tabular(manifest_path)}
    species_rows = []
    cluster_rows = []
    for sample in sorted(manifest):
        truth_by_species: dict[str, set[str]] = defaultdict(set)
        for row in truth_rows(Path(manifest[sample]["truth"])):
            species = row["strain"]  # multi truth schema uses strain column for species
            truth_by_species[species].add(row["cluster"])
        pred_by_species = predictions.get(sample, {})
        truth_species = set(truth_by_species)
        pred_species = set(pred_by_species)
        precision, recall, f1, tp, fp, fn = metrics(truth_species, pred_species)
        gradient = manifest[sample]["gradient"]
        species_rows.append({
            "sample": sample, "gradient": gradient,
            "n_truth_species": len(truth_species), "n_pred_species": len(pred_species),
            "TP": tp, "FP": fp, "FN": fn, "precision": precision,
            "recall": recall, "f1": f1,
        })
        all_truth_clusters: set[tuple[str, str]] = set()
        all_pred_clusters: set[tuple[str, str]] = set()
        for species in truth_species | set(pred_by_species):
            truth = truth_by_species.get(species, set())
            pred = pred_by_species.get(species, set())
            for cluster in truth:
                all_truth_clusters.add((species, cluster))
            for cluster in pred:
                all_pred_clusters.add((species, cluster))
        precision, recall, f1, tp, fp, fn = metrics(all_truth_clusters, all_pred_clusters)
        cluster_rows.append({
            "sample": sample, "gradient": gradient,
            "n_truth_clusters": len(all_truth_clusters),
            "n_pred_clusters": len(all_pred_clusters),
            "TP": tp, "FP": fp, "FN": fn, "precision": precision,
            "recall": recall, "f1": f1,
        })
    write_tsv(outdir / "multi_persample_species.tsv", species_rows)
    write_tsv(outdir / "multi_persample_clusters.tsv", cluster_rows)
    write_tsv(outdir / "multi_by_gradient_species.tsv",
              aggregate(species_rows, "gradient"))
    write_tsv(outdir / "multi_by_gradient_clusters.tsv",
              aggregate(cluster_rows, "gradient"))
    return len(species_rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--single-profile", required=True)
    parser.add_argument("--single-manifest", required=True)
    parser.add_argument("--multi-profile", required=True)
    parser.add_argument("--multi-manifest", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--software-commit", required=True)
    parser.add_argument("--reference", default="GTDB r226")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    single_n = score_single(Path(args.single_profile), Path(args.single_manifest), outdir)
    multi_n = score_multi(Path(args.multi_profile), Path(args.multi_manifest), outdir)
    provenance = {
        "reference": args.reference,
        "software_commit": args.software_commit,
        "binary_sha256": sha256(Path(args.binary)),
        "single_samples_scored": single_n,
        "multi_samples_scored": multi_n,
        "single_metrics_space": "species-resolved 0.95 cluster components",
        "multi_metrics": "species presence and species-resolved cluster components",
    }
    (outdir / "scoring_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
