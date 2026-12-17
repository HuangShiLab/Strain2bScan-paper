#!/usr/bin/env python3
"""Summarize species-first GTDB panels and method1/method2 agreement."""
from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path


def read_profile(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in handle if line.strip()]


def parse_time(path: Path) -> tuple[float, float]:
    elapsed = rss = None
    for line in path.read_text().splitlines():
        if "Elapsed (wall clock) time" in line:
            value = line.split(":", 1)[1].strip().split(" ")[-1]
            parts = [float(part) for part in value.split(":")]
            elapsed = sum(part * factor for part, factor in zip(
                reversed(parts), (1, 60, 3600)))
        elif "Maximum resident set size" in line:
            rss = float(line.rsplit(":", 1)[1].strip()) / 1024
    if elapsed is None or rss is None:
        raise ValueError(f"incomplete time file: {path}")
    return elapsed, rss


def jaccard(left: set[str], right: set[str]) -> float:
    union = left | right
    return len(left & right) / len(union) if union else 1.0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--method1", required=True)
    parser.add_argument("--method2", required=True)
    parser.add_argument("--expected-species", required=True)
    parser.add_argument("--manifest", required=True,
                        help="batch manifest defining the full sample denominator")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    profiles = {
        "method1_cap20": read_profile(Path(args.method1)),
        "method2_rep1": read_profile(Path(args.method2)),
    }
    expected = {line.strip() for line in Path(args.expected_species).read_text().splitlines()
                if line.strip() and line.strip() != "human"}
    delimiter = "," if Path(args.manifest).suffix.lower() == ".csv" else "\t"
    with Path(args.manifest).open(newline="") as handle:
        manifest_rows = list(csv.DictReader(handle, delimiter=delimiter))
    samples = sorted(row["sample"] for row in manifest_rows)
    summary_rows = []
    per_sample_rows = []
    grouped_profiles = {
        label: {sample: [] for sample in samples}
        for label, rows in profiles.items()
    }
    for label, rows in profiles.items():
        for row in rows:
            grouped_profiles[label].setdefault(row["sample"], []).append(row)
    for label, rows in profiles.items():
        by_sample = grouped_profiles[label]
        species_sets = {sample: {row["species"] for row in by_sample[sample]}
                        for sample in samples}
        elapsed, rss = parse_time(outdir / f"{args.dataset}_{label}_bcgI.time")
        summary_rows.append({
            "dataset": args.dataset,
            "method": label,
            "samples": len(samples),
            "positive_samples": sum(bool(rows) for rows in by_sample.values()),
            "strain_calls": len(rows),
            "unique_called_species": len({row["species"] for row in rows}),
            "median_calls_per_sample": statistics.median(len(by_sample[s]) for s in samples),
            "median_species_per_sample": statistics.median(len(species_sets[s]) for s in samples),
            "median_expected_species_recall": statistics.median(
                len(species_sets[s] & expected) / len(expected) for s in samples),
            "wall_seconds": elapsed,
            "seconds_per_sample": elapsed / len(samples),
            "peak_rss_mib": rss,
        })
    # Method2 is a reduced-reference diagnostic, not a truth standard.
    m1_sets = {sample: {row["species"] for row in grouped_profiles["method1_cap20"][sample]}
               for sample in samples}
    m2_sets = {sample: {row["species"] for row in grouped_profiles["method2_rep1"][sample]}
               for sample in samples}
    for sample in samples:
        per_sample_rows.append({
            "sample": sample,
            "method1_species": len(m1_sets[sample]),
            "method2_species": len(m2_sets[sample]),
            "shared_species": len(m1_sets[sample] & m2_sets[sample]),
            "method1_only_species": len(m1_sets[sample] - m2_sets[sample]),
            "method2_only_species": len(m2_sets[sample] - m1_sets[sample]),
            "species_jaccard": jaccard(m1_sets[sample], m2_sets[sample]),
            "method2_relative_to_method1_precision": (
                len(m2_sets[sample] & m1_sets[sample]) / len(m2_sets[sample])
                if m2_sets[sample] else 1.0),
            "method2_relative_to_method1_recall": (
                len(m2_sets[sample] & m1_sets[sample]) / len(m1_sets[sample])
                if m1_sets[sample] else 1.0),
        })
    with (outdir / f"{args.dataset}_method_summary.tsv").open("w", newline="") as handle:
        fields = list(summary_rows[0])
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(summary_rows)
    with (outdir / f"{args.dataset}_method_agreement.tsv").open("w", newline="") as handle:
        fields = list(per_sample_rows[0])
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(per_sample_rows)
    aggregate = {
        "dataset": args.dataset,
        "n_samples": len(samples),
        "median_species_jaccard": statistics.median(
            row["species_jaccard"] for row in per_sample_rows),
        "mean_species_jaccard": statistics.mean(
            row["species_jaccard"] for row in per_sample_rows),
        "median_method2_precision_vs_method1": statistics.median(
            row["method2_relative_to_method1_precision"] for row in per_sample_rows),
        "median_method2_recall_vs_method1": statistics.median(
            row["method2_relative_to_method1_recall"] for row in per_sample_rows),
    }
    with (outdir / f"{args.dataset}_method_agreement_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(aggregate),
                                lineterminator="\n")
        writer.writeheader(); writer.writerow(aggregate)
    print(aggregate)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
