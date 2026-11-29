#!/usr/bin/env python3
"""Summarize GTDB public-cohort profiles and isolate species self-calls."""
from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


EXPECTED_ISOLATES = {
    "SRR32076385": "Escherichia_coli",
    "SRR32076393": "Escherichia_coli",
    "SRR32076407": "Escherichia_coli",
    "SRR32076422": "Bifidobacterium_breve",
    "SRR32076429": "Bifidobacterium_bifidum",
    "SRR32076444": "Bifidobacterium_longum",
}


def read_profile(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        header = handle.readline().lstrip("#").rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t")))
                for line in handle if line.strip()]


def runtime(path: Path) -> tuple[float, float]:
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


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--profile", required=True)
    parser.add_argument("--variant", required=True)
    parser.add_argument("--runtime", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    outdir = Path(args.outdir)
    rows = read_profile(Path(args.profile))
    by_sample: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_sample[row["sample"]].append(row)

    elapsed, rss = runtime(Path(args.runtime))
    sample_rows = []
    for sample in sorted(by_sample):
        selected = by_sample[sample]
        sample_rows.append({
            "sample": sample,
            "project": sample.split("_", 1)[0],
            "n_calls": len(selected),
            "n_species": len({row["species"] for row in selected}),
            "max_coverage": max(float(row["coverage"]) for row in selected),
            "max_global_abundance": max(float(row["global_abundance"]) for row in selected),
            "species": ";".join(sorted({row["species"] for row in selected})),
        })
    with (outdir / f"sample_summary_{args.variant}.tsv").open("w", newline="") as handle:
        fields = ["sample", "project", "n_calls", "n_species", "max_coverage",
                  "max_global_abundance", "species"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(sample_rows)

    project_calls: Counter[str] = Counter()
    project_positive: Counter[str] = Counter()
    for row in sample_rows:
        project_calls[row["project"]] += row["n_calls"]
        project_positive[row["project"]] += 1
    project_rows = [{
        "project": project,
        "positive_samples": project_positive[project],
        "strain_calls": project_calls[project],
        "mean_calls_per_positive_sample": project_calls[project] / project_positive[project],
    } for project in sorted(project_calls)]
    with (outdir / f"project_summary_{args.variant}.tsv").open("w", newline="") as handle:
        fields = ["project", "positive_samples", "strain_calls",
                  "mean_calls_per_positive_sample"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(project_rows)

    isolate_rows = []
    for run, expected in EXPECTED_ISOLATES.items():
        sample = f"PRJNA1191225_{run}"
        observed = sorted({row["species"] for row in by_sample.get(sample, [])})
        isolate_rows.append({
            "sample": sample,
            "expected_species": expected,
            "observed_species": ";".join(observed) if observed else "--",
            "expected_species_called": expected in observed,
            "n_calls": len(by_sample.get(sample, [])),
        })
    with (outdir / f"isolate_species_validation_{args.variant}.tsv").open(
            "w", newline="") as handle:
        fields = ["sample", "expected_species", "observed_species",
                  "expected_species_called", "n_calls"]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(isolate_rows)

    efficiency = {
        "variant": args.variant,
        "wall_seconds": elapsed,
        "samples": 22,
        "seconds_per_sample": elapsed / 22,
        "peak_rss_mib": rss,
    }
    with (outdir / f"efficiency_{args.variant}.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(efficiency),
                                lineterminator="\n")
        writer.writeheader(); writer.writerow(efficiency)
    print(f"{args.variant}: {len(rows)} calls, {len(by_sample)} positive samples, "
          f"{sum(r['expected_species_called'] for r in isolate_rows)}/6 isolate species self-calls")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
