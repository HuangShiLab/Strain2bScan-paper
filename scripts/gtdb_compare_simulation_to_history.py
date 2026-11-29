#!/usr/bin/env python3
"""Compare GTDB and historical simulation metrics on exactly matched samples."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np


METRICS = ("precision", "recall", "f1")


def read_table(path: Path) -> dict[str, dict[str, str]]:
    with path.open() as handle:
        return {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}


def paired_bootstrap(values_gtdb: np.ndarray, values_history: np.ndarray,
                     rng: np.random.Generator, replicates: int = 10000):
    deltas = values_gtdb - values_history
    bootstrap = np.empty(replicates, dtype=float)
    n = len(deltas)
    for i in range(replicates):
        indices = rng.integers(0, n, n)
        bootstrap[i] = deltas[indices].mean()
    lower, upper = np.quantile(bootstrap, [0.025, 0.975])
    return lower, upper


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtdb", required=True,
                        help="GTDB single_persample.tsv")
    parser.add_argument("--historical", required=True,
                        help="historical single persample table")
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--label-gtdb", default="GTDB_r226")
    parser.add_argument("--label-historical", default="historical_panel")
    args = parser.parse_args()
    gtdb = read_table(Path(args.gtdb))
    historical = read_table(Path(args.historical))
    matched = sorted(set(gtdb) & set(historical))
    if not matched:
        raise SystemExit("no matched samples")
    rng = np.random.default_rng(42)
    summary = []
    for metric in METRICS:
        values_gtdb = np.asarray([float(gtdb[sample][metric]) for sample in matched])
        values_history = np.asarray([float(historical[sample][metric]) for sample in matched])
        lower, upper = paired_bootstrap(values_gtdb, values_history, rng)
        difference = values_gtdb - values_history
        summary.append({
            "metric": metric,
            "n_matched": len(matched),
            f"{args.label_gtdb}_mean": values_gtdb.mean(),
            f"{args.label_gtdb}_median": np.median(values_gtdb),
            f"{args.label_historical}_mean": values_history.mean(),
            f"{args.label_historical}_median": np.median(values_history),
            "mean_difference": difference.mean(),
            "median_difference": np.median(difference),
            "bootstrap95_lower": lower,
            "bootstrap95_upper": upper,
            "fraction_gtdb_better": float((difference > 0).mean()),
            "fraction_exact_equal": float((difference == 0).mean()),
            "fraction_gtdb_worse": float((difference < 0).mean()),
        })
    output_prefix = Path(args.output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    with (output_prefix.parent / f"{output_prefix.name}_summary.tsv").open(
            "w", newline="") as handle:
        fields = list(summary[0])
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(summary)
    provenance = {
        "gtdb_table": str(Path(args.gtdb)),
        "historical_table": str(Path(args.historical)),
        "match_key": "sample",
        "n_matched": len(matched),
        "bootstrap_replicates": 10000,
        "bootstrap_seed": 42,
        "scope": "paired design-matched subset only; no cross-sample pooling",
    }
    (output_prefix.parent / f"{output_prefix.name}_provenance.json").write_text(
        json.dumps(provenance, indent=2) + "\n")
    print(f"matched={len(matched)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
