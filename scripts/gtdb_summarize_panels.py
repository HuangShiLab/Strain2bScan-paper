#!/usr/bin/env python3
"""Summarize cluster databases and hash their marker-space files."""
from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def members(path: Path) -> tuple[int, int]:
    genomes: set[str] = set()
    clusters: set[str] = set()
    with path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            genome, cluster = line.rstrip("\n").split("\t")[:2]
            genomes.add(genome)
            clusters.add(cluster)
    return len(genomes), len(clusters)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--db-dir", required=True)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--marker-mode", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--hash-databases", action="store_true")
    args = parser.parse_args()
    counts_path = Path(args.counts)
    db_dir = Path(args.db_dir)
    with counts_path.open() as handle:
        header = handle.readline().strip().split("\t")
        rows = []
        for line in handle:
            if not line.strip():
                continue
            values = line.strip().split("\t")
            if len(values) != len(header):
                raise ValueError(f"malformed count row: {line}")
            rows.append({key: value.strip("\r\n") for key, value in zip(header, values)})
    output_fields = ["panel", "marker_mode", "species", "genome_dir_species_stem",
                     "selected_genomes", "database_member_genomes",
                     "database_clusters", "database_file"]
    if args.hash_databases:
        output_fields.append("database_sha256")
    output_rows = []
    for row in rows:
        stem = row["genome_dir_species_stem"]
        database = db_dir / f"{stem}.tsv"
        member_table = db_dir / f"{stem}.members.tsv"
        if not database.exists() or not member_table.exists():
            continue
        genome_count, cluster_count = members(member_table)
        output = {
            "panel": args.panel,
            "marker_mode": args.marker_mode,
            "species": row["canonical_species"].strip("\r"),
            "genome_dir_species_stem": stem,
            "selected_genomes": int(row["n_selected"].strip("\r")),
            "database_member_genomes": genome_count,
            "database_clusters": cluster_count,
            "database_file": str(database),
        }
        if args.hash_databases:
            output["database_sha256"] = sha256(database)
        output_rows.append(output)
    with Path(args.output).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=output_fields,
                                lineterminator="\n")
        writer.writeheader(); writer.writerows(output_rows)
    print(f"{args.panel}: {len(output_rows)} databases -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
