#!/usr/bin/env python3
"""Select a deterministic GTDB r226 genome panel for the 15 simulation species.

The selection treats GTDB letter-suffixed species labels (for example,
Prevotella copri_A) as distinct species-level GTDB groups but aggregates them
under the canonical NCBI-style species name used by the simulation design.  It
balances up to 50 genomes across those GTDB groups and prefers RefSeq
representative paths before GenBank paths within each group.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict
from pathlib import Path


DEFAULT_SPECIES = [
    "Akkermansia muciniphila", "Clostridioides difficile",
    "Cutibacterium acnes", "Escherichia coli", "Fusobacterium nucleatum",
    "Klebsiella pneumoniae", "Lactiplantibacillus plantarum",
    "Mycobacterium tuberculosis", "Phocaeicola dorei",
    "Porphyromonas gingivalis", "Prevotella copri", "Salmonella enterica",
    "Staphylococcus aureus", "Staphylococcus epidermidis",
    "Streptococcus pneumoniae",
]


def canonical_species(label: str, targets: set[str]) -> str | None:
    """Return canonical target name for a GTDB species label."""
    if not label.startswith("s__"):
        return None
    name = label[3:]
    # GTDB r226 merges NCBI Gardnerella into Bifidobacterium and uses
    # Bifidobacterium vaginale (plus letter suffixes) for G. vaginalis genomes.
    is_vaginale = name == "Bifidobacterium vaginale" or re.fullmatch(
        r"Bifidobacterium vaginale_[A-Z]", name)
    if is_vaginale and "Gardnerella vaginalis" in targets:
        return "Gardnerella vaginalis"
    if name in targets:
        return name
    suffix_match = re.fullmatch(r"(.+)_[A-Z]", name)
    if suffix_match and suffix_match.group(1) in targets:
        return suffix_match.group(1)
    return None


def safe_stem(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.]+", "_", name).strip("_")


def candidate_key(path: str, accession: str) -> tuple:
    # RefSeq paths tend to be curated reference assemblies. Accession order is
    # a deterministic, reproducible tie-breaker.
    prefix_priority = 0 if Path(path).name.startswith("GCF_") else 1
    return (prefix_priority, accession, path)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mapping", required=True, help="GTDB mapping .tsv.gz")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--genome-root", required=True,
                        help="Root used to rewrite absolute mapping paths if needed")
    parser.add_argument("--max-per-canonical-species", type=int, default=50)
    parser.add_argument("--species-file",
                        help="one canonical species per line; defaults to 15 simulation species")
    args = parser.parse_args()

    if args.species_file:
        targets = {line.strip() for line in Path(args.species_file).read_text().splitlines()
                   if line.strip() and not line.startswith("#")}
    else:
        targets = set(DEFAULT_SPECIES)
    by_canonical: dict[str, dict[str, list[dict]]] = defaultdict(
        lambda: defaultdict(list))
    mapping_candidates = 0
    opener = gzip.open if args.mapping.endswith(".gz") else open
    with opener(args.mapping, "rt") as src:
        header = src.readline().rstrip("\n").split("\t")
        expected = ["#unique_name", "kingdom", "phylum", "class", "order",
                    "family", "genus", "specie", "strain",
                    "genome_ref/genome_path"]
        if header != expected:
            raise ValueError(f"unexpected mapping header: {header}")
        for line_number, line in enumerate(src, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(expected):
                raise ValueError(f"malformed mapping line {line_number}: {fields}")
            accession, taxonomy, path = fields[0], fields[7], fields[9]
            canonical = canonical_species(taxonomy, targets)
            if canonical is None:
                continue
            if not path.startswith("/"):
                raise ValueError(f"non-absolute genome path on line {line_number}")
            by_canonical[canonical][taxonomy].append({
                "accession": accession,
                "taxonomy": taxonomy,
                "fasta_path": path,
            })
            mapping_candidates += 1

    outdir = Path(args.outdir)
    genome_root = Path(args.genome_root).resolve()
    (outdir / "gtdb_simulation_genomes").mkdir(parents=True, exist_ok=True)
    (outdir / "logs").mkdir(parents=True, exist_ok=True)
    selection_rows: list[dict] = []
    count_rows: list[dict] = []

    for canonical in sorted(by_canonical):
        groups = by_canonical[canonical]
        # Base GTDB name first, then suffixed GTDB groups deterministically.
        group_order = sorted(groups, key=lambda x: (x != canonical, x))
        for group in group_order:
            groups[group].sort(key=lambda row: candidate_key(
                row["fasta_path"], row["accession"]))
        candidate_total = sum(len(groups[group]) for group in group_order)
        selected: list[dict] = []
        group_cycle = iter(range(10**9))
        # Round-robin over nonempty groups, taking each group's next-ranked
        # candidate. This avoids one abundant suffix occupying the full quota.
        while len(selected) < args.max_per_canonical_species:
            progressed = False
            cursor = 0
            while cursor < len(group_order) and len(selected) < args.max_per_canonical_species:
                group = group_order[cursor]
                cursor += 1
                if groups[group]:
                    selected.append(groups[group].pop(0))
                    progressed = True
            if not progressed:
                break
        del group_cycle

        stem = safe_stem(canonical)
        species_dir = outdir / "gtdb_simulation_genomes" / stem
        species_dir.mkdir(parents=True, exist_ok=True)
        for expected_old in species_dir.iterdir():
            if expected_old.is_symlink() or expected_old.is_file():
                expected_old.unlink()
            elif expected_old.is_dir():
                raise RuntimeError(f"unexpected directory in genome panel: {expected_old}")

        for rank, row in enumerate(selected, 1):
            source = Path(row["fasta_path"])
            if not source.exists():
                source_resolved = genome_root / source.relative_to(source.anchor)
                if not source_resolved.exists():
                    raise FileNotFoundError(source)
                source = source_resolved
            source_suffix = ".fna" if source.name.endswith(".fna") else ".fna.gz"
            target = species_dir / f"{row['accession']}_genomic{source_suffix}"
            if target.exists() or target.is_symlink():
                target.unlink()
            os.symlink(source.resolve(), target)
            selection_rows.append({
                "canonical_species": canonical,
                "genome_dir_species_stem": stem,
                "gtdb_species": row["taxonomy"],
                "accession": row["accession"],
                "fasta_path": str(source.resolve()),
                "genome_link": str(target),
                "selection_rank": rank,
                "candidate_rank_within_gtdb_species": 0,
            })
        count_rows.append({
            "canonical_species": canonical,
            "genome_dir_species_stem": stem,
            "n_gtdb_species_groups": len(group_order),
            "n_candidates_all": candidate_total,
            "n_selected": len(selected),
        })

    candidate_rank_lookup: dict[tuple[str, str], int] = defaultdict(int)
    for row in selection_rows:
        key = (row["gtdb_species"], row["canonical_species"])
        candidate_rank_lookup[key] += 1
        row["candidate_rank_within_gtdb_species"] = candidate_rank_lookup[key]

    selection_path = outdir / "gtdb_simulation_panel_manifest.tsv"
    with selection_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=[
            "canonical_species", "genome_dir_species_stem", "gtdb_species",
            "accession", "fasta_path", "genome_link", "selection_rank",
            "candidate_rank_within_gtdb_species"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(selection_rows)

    counts_path = outdir / "gtdb_simulation_panel_counts.tsv"
    with counts_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=[
            "canonical_species", "genome_dir_species_stem",
            "n_gtdb_species_groups", "n_candidates_all", "n_selected"],
            lineterminator="\n")
        writer.writeheader()
        writer.writerows(count_rows)

    print(f"mapping_candidates={mapping_candidates}")
    print(f"selected_genomes={len(selection_rows)}")
    print(f"selection_manifest={selection_path}")
    print(f"counts={counts_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
