#!/usr/bin/env python3
"""Generate the GTDB-r226 single-species ART simulation set on HPC.

The design follows the frozen 2,025-sample StrainScan-aligned benchmark:
2/3/5 strains, different-cluster and same-cluster strategies, five replicates,
and 0.5/1/3/5/10x mean per-strain depths. Communities that are impossible in
the selected GTDB cluster space are recorded explicitly and not substituted.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path


PROFILES = {2: [100, 10], 3: [100, 50, 10], 5: [100, 70, 50, 20, 10]}
DEPTHS = [0.5, 1.0, 3.0, 5.0, 10.0]
REPS = 5


def genome_id_from_link(path: Path) -> str:
    """Return the basename convention used by Strain2bScan member tables."""
    return path.name.removesuffix(".fna.gz").removesuffix(".fna")


def stable_seed(*parts) -> int:
    payload = "|".join(map(str, parts)).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def read_members(path: Path) -> dict[str, dict[str, list[str]]]:
    result: dict[str, dict[str, list[str]]] = {}
    with path.open() as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise ValueError(f"malformed member line in {path}: {line}")
            genome, cluster = fields[:2]
            result.setdefault(genome, {})[cluster] = True
    return {genome: {"clusters": sorted(clusters)} for genome, clusters in result.items()}


def pick_diff(clusters: dict[str, list[str]], k: int, rng: random.Random):
    if len(clusters) < k:
        return None
    return [(rng.choice(clusters[cluster]), cluster)
            for cluster in rng.sample(sorted(clusters), k)]


def pick_same(members: dict[str, list[str]], k: int, rng: random.Random):
    eligible = {cluster: genomes for cluster, genomes in members.items()
                if len(genomes) >= k}
    if not eligible:
        return None
    cluster = rng.choice(sorted(eligible))
    return [(genome, cluster) for genome in rng.sample(eligible[cluster], k)]


def prepare_plain_genome(link: Path, plain_dir: Path) -> Path:
    accession = link.name.split("_genomic", 1)[0]
    plain_dir.mkdir(parents=True, exist_ok=True)
    plain = plain_dir / f"{accession}.fna"
    if plain.exists() and plain.stat().st_size:
        return plain
    plain_fd, plain_tmp_name = tempfile.mkstemp(prefix=f"{plain.name}.", suffix=".tmp",
                                                dir=plain_dir)
    os.close(plain_fd)
    plain_tmp = Path(plain_tmp_name)
    if link.name.endswith(".gz"):
        with gzip.open(link, "rb") as src, plain_tmp.open("wb") as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)
    else:
        shutil.copyfile(link, plain_tmp)
    os.replace(plain_tmp, plain)
    return plain


def gzip_compress(source: Path, target: Path) -> None:
    target_tmp = target.with_suffix(target.suffix + ".tmp")
    with source.open("rb") as src, target_tmp.open("wb") as dst:
        subprocess.run(["gzip", "-1", "-c"], stdin=src, stdout=dst, check=True)
    os.replace(target_tmp, target)


def simulate_task(task, clusters_by_species, genome_links, art, tmp_root,
                  outdir, plain_root) -> tuple[int, str]:
    species, strategy, k, rep = task
    members = clusters_by_species[species]
    rng = random.Random(stable_seed("gtdb-r226", "single", species, strategy, k, rep))
    strains = (pick_diff if strategy == "diff" else pick_same)(members, k, rng)
    if strains is None:
        return 0, f"impossible:{strategy}_k{k}"
    profile = PROFILES[k]
    total = sum(profile)
    relab = [value / total for value in profile]
    species_out = outdir / species
    reads_dir = species_out / "reads"
    truth_dir = species_out / "truth"
    reads_dir.mkdir(parents=True, exist_ok=True)
    truth_dir.mkdir(parents=True, exist_ok=True)
    for depth in DEPTHS:
        depth_text = f"{depth:g}"
        sample = f"{species}__{strategy}_k{k}_rep{rep}_d{depth_text}"
        r1 = reads_dir / f"{sample}_R1.fastq.gz"
        r2 = reads_dir / f"{sample}_R2.fastq.gz"
        truth = truth_dir / f"{sample}.truth.tsv"
        if r1.exists() and r2.exists() and truth.exists():
            continue
        tmp1 = tmp_root / f"{sample}_1.fq"
        tmp2 = tmp_root / f"{sample}_2.fq"
        tmp1.touch()
        tmp2.touch()
        truth_rows = []
        for index, ((genome, cluster), abundance) in enumerate(zip(strains, relab)):
            coverage = abundance * depth * k
            plain = prepare_plain_genome(genome_links[species][genome],
                                         plain_root / species)
            prefix = tmp_root / f"{sample}_s{index}"
            subprocess.run([
                str(art), "-p", "-l", "250", "-f", f"{coverage:.6f}",
                "-m", "600", "-s", "150", "-i", str(plain), "-o", str(prefix),
                "-na", "-q", "-rs", str(1000 + index),
            ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            for part, destination in ((1, tmp1), (2, tmp2)):
                part_file = tmp_root / f"{sample}_s{index}{part}.fq"
                with part_file.open("rb") as src, destination.open("ab") as dst:
                    shutil.copyfileobj(src, dst, 1024 * 1024)
                part_file.unlink()
            truth_rows.append((genome, cluster, abundance, coverage, depth))
        gzip_compress(tmp1, r1)
        gzip_compress(tmp2, r2)
        tmp1.unlink()
        tmp2.unlink()
        with truth.open("w") as handle:
            handle.write("#strain\tcluster\trelative_abundance\tcoverage\tmean_depth\t"
                         "n_strains\tstrategy\n")
            for genome, cluster, abundance, coverage, mean_depth in truth_rows:
                handle.write(f"{genome}\t{cluster}\t{abundance:.6f}\t{coverage:.6f}\t"
                             f"{mean_depth:g}\t{k}\t{strategy}\n")
    return 1, "ok"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-dir", required=True,
                        help="directory containing gtdb_simulation_genomes and _dbs")
    parser.add_argument("--art", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()

    reference = Path(args.reference_dir)
    genomes_root = reference / "gtdb_simulation_genomes"
    dbs_root = reference / "gtdb_simulation_dbs"
    outdir = Path(args.outdir)
    tmp_root = outdir / "_arttmp"
    plain_root = reference / "gtdb_simulation_art_input"
    outdir.mkdir(parents=True, exist_ok=True)
    tmp_root.mkdir(parents=True, exist_ok=True)
    plain_root.mkdir(parents=True, exist_ok=True)

    genome_links: dict[str, dict[str, Path]] = {}
    for species_dir in sorted(genomes_root.iterdir()):
        if not species_dir.is_dir():
            continue
        genome_links[species_dir.name] = {}
        for link in species_dir.iterdir():
            genome_links[species_dir.name][genome_id_from_link(link)] = link

    clusters_by_species: dict[str, dict[str, list[str]]] = {}
    excluded_genomes: list[tuple[str, str, str]] = []
    for species, links in genome_links.items():
        db_members = dbs_root / f"{species}.members.tsv"
        raw = read_members(db_members)
        genome_to_clusters = {genome: row["clusters"] for genome, row in raw.items()}
        valid_links = {genome: link for genome, link in links.items()
                       if genome in genome_to_clusters}
        for genome, link in links.items():
            if genome not in genome_to_clusters:
                excluded_genomes.append((species, genome, str(link)))
        genome_links[species] = valid_links
        if not valid_links:
            raise RuntimeError(f"no member genomes remain for {species}")
        clusters: dict[str, list[str]] = {}
        for genome in valid_links:
            for cluster in genome_to_clusters[genome]:
                clusters.setdefault(cluster, []).append(genome)
        clusters_by_species[species] = clusters

    tasks = [(species, strategy, k, rep)
             for species in sorted(genome_links)
             for k in (2, 3, 5)
             for strategy in ("diff", "same")
             for rep in range(1, REPS + 1)]
    generated = 0
    skipped: dict[str, int] = {}
    completed_tasks = 0
    with ThreadPoolExecutor(max_workers=args.threads) as executor:
        futures = {
            executor.submit(simulate_task, task, clusters_by_species,
                            genome_links, Path(args.art), tmp_root, outdir,
                            plain_root): task
            for task in tasks
        }
        for future in as_completed(futures):
            task = futures[future]
            count, status = future.result()
            completed_tasks += 1
            if count:
                generated += count
            else:
                skipped[status] = skipped.get(status, 0) + 1
            if completed_tasks % 25 == 0:
                print(f"tasks={completed_tasks}/{len(tasks)} generated_samples={generated} "
                      f"skipped={sum(skipped.values())}", flush=True)

    skip_path = outdir / "skipped_tasks.tsv"
    with skip_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["reason", "task_count"])
        writer.writerows(sorted(skipped.items()))

    run_rows = []
    for truth_path in sorted(outdir.glob("*/*/truth/*.truth.tsv")):
        sample = truth_path.stem.removesuffix(".truth")
        species = truth_path.parts[-3]
        reads_dir = truth_path.parents[1] / "reads"
        run_rows.append({
            "sample": sample,
            "species": species,
            "r1": str(reads_dir / f"{sample}_R1.fastq.gz"),
            "r2": str(reads_dir / f"{sample}_R2.fastq.gz"),
            "truth": str(truth_path),
        })
    manifest_path = outdir / "run_manifest.tsv"
    with manifest_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=[
            "sample", "species", "r1", "r2", "truth"])
        writer.writeheader()
        writer.writerows(run_rows)

    summary = {
        "design": "gtdb-r226 single-species 2/3/5-strain 0.5/1/3/5/10x",
        "planned_tasks": len(tasks),
        "generated_samples": generated,
        "manifest_samples": len(run_rows),
        "skipped_tasks": skipped,
        "seed_scheme": "sha256 first 64 bits; scope=gtdb-r226 single",
        "excluded_genomes_absent_from_cluster_db": excluded_genomes,
    }
    with (outdir / "excluded_genomes.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["species", "accession", "fasta_path"])
        writer.writerows(excluded_genomes)
    (outdir / "simulation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
