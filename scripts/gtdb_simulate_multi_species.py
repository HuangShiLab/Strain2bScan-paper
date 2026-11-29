#!/usr/bin/env python3
"""Generate 60 GTDB-r226 multi-species ART communities (20 per depth gradient)."""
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


GRADIENTS = {"low": 1.0, "med": 5.0, "high": 10.0}


def genome_id_from_link(path: Path) -> str:
    return path.name.removesuffix(".fna.gz").removesuffix(".fna")


def stable_seed(*parts) -> int:
    payload = "|".join(map(str, parts)).encode()
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def read_cluster_members(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            genome, cluster = line.rstrip("\n").split("\t")[:2]
            clusters.setdefault(cluster, []).append(genome)
    return clusters


def prepare_plain_genome(link: Path, plain_dir: Path) -> Path:
    accession = link.name.split("_genomic", 1)[0]
    plain_dir.mkdir(parents=True, exist_ok=True)
    plain = plain_dir / f"{accession}.fna"
    if plain.exists() and plain.stat().st_size:
        return plain
    temporary_fd, temporary_name = tempfile.mkstemp(prefix=f"{plain.name}.",
                                                    suffix=".tmp", dir=plain_dir)
    os.close(temporary_fd)
    temporary = Path(temporary_name)
    if link.name.endswith(".gz"):
        with gzip.open(link, "rb") as src, temporary.open("wb") as dst:
            shutil.copyfileobj(src, dst, 1024 * 1024)
    else:
        shutil.copyfile(link, temporary)
    os.replace(temporary, plain)
    return plain


def gzip_compress(source: Path, target: Path) -> None:
    temporary = target.with_suffix(target.suffix + ".tmp")
    with source.open("rb") as src, temporary.open("wb") as dst:
        subprocess.run(["gzip", "-1", "-c"], stdin=src, stdout=dst, check=True)
    os.replace(temporary, target)


def simulate_sample(task, species_clusters, genome_links, art, plain_root,
                    outdir, tmp_root) -> int:
    gradient, index = task
    rng = random.Random(stable_seed("gtdb-r226", "multi", gradient, index))
    depth = GRADIENTS[gradient]
    gradient_dir = outdir / f"depth_{gradient}"
    reads_dir = gradient_dir / "reads"
    truth_dir = gradient_dir / "truth"
    reads_dir.mkdir(parents=True, exist_ok=True)
    truth_dir.mkdir(parents=True, exist_ok=True)
    sample = f"sample{index:02d}"
    r1 = reads_dir / f"{sample}_R1.fastq.gz"
    r2 = reads_dir / f"{sample}_R2.fastq.gz"
    truth_path = truth_dir / f"{sample}.truth.tsv"
    if r1.exists() and r2.exists() and truth_path.exists():
        return 1
    picks = []
    for species in sorted(species_clusters):
        all_genomes = [genome for genomes in species_clusters[species].values()
                       for genome in genomes]
        strain_count = 2 if len(all_genomes) >= 2 and rng.random() < 0.3 else 1
        for genome in rng.sample(all_genomes, strain_count):
            cluster = next(cluster for cluster, genomes
                           in species_clusters[species].items() if genome in genomes)
            picks.append((species, genome, cluster, rng.lognormvariate(0.0, 1.0)))
    total_weight = sum(weight for *_, weight in picks)
    tmp1 = tmp_root / f"{gradient}_{sample}_1.fq"
    tmp2 = tmp_root / f"{gradient}_{sample}_2.fq"
    tmp1.touch()
    tmp2.touch()
    truth_rows = []
    for part_index, (species, genome, cluster, weight) in enumerate(picks):
        abundance = weight / total_weight
        coverage = max(0.02, abundance * depth * len(picks))
        plain = prepare_plain_genome(genome_links[species][genome],
                                     plain_root / species)
        prefix = tmp_root / f"{gradient}_{sample}_s{part_index}"
        subprocess.run([
            str(art), "-p", "-l", "250", "-f", f"{coverage:.6f}", "-m", "600",
            "-s", "150", "-i", str(plain), "-o", str(prefix), "-na", "-q",
            "-rs", str(2000 + part_index),
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        for part, destination in ((1, tmp1), (2, tmp2)):
            part_file = tmp_root / f"{gradient}_{sample}_s{part_index}{part}.fq"
            with part_file.open("rb") as src, destination.open("ab") as dst:
                shutil.copyfileobj(src, dst, 1024 * 1024)
            part_file.unlink()
        truth_rows.append((species, genome, cluster, abundance, coverage, depth))
    gzip_compress(tmp1, r1)
    gzip_compress(tmp2, r2)
    tmp1.unlink()
    tmp2.unlink()
    with truth_path.open("w") as handle:
        handle.write("#species\tstrain\tcluster\trelative_abundance\tcoverage\tmean_depth\n")
        for species, genome, cluster, abundance, coverage, mean_depth in truth_rows:
            handle.write(f"{species}\t{genome}\t{cluster}\t{abundance:.6f}\t"
                         f"{coverage:.6f}\t{mean_depth:g}\n")
    return 1


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-dir", required=True)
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
        if species_dir.is_dir():
            genome_links[species_dir.name] = {
                genome_id_from_link(path): path
                for path in species_dir.iterdir()
            }
    species_clusters: dict[str, dict[str, list[str]]] = {}
    excluded_genomes: list[tuple[str, str, str]] = []
    for species in genome_links:
        members_path = dbs_root / f"{species}.members.tsv"
        all_members = read_cluster_members(members_path)
        member_genomes = {genome for genomes in all_members.values() for genome in genomes}
        valid_links = {genome: link for genome, link in genome_links[species].items()
                       if genome in member_genomes}
        for genome, link in genome_links[species].items():
            if genome not in member_genomes:
                excluded_genomes.append((species, genome, str(link)))
        genome_links[species] = valid_links
        if not valid_links:
            raise RuntimeError(f"no member genomes remain for {species}")
        species_clusters[species] = {
            cluster: [genome for genome in genomes if genome in valid_links]
            for cluster, genomes in all_members.items()
        }
        species_clusters[species] = {
            cluster: genomes for cluster, genomes in species_clusters[species].items()
            if genomes
        }
    tasks = [(gradient, index) for gradient in GRADIENTS for index in range(1, 21)]
    generated = 0
    with ThreadPoolExecutor(max_workers=args.threads) as executor:
        futures = {
            executor.submit(simulate_sample, task, species_clusters, genome_links,
                            Path(args.art), plain_root, outdir, tmp_root): task
            for task in tasks
        }
        for future in as_completed(futures):
            generated += future.result()
            print(f"generated={generated}/{len(tasks)}", flush=True)
    run_rows = []
    for truth_path in sorted(outdir.glob("depth_*/truth/*.truth.tsv")):
        sample = truth_path.stem.removesuffix(".truth")
        gradient = truth_path.parts[-3]
        reads_dir = truth_path.parents[1] / "reads"
        run_rows.append({
            "sample": f"{gradient}__{sample}",
            "gradient": gradient,
            "r1": str(reads_dir / f"{sample}_R1.fastq.gz"),
            "r2": str(reads_dir / f"{sample}_R2.fastq.gz"),
            "truth": str(truth_path),
        })
    manifest_path = outdir / "run_manifest.tsv"
    with manifest_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=[
            "sample", "gradient", "r1", "r2", "truth"])
        writer.writeheader()
        writer.writerows(run_rows)
    summary = {
        "design": "gtdb-r226 15-species community; low/med/high; 20 samples each",
        "generated_samples": generated,
        "manifest_samples": len(run_rows),
        "seed_scheme": "sha256 first 64 bits; scope=gtdb-r226 multi",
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
