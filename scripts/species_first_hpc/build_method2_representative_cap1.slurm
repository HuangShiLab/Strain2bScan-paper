#!/bin/bash
#SBATCH --job-name=s2bs_m2rep1
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/build_method2_representative_cap1_%j.out
#SBATCH --error=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/build_method2_representative_cap1_%j.err
set -euo pipefail
PROJ=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130
S2BS=/lustre1/g/aos_shihuang/Strain2bScan/target/release/strain2bscan
export STRAIN2BSCAN_THREADS=16
mkdir -p "$PROJ/method2_species_db/representative_cap1"
tail -n +2 "$PROJ/gtdb_species_panels/method2_representative_cap1/gtdb_simulation_panel_counts.tsv" | while IFS=$'\t' read -r target stem groups candidates n; do
  db="$PROJ/method2_species_db/representative_cap1/${stem}.tsv"
  echo "[ $(date -Is) ] building representative $target ($stem)"
  "$S2BS" cluster --genomes "$PROJ/gtdb_species_panels/method2_representative_cap1/gtdb_simulation_genomes/$stem" --enzyme BcgI --similarity 0.95 --out "$db"
done
echo METHOD2_REPRESENTATIVE_CAP1_DB_BUILD_DONE
