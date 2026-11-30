#!/bin/bash
#SBATCH --job-name=s2bs_m1cap20
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/build_method1_primary_cap20_%j.out
#SBATCH --error=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/build_method1_primary_cap20_%j.err
set -euo pipefail
PROJ=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130
S2BS=/lustre1/g/aos_shihuang/Strain2bScan/target/release/strain2bscan
export STRAIN2BSCAN_THREADS=16
mkdir -p "$PROJ/gtdb_species_panels/method1_primary_cap20_dbs"
tail -n +2 "$PROJ/gtdb_species_panels/method1_primary_cap20/gtdb_simulation_panel_counts.tsv" | while IFS=$'\t' read -r target stem groups candidates n; do
  if [ "$n" -lt 2 ]; then echo "skip singleton species: $target n=$n"; continue; fi
  db="$PROJ/gtdb_species_panels/method1_primary_cap20_dbs/${stem}.tsv"
  echo "[ $(date -Is) ] building $target ($stem): $n genomes"
  "$S2BS" cluster --genomes "$PROJ/gtdb_species_panels/method1_primary_cap20/gtdb_simulation_genomes/$stem" --enzyme BcgI --similarity 0.95 --out "$db"
done
echo METHOD1_PRIMARY_CAP20_DB_BUILD_DONE
