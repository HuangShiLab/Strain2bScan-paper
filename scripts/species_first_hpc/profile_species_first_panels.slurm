#!/bin/bash
#SBATCH --job-name=s2bs_speciesfirst
#SBATCH --partition=amd
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/profile_species_first_panels_%j.out
#SBATCH --error=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130/logs/profile_species_first_panels_%j.err
set -euo pipefail
PROJ=/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130
S2BS=/lustre1/g/aos_shihuang/Strain2bScan/target/release/strain2bscan
export STRAIN2BSCAN_THREADS=16
run() {
 label=$1; dbs=$2; manifest=$3; out=$4; timefile=$5
 /usr/bin/time -v -o "$timefile" "$S2BS" batch \
  --dbs "$dbs" --manifest "$manifest" --enzyme BcgI \
  --min-species-markers 50 --min-species-detect 5 \
  --min-support 8 --min-coverage 0.1 --min-consistency 0.5 \
  --out "$out" > "${out%.tsv}.stdout.txt"
 echo "$label done: $(wc -l < "$out") lines"
}
run saliva_method1_cap20 "$PROJ/gtdb_species_panels/method1_primary_cap20_dbs" "$PROJ/results/saliva32_manifest.csv" "$PROJ/results/saliva32_method1_cap20_bcgI.tsv" "$PROJ/results/saliva32_method1_cap20_bcgI.time"
run saliva_method2_rep1 "$PROJ/method2_species_db/representative_cap1" "$PROJ/results/saliva32_manifest.csv" "$PROJ/results/saliva32_method2_rep1_bcgI.tsv" "$PROJ/results/saliva32_method2_rep1_bcgI.time"
run monkey_method1_cap20 "$PROJ/gtdb_species_panels/method1_primary_cap20_dbs" "$PROJ/results/monkey148_manifest.csv" "$PROJ/results/monkey148_method1_cap20_bcgI.tsv" "$PROJ/results/monkey148_method1_cap20_bcgI.time"
run monkey_method2_rep1 "$PROJ/method2_species_db/representative_cap1" "$PROJ/results/monkey148_manifest.csv" "$PROJ/results/monkey148_method2_rep1_bcgI.tsv" "$PROJ/results/monkey148_method2_rep1_bcgI.time"
echo SPECIES_FIRST_PROFILE_DONE
