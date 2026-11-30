# Species-first GTDB r226 rerun

## Purpose

Test the requested two workflows on real 2bRAD-M data:

1. **Method 1 (recommended)**: Fast2bRAD-M species abundances define candidate
   species; GTDB r226 genomes from those species are clustered into
   strain-cluster DBs; Strain2bScan profiles strains.
2. **Method 2 (diagnostic)**: one GTDB representative genome per candidate
   species is used as a representative species DB, then Strain2bScan performs
   the species gate and within-species search.

This is not a replacement for the current manuscript primary figures yet.

## Species-list threshold

The final primary threshold was deliberately conservative but not saliva-only:

- remove host/non-Bacteria/Archaea rows;
- require species abundance >= 0.01% (`1e-4`) in >= 50% of samples;
- require at least two GTDB genomes for a strain-cluster DB.

Threshold scan (`per-sample abundance >= 1e-4`):

| Dataset | Prevalence >=10% | >=20% | >=30% | >=50% | >=80% |
|---|---:|---:|---:|---:|---:|
| Saliva32 | 626 | 564 | 501 | 374 | 210 |
| Monkey70 | 816 | 476 | 319 | 156 | 5 |

Prevalence >=50% was chosen because >=80% retained only 5 monkey species, while
>=20% admitted many sparse/transient taxa. The chosen lists were:

- saliva32: 374 candidate species;
- monkey: 156 candidate species;
- union: 530 species;
- GTDB r226 matched: 310 canonical targets;
- 4,138 genomes with <=20 genomes per GTDB species group;
- 301 multi-genome strain DBs (two targets had only one genome).

A sensitivity list with abundance >=0.001% and prevalence >=20% is also saved,
but was not used for the primary DB build.

## DBs built on HKU HPC

Project: `/lustre1/g/aos_shihuang/projects/strain2bscan_species_first_gtdb_20261130`.

| Panel | GTDB species DBs | Genomes | Job | State |
|---|---:|---:|---:|---|
| Method1 strain-cap20, BcgI | 301 built | 4,138 | 4529947 | COMPLETED 00:04:13 |
| Method2 representative-cap1, BcgI | 309 built | 309 | 4529948 | COMPLETED 00:01:16 |

Both used `strain2bscan cluster --enzyme BcgI --similarity 0.95`.

## Profiling results

All runs used batch profiling with BcgI and the native saliva/monkey gates:
minimum 50 species-specific markers, five detected species markers, eight
supporting markers, coverage 0.1, consistency 0.5.

### Saliva32

| Method | Positive samples | Calls | Unique species | Median calls/sample | Wall s/sample | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Method1 cap20 | 32/32 | 3,318 | 186 | 108 | 12.23 s | 310 MiB |
| Method2 representative | 32/32 | 3,115 | 192 | 95 | 11.65 s | 153 MiB |

Overall saliva host discrimination:

| Method | Species R2 | Strain R2 | Species LOO | Strain LOO |
|---|---:|---:|---:|---:|
| Method1 cap20 | 0.7736 | 0.7211 | 0.9688 | 0.9688 |
| Method2 representative | 0.7215 | 0.7215 | 0.9062 | 0.9062 |

### Monkey148

The species list was derived from the available 70-library Fast2bRAD-M table,
but profiling used the full 148-library manifest as the denominator.

| Method | Positive samples | Calls | Unique species | Median calls/sample | Wall s/sample | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Method1 cap20 | 81/148 | 617 | 68 | 1 | 5.94 s | 299 MiB |
| Method2 representative | 64/148 | 927 | 76 | 0 | 6.52 s | 153 MiB |

Among the positive-call samples, host discrimination was:

| Method | Positive N | Species R2 | Strain R2 | Species LOO | Strain LOO |
|---|---:|---:|---:|---:|---:|
| Method1 cap20 | 81 | 0.2012 | 0.1518 | 0.7531 | 0.8025 |
| Method2 representative | 64 | 0.2749 | 0.2749 | 0.6875 | 0.6875 |

## Method2 vs Method1 agreement

Species-set agreement is method agreement, not accuracy against truth.

| Dataset | Median species Jaccard | Mean Jaccard | Median method2 precision vs method1 | Median method2 recall vs method1 |
|---|---:|---:|---:|---:|
| Saliva32 | 0.477 | 0.464 | 0.583 | 0.712 |
| Monkey148 | 0.234 | 0.476 | 1.000 | 0.571 |

## Interpretation

1. Method1 is the appropriate primary real-sample workflow.
2. A single representative genome is sufficient only as a species prefilter. It
   collapses each species to one cluster and is not adequate for strain-level
   biological interpretation.
3. The saliva GTDB Method1 panel has strong host signal, comparable to the
   selected79 sensitivity panel, but produces a much larger feature table.
4. GTDB-only monkey coverage is poor relative to the current study-MAG panel:
   only 81/148 libraries have strain calls versus 113/128 in the original MAG
   panel. Therefore, monkey should use a hybrid GTDB + study-MAG panel rather
   than replacing MAGs with GTDB.

## Next required action

Build the monkey hybrid panel as GTDB species groups plus the 315 study MAGs,
remove MAGs redundant to GTDB at the genome/cluster level, then rerun the full
148 libraries before changing Fig 11.
