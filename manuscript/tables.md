# Strain2bScan; Manuscript tables (simulated head-to-head)

**Table 1. Strain2bScan versus StrainScan on the 15-species simulated benchmark.** Accuracy is the median over completed run-level paired samples (different-cluster mixtures for 14 species; same-cluster mixtures for near-clonal *M. tuberculosis*; k = 2/3/5; depths 0.5–10×); each tool was scored in its own 0.95-similarity cluster space. Memory values are binary (GiB). Cluster-count columns are each tool's own 0.95 partitions of the common species pool. StrainGST F1 uses all 15 species-specific tests in its own 0.90-reference space and is not pooled with the 0.95-space columns. Strain2bScan values are from source commit `6ae760c2f3bd2f39efc0e6aa06c53a84366cb16e`; source table: `strainscan_rerun/current_single_persample.tsv`. Build cost is the cross-platform timing benchmark (Strain2bScan native arm64; StrainScan `linux/amd64` under emulation). *S. enterica* produced no completed StrainScan calls; *K. pneumoniae* was successfully built and profiled in the final cross-platform analysis.

| Species | Paired n | Pool genomes | S2B clusters | SS clusters | S2B P | S2B R | S2B F1 | SS P | SS R | SS F1 | Separate StrainGST F1 (0.90-space)† | S2B build | SS build |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| *A. muciniphila* | 14 | 50 | 24 | 24 | 0.900 | 0.900 | 0.900 | 1.000 | 1.000 | 1.000 | 1.000 | 2.8 s / 0.16 GiB | 17 min / 16 GiB |
| *C. difficile* | 15 | 47 | 27 | 24 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 3.2 s / 0.28 GiB | 30 min / 14 GiB |
| *C. acnes* | 15 | 43 | 8 | 8 | 1.000 | 0.800 | 0.800 | 1.000 | 0.800 | 0.889 | 1.000 | 1.5 s / 0.17 GiB | 11 min / 8 GiB |
| *E. coli* | 15 | 50 | 30 | 27 | 1.000 | 1.000 | 1.000 | 1.000 | 0.800 | 0.889 | 1.000 | 4.3 s / 0.34 GiB | 43 min / 28 GiB |
| *F. nucleatum* | 15 | 25 | 19 | 19 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 0.7 s / 0.10 GiB | 5 min / 8 GiB |
| *K. pneumoniae* | 15 | 47 | 28 | 27 | 0.333 | 0.333 | 0.286 | 1.000 | 0.800 | 0.889 | 1.000 | 5.1 s / 0.40 GiB | DNF (timing run) |
| *L. plantarum* | 15 | 50 | 39 | 39 | 1.000 | 1.000 | 1.000 | 1.000 | 0.800 | 0.889 | 1.000 | 5.0 s / 0.24 GiB | 24 min / 18 GiB |
| *M. tuberculosis* | 15 | 29 | 1 | 1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.6 s / 0.25 GiB | 16 min / 15 GiB |
| *P. dorei* | 10 | 15 | 10 | 10 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 1.0 s / 0.25 GiB | 5 min / 13 GiB |
| *P. gingivalis* | 15 | 43 | 27 | 31 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 2.3 s / 0.15 GiB | 19 min / 11 GiB |
| *P. copri* | 15 | 19 | 19 | 19 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 1.8 s / 0.19 GiB | 8 min / 26 GiB |
| *S. enterica* | 0 | 45 | 19 | 12 | n/a | -- | n/a | -- | n/a | -- | 1.000 | 4.2 s / 0.37 GiB | 34 min / 16 GiB |
| *S. aureus* | 15 | 48 | 13 | 12 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 1.7 s / 0.17 GiB | 17 min / 12 GiB |
| *S. epidermidis* | 15 | 50 | 9 | 9 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 0.800 | 1.6 s / 0.14 GiB | 15 min / 8 GiB |
| *S. pneumoniae* | 15 | 50 | 38 | 38 | 1.000 | 1.000 | 1.000 | 1.000 | 0.667 | 0.800 | 1.000 | 1.5 s / 0.16 GiB | 11 min / 11 GiB |

**Median across 14 species with completed paired runs:** Strain2bScan P 1.000 / R 1.000 / F1 1.000; StrainScan P 1.000 / R 0.667 / F1 0.800. **Mean across the same 14 species:** Strain2bScan P 0.945 / R 0.931 / F1 0.928; StrainScan P 1.000 / R 0.753 / F1 0.854. Medians and means disagree because one species, *K. pneumoniae*, reaches only F1 0.286 for Strain2bScan against 0.889 for StrainScan; across the remaining 13 completed species both tools have median F1 1.000. The species median is therefore a statement about typical behaviour and the mean a statement about average behaviour, and both are reported. Mean paired differences and 95% intervals are in `strainscan_rerun/current_uncertainty_summary.tsv`.
**Table 2. Accuracy and same-container per-sample cost by sequencing depth (single-species medians).** Accuracy uses final Strain2bScan and StrainScan on the 204 completed paired runs from `strainscan_rerun/current_single_by_depth.tsv`; StrainGST accuracy uses its separate 0.90-reference space from `strainge_rerun/simulation_single_by_depth.tsv` and is not pooled. Cost is the median of the same-container subset in `sim_headtohead_profile_sameenv.tsv`; both tools ran as linux/amd64 containers; RSS is in binary MiB. Cost n is reported separately from accuracy n.

| Depth (×) | Accuracy n | S2B P/R/F1 | StrainScan P/R/F1 | StrainGST P/R/F1† | Cost n | S2B time / RSS | StrainScan time / RSS |
|--:|--:|:--:|:--:|:--:|--:|:--:|:--:|
| 0.5 | 40 | 1.000/0.600/0.708 | 1.000/0.667/0.800 | 1.000/1.000/1.000 | 37 | 0.160 s / 21.1 MiB | 5.300 s / 830.9 MiB |
| 1 | 41 | 1.000/1.000/1.000 | 1.000/1.000/1.000 | 1.000/1.000/1.000 | 38 | 0.240 s / 29.9 MiB | 3.475 s / 830.8 MiB |
| 3 | 41 | 1.000/1.000/1.000 | 1.000/0.600/0.750 | 1.000/1.000/1.000 | 38 | 0.560 s / 60.0 MiB | 4.165 s / 830.9 MiB |
| 5 | 41 | 1.000/1.000/1.000 | 1.000/0.667/0.800 | 1.000/1.000/1.000 | 38 | 0.890 s / 90.8 MiB | 4.790 s / 830.9 MiB |
| 10 | 41 | 1.000/1.000/1.000 | 1.000/1.000/1.000 | 1.000/1.000/1.000 | 38 | 1.655 s / 160.7 MiB | 6.915 s / 831.8 MiB |

Strain2bScan reached median recall 1.0 from 1× onward; StrainScan was non-monotonic and did not exceed 0.800 median F1 at 0.5× or intermediate depths. The depth table aggregates heterogeneous strain mixtures and is not a causal depth-onset estimate.
**Table 3. Multi-species community accuracy and profiling cost.** Accuracy is the mean of four samples per depth. Strain2bScan and StrainScan use 0.95-cluster spaces from `strainscan_rerun/current_multi_by_depth.tsv` and `strainscan_rerun/multi_by_depth.tsv`; StrainGST uses its separate 0.90-reference space from `strainge_rerun/simulation_multi_by_depth.tsv`. Costs are medians from the timing tables (`sim_headtohead_multi.tsv` and `strainge_rerun/simulation_run_efficiency.tsv`) and are not pooled with accuracy. Strain2bScan profiles each community in one digest-once pass; StrainScan and StrainGST costs are medians of per-sample totals across species searches.

| Community depth | S2B P/R/F1 | StrainScan P/R/F1 | StrainGST P/R/F1† | S2B time / RSS | StrainScan time / RSS | StrainGST time / RSS |
|---|:--:|:--:|:--:|:--:|:--:|:--:|
| low | 0.748/0.667/0.699 | 0.938/0.702/0.798 | 0.918/1.000/0.944 | 0.96 s / 311 MiB | 100.4 s / 1112 MiB | 163.8 s / 2.72 GiB |
| med | 0.838/0.838/0.837 | 0.954/0.903/0.927 | 0.901/1.000/0.934 | 4.33 s / 670 MiB | 228.2 s / 1696 MiB | 237.0 s / 7.35 GiB |
| high | 0.806/0.806/0.806 | 0.972/0.958/0.965 | 0.908/1.000/0.951 | 8.70 s / 1119 MiB | 397.9 s / 2028 MiB | 350.0 s / 9.97 GiB |

Of 180 species-by-community opportunities (15 databases × 12 samples), 158 StrainScan final reports were generated; absent reports were treated as no detection. The per-sample coverage audit is in `strainscan_rerun/multi_persample.tsv`.
**Table 4. StrainGST (StrainGE 1.3.9) accuracy and efficiency.** Simulations are the matched
`_rep1_` subset and all 12 multi-species communities. Mocks are the primary WMS replicate used in
Figure 9; MSA-1002 is the 99%-host sample. Accuracy is in StrainGE's 0.90-reference space; mock calls
use abundance >= 1e-4. Wall time is one sample k-merization plus all per-species StrainGST searches; RSS
is the maximum across those stages (binary GiB). StrainGR was not run.

| Dataset | n | Precision | Recall | F1 | Median wall time/sample (s) | Median peak RSS/sample (GiB) |
|---|--:|--:|--:|--:|--:|--:|
| Simulated single-species | 225 | 1.000 | 1.000 | 1.000 | 18.66 | 1.21 |
| Simulated multi-species | 12 | 0.901 | 1.000 | 0.941 | 236.98 | 7.35 |
| MSA-1002, 99% host | 1 | 0.700 | 0.700 | 0.700 | 1007.22 | 13.44 |
| MSA-1003 | 1 | 0.464 | 0.650 | 0.542 | 2158.75 | 20.05 |
| MSA-1005 | 1 | 0.333 | 0.833 | 0.476 | 1784.50 | 18.72 |
| MSA-1007 | 1 | 0.429 | 1.000 | 0.600 | 1555.76 | 16.48 |
**Table 5. Public real-metagenome application subsets profiled with Strain2bScan.** These were
informative application subsets rather than complete cohort analyses. The generic panel was the legacy
20-species MSA database; calls used all-enzyme mode with `--min-species-markers 20
--min-species-detect 2 --min-support 2 --min-coverage 0.01 --min-abundance 0`.

| Project | Design and selected libraries | Calls | Observation |
|---|---|--:|---|
| PRJNA288562 | Pregnancy subject T23; saliva, vaginal swab and distal gut at GD84 and GD273 (6 WGS libraries) | 34 calls in 5/6 libraries | Saliva was cluster-rich; four *Neisseria* and four *Schaalia* clusters were shared across timepoints. Gut *B. adolescentis* C4 persisted, whereas three other *Bifidobacterium* clusters and three *E. coli* clusters were GD84-only. |
| PRJNA1517970 | Preterm-birth vaginal/meconium subset plus extraction blank (7 WGS libraries) | 0 calls with the MSA panel; 0 calls with a 13-species body-site panel | The blank had 340 distinct markers, and selected libraries had 7,394–86,980. At a one-marker diagnostic gate, one meconium library showed only three *C. acnes* markers, supporting specificity while also indicating incomplete niche coverage. |
| PRJNA1191223 | Preterm infant P08 stool at W1, W2 and W3 (3 WGS libraries) | 9 generic-panel calls | Generic panel showed weekly turnover: one *S. aureus* cluster (W1), two *E. coli* clusters (W2), and six *E. faecalis* clusters (W3). |
| PRJNA1191225 | Six preterm-infant isolate WGS read sets used for cohort-panel validation | 6/6 expected self-calls | The cohort-specific panel recovered all expected *E. coli* clusters or Bifidobacterium species units. |
**Table 6. Isolate assemblies and cohort-specific panel validation.** Isolates were assembled with
SPAdes `--isolate`. *E. coli* assemblies were clustered at 0.95 similarity; each Bifidobacterium
species was built as a single-genome database. All isolate read sets recovered the expected panel unit.

| Isolate | Species | Contigs | Assembly (Mb) | N50 (kb) | Panel unit | Panel markers | Self-call |
|---|---|--:|--:|--:|---|--:|:--:|
| LHCA45 | *Escherichia coli* | 185 | 4.96 | 240.0 | C0 | 7,786 unique | ✓ |
| LHCA56 | *Escherichia coli* | 448 | 5.15 | 222.6 | C1 | 5,466 unique | ✓ |
| LHCA72 | *Escherichia coli* | 457 | 5.04 | 159.2 | C2 | 5,665 unique | ✓ |
| LHCA43 | *Bifidobacterium longum* | 164 | 2.36 | 55.6 | LHCA43 | 18,426 | ✓ |
| LHCA81 | *Bifidobacterium breve* | 90 | 2.39 | 228.3 | LHCA81 | 19,214 | ✓ |
| LHCA82 | *Bifidobacterium bifidum* | 180 | 2.30 | 75.6 | LHCA82 | 17,985 | ✓ |
**Table 7. P08 weekly stool profiling with the cohort-specific isolate panel.** Breadth is database
coverage; abundance is within-species abundance in Strain2bScan output.

| Week | Species | Panel unit | Breadth | Depth (×) | Abundance | Fraction of sample |
|--:|---|---|--:|--:|--:|--:|
| W1 | *Bifidobacterium bifidum* | LHCA82 | 0.764 | 236.7 | 1.000 | 0.6456 |
| W2 | *Bifidobacterium bifidum* | LHCA82 | 0.773 | 213.9 | 1.000 | 0.5834 |
| W2 | *Escherichia coli* | C0\|C1\|C2 | 0.026 | 0.029 | 1.000 | 0.000140 |
| W3 | *Bifidobacterium bifidum* | LHCA82 | 0.792 | 238.2 | 1.000 | 0.6099 |

The generic MSA panel detected the W2 *E. coli* signal as two low-abundance generic clusters
(fraction 6.1 × 10⁻⁵ and 5.7 × 10⁻⁵) but did not contain the persistent *B. bifidum* LHCA82 unit. This
contrast illustrates why body-site- or cohort-specific panels are needed for biological interpretation.
**Table 8. Leave-one-isolate-out behaviour for the three *Escherichia coli* panel isolates.** For each test, the
held-out isolate was absent from the database. Reads were profiled against a panel containing the other
two *E. coli* assemblies and the three Bifidobacterium species controls.

| Held-out isolate | *E. coli* genomes in panel | Observed *E. coli* unit | Breadth | Depth (×) | Fraction of sample | Interpretation |
|---|--:|---|--:|--:|--:|---|
| LHCA45 | 2 | C0\|C1 | 0.799 | 7.87 | 0.612 | Reads from the absent isolate were assigned to merged relatives rather than creating a false third cluster. |
| LHCA56 | 2 | C0\|C1 | 0.911 | 10.55 | 0.649 | Same conspecific-assignment behaviour. |
| LHCA72 | 2 | C0\|C1 | 0.891 | 7.25 | 0.729 | Same conspecific-assignment behaviour. |

This test shows that closed panels can misattribute a truly absent conspecific strain to near relatives.
It therefore supports the paper's conservative treatment of the low-coverage W2 *E. coli* signal as an
unresolved `C0|C1|C2` unit rather than assigning it to one isolate.
**Table 9. Comparator and assay scope.** This table distinguishes tools executed in the benchmark from
related tools discussed for context. It is a scope statement, not a performance comparison. Native 2bRAD
denotes BcgI-derived experimental libraries; shotgun denotes conventional WMS reads, which Strain2bScan
can also process after in-silico digestion.

| Tool | Executed here | Input scope | Typical resolution | Scope and role |
|---|:--:|---|---|---|
| Strain2bScan | Yes | Native BcgI 2bRAD reads and in-silico-digested shotgun reads | Strain clusters | Method under test; one marker framework supports both reduced-representation and shotgun input. |
| StrainScan v1.0.14 | Yes | Shotgun reads against per-species reference databases | Strain clusters | Direct reference-guided comparator on shotgun reads (Fig 7, Fig 9, Supplementary Fig S5; Tables 1, 4 and 9). |
| inStrain v1.9.1 (mocks) and v1.11.0 (simulations) | Yes | Shotgun reads aligned to dereplicated mock references or full species simulation pools | Strain, SNV and genome coverage | Direct read-level shotgun comparator (Fig 7, Fig 9, Fig S6; simulation outputs in `instrain_sim225/`). |
| StrainGE / StrainGST / StrainGR | StrainGST only | Shotgun WMS reads against StrainGE 0.90-reference databases; native BcgI 2bRAD is not documented input | Strain level, reference guided | StrainGST completed 225 single-species simulations, 12 multi-species communities and four ATCC WMS mocks (Tables 1, 4 and 9); StrainGR was not run. |
| 2bRAD-M / Fast2bRAD-M | No | Native BcgI 2bRAD reads | Mainly species | Same restriction-assay family; provides the species-level upstream context for Strain2bScan. |
| sylph | No | Shotgun sketches | Mainly species and ANI | Context for rapid species-level profiling; not a strain-resolved benchmark here. |
| StrainPhlAn | No | Shotgun marker genes | Strain types | Context for marker-gene strain profiling; not evaluated here. |
| ZipStrain | No | Mapped shotgun reads; per-position nucleotide-frequency profiles | Genome-wide SNV resolution, gene-level comparisons, identity-by-state | Mapping-based population-comparison engine. Its headline speed-up (over 500-fold) is measured against inStrain and depends on mode: 2.8-fold for standard single-genome comparison, 664-fold for GPU matrix mode and 10-fold for all-genomes comparison at 100 samples. Its throughput figures describe pairwise comparison, not per-species marker search. Native BcgI 2bRAD input is not documented. Context only (Discussion). |
**Table S1. ATCC strain identifiers represented in the four DNA mock communities.** Each row maps the species-level colour key used in mock figures to the ATCC strain/reference genome and its 0.95-cluster representative. For MSA-1003, only staggered taxonomic abundance was provided; sequence abundance is therefore not shown.

| Mock | Species | ATCC strain/reference | Truth abundance | 0.95 cluster |
|---|---|---|--:|---|
| MSA1002 | *Acinetobacter baumannii* | ATCC Acinetobacter baumannii ATCC 17978 | 0.06079 | C0 |
| MSA1002 | *Bacillus pacificus* | ATCC Bacillus pacificus ATCC 10987 | 0.08117 | C12 |
| MSA1002 | *Bifidobacterium adolescentis* | ATCC Bifidobacterium adolescentis ATCC 15703 | 0.03116 | C18 |
| MSA1002 | *Cereibacter sphaeroides* | ATCC Cereibacter sphaeroides ATCC 17029 | 0.06694 | C24 |
| MSA1002 | *Clostridium beijerinckii* | ATCC Clostridium beijerinckii ATCC 35702 | 0.0896 | C28 |
| MSA1002 | *Cutibacterium acnes* | ATCC Cutibacterium acnes ATCC 11828 | 0.03725 | C35 |
| MSA1002 | *Deinococcus radiodurans* | ATCC Deinococcus radiodurans ATCC BAA 816 | 0.04892 | C40 |
| MSA1002 | *Enterococcus faecalis* | ATCC Enterococcus faecalis ATCC 47077 | 0.04084 | C41 |
| MSA1002 | *Escherichia coli* | ATCC Escherichia coli ATCC 700926 | 0.06924 | C47 |
| MSA1002 | *Helicobacter pylori* | ATCC Helicobacter pylori ATCC 700392 | 0.02487 | C56 |
| MSA1002 | *Lactobacillus gasseri* | ATCC Lactobacillus gasseri ATCC 33323 | 0.02765 | C58 |
| MSA1002 | *Neisseria meningitidis* | ATCC Neisseria meningitidis ATCC BAA 335 | 0.03347 | C78 |
| MSA1002 | *Phocaeicola vulgatus* | ATCC Phocaeicola vulgatus ATCC 8482 | 0.077 | C84 |
| MSA1002 | *Porphyromonas gingivalis* | ATCC Porphyromonas gingivalis ATCC 33277 | 0.03579 | C90 |
| MSA1002 | *Pseudomonas paraeruginosa* | ATCC Pseudomonas paraeruginosa ATCC 9027 | 0.09507 | C100 |
| MSA1002 | *Schaalia odontolytica* | ATCC Schaalia odontolytica ATCC 17982 | 0.0357 | C105 |
| MSA1002 | *Staphylococcus aureus* | ATCC Staphylococcus aureus ATCC BAA 1556 | 0.0436 | C110 |
| MSA1002 | *Staphylococcus epidermidis* | ATCC Staphylococcus epidermidis ATCC 12228 | 0.03842 | C115 |
| MSA1002 | *Streptococcus agalactiae* | ATCC Streptococcus agalactiae ATCC BAA 611 | 0.03221 | C121 |
| MSA1002 | *Streptococcus mutans* | ATCC Streptococcus mutans ATCC 700610 | 0.0303 | C129 |
| MSA1003 | *Acinetobacter baumannii* | ATCC Acinetobacter baumannii ATCC 17978 | n/a | C0 |
| MSA1003 | *Bacillus pacificus* | ATCC Bacillus pacificus ATCC 10987 | n/a | C12 |
| MSA1003 | *Bifidobacterium adolescentis* | ATCC Bifidobacterium adolescentis ATCC 15703 | n/a | C18 |
| MSA1003 | *Cereibacter sphaeroides* | ATCC Cereibacter sphaeroides ATCC 17029 | n/a | C24 |
| MSA1003 | *Clostridium beijerinckii* | ATCC Clostridium beijerinckii ATCC 35702 | n/a | C28 |
| MSA1003 | *Cutibacterium acnes* | ATCC Cutibacterium acnes ATCC 11828 | n/a | C35 |
| MSA1003 | *Deinococcus radiodurans* | ATCC Deinococcus radiodurans ATCC BAA 816 | n/a | C40 |
| MSA1003 | *Enterococcus faecalis* | ATCC Enterococcus faecalis ATCC 47077 | n/a | C41 |
| MSA1003 | *Escherichia coli* | ATCC Escherichia coli ATCC 700926 | n/a | C47 |
| MSA1003 | *Helicobacter pylori* | ATCC Helicobacter pylori ATCC 700392 | n/a | C56 |
| MSA1003 | *Lactobacillus gasseri* | ATCC Lactobacillus gasseri ATCC 33323 | n/a | C58 |
| MSA1003 | *Neisseria meningitidis* | ATCC Neisseria meningitidis ATCC BAA 335 | n/a | C78 |
| MSA1003 | *Phocaeicola vulgatus* | ATCC Phocaeicola vulgatus ATCC 8482 | n/a | C84 |
| MSA1003 | *Porphyromonas gingivalis* | ATCC Porphyromonas gingivalis ATCC 33277 | n/a | C90 |
| MSA1003 | *Pseudomonas paraeruginosa* | ATCC Pseudomonas paraeruginosa ATCC 9027 | n/a | C100 |
| MSA1003 | *Schaalia odontolytica* | ATCC Schaalia odontolytica ATCC 17982 | n/a | C105 |
| MSA1003 | *Staphylococcus aureus* | ATCC Staphylococcus aureus ATCC BAA 1556 | n/a | C110 |
| MSA1003 | *Staphylococcus epidermidis* | ATCC Staphylococcus epidermidis ATCC 12228 | n/a | C115 |
| MSA1003 | *Streptococcus agalactiae* | ATCC Streptococcus agalactiae ATCC BAA 611 | n/a | C121 |
| MSA1003 | *Streptococcus mutans* | ATCC Streptococcus mutans ATCC 700610 | n/a | C129 |
| MSA1005 | *Acinetobacter johnsonii* | ATCC Acinetobacter johnsonii ATCC 17909 | 0.227 | C6 |
| MSA1005 | *Corynebacterium striatum* | ATCC Corynebacterium striatum ATCC 6940 | 0.1841 | C29 |
| MSA1005 | *Cutibacterium acnes* | ATCC Cutibacterium acnes ATCC 11828 | 0.1564 | C35 |
| MSA1005 | *Micrococcus luteus* | ATCC Micrococcus luteus ATCC 4698 | 0.1541 | C72 |
| MSA1005 | *Staphylococcus epidermidis* | ATCC Staphylococcus epidermidis ATCC 12228 | 0.1613 | C115 |
| MSA1005 | *Streptococcus mitis* | ATCC Streptococcus mitis ATCC 49456 | 0.117 | C127 |
| MSA1007 | *Gardnerella vaginalis* | ATCC Gardnerella vaginalis ATCC 14019 | 0.1576 | C50 |
| MSA1007 | *Lactobacillus gasseri* | ATCC Lactobacillus gasseri ATCC 33323 | 0.1753 | C58 |
| MSA1007 | *Lactobacillus jensenii* | ATCC Lactobacillus jensenii ATCC 25258 | 0.1577 | C64 |
| MSA1007 | *Metamycoplasma hominis* | ATCC Metamycoplasma hominis ATCC 23114 | 0.0633 | C68 |
| MSA1007 | *Prevotella bivia* | ATCC Prevotella bivia ATCC 29303 | 0.242 | C96 |
| MSA1007 | *Streptococcus agalactiae* | ATCC Streptococcus agalactiae ATCC BAA 611 | 0.2042 | C121 |

The source table also contains representative-genome accessions and taxonomic abundance.

**Table S2. Species-first GTDB r226 real-sample panels and hybrid rhesus recovery.**
The saliva panel was selected from Fast2bRAD-M abundances (≥0.01% in ≥50% samples)
and capped at 20 GTDB genomes per species group. The rhesus hybrid panel combined
the 18 study-MAG species with GTDB r226 representatives and reclustered all genomes
at 0.95 BcgI-Jaccard.

| Dataset | Candidate species | GTDB-matched species | Genomes | Final DBs/clusters | Positive libraries |
|---|--:|--:|--:|--:|--:|
| Saliva32 Method1 cap20 | 374 | 310 | 4,138 | 301 species DBs; 894 called strain features | 32/32 |
| Rhesus monkey hybrid | 18 | 12 direct GTDB matches plus all 18 MAG species | 479 before clustering | 18 species DBs; 150 clusters | 72/128 GI libraries |

**Table S3. Strain-sharing groups in the 32-sample saliva time-course.** Rates are pairwise and were
calculated only over species with calls in both samples. Dominant-cluster sharing is the primary
StrainPhlAn-compatible metric; any-cluster sharing is the coexistence-aware secondary metric.

| Comparison | Pairs | Mean any-cluster rate | Mean dominant-cluster rate | Pooled any-cluster rate |
|---|--:|--:|--:|--:|
| Same subject, between timepoints | 48 | 0.801 | 0.538 | 0.800 |
| Different subject, same timepoint | 112 | 0.574 | 0.216 | 0.578 |
| Different subject, different timepoints | 336 | 0.566 | 0.218 | 0.567 |

**Table S4. Exploratory native BcgI 2bRAD-M oral-library profiling.** Four libraries from the
PRJNA1131785 exploratory oral cohort were profiled against the same 19-species panel used for the saliva
analysis. No case/control labels were available in public metadata. Values are from
`clinical_exploratory.tsv`.

| Sample | Distinct markers | Species resolved | Strain calls | Runtime (s) | Top species |
|---|--:|--:|--:|--:|---|
| S_0313206 | 271,322 | 15 | 115 | 2.3 | *Neisseria subflava*; *Haemophilus parainfluenzae*; *Actinomyces odontolyticus* |
| S_1413231 | 288,019 | 17 | 129 | 1.8 | *Neisseria subflava*; *Streptococcus mitis*; *Actinomyces odontolyticus* |
| S_8123213 | 370,379 | 16 | 149 | 2.0 | *Actinomyces odontolyticus*; *Neisseria subflava*; *Haemophilus parainfluenzae* |
| S_8221232 | 488,180 | 17 | 158 | 1.8 | *Actinomyces odontolyticus*; *Neisseria subflava*; *Rothia mucilaginosa* |

**Table S5. Saliva host discrimination with expanded GTDB and HOMD reference panels.** This controlled reference-scope sensitivity analysis is separate from the primary Figure 4 run. The same
32 native BcgI saliva libraries were profiled against the current 19-species oral panel, GTDB
species databases matched to a saliva prevalence-selected 79-species list, and HOMD/HROM species-cluster
databases. "Current oral panel" therefore denotes the original 19-species oral panel (18 species
detected; 125 strain features), not GTDB or HOMD. The primary Figure 4 panel is the separate
species-first GTDB r226 Method1 cap20 panel defined in Supplementary Table S2 (374 candidate saliva
species, 310 matched GTDB targets, 4,138 genomes capped at 20 per species). PERMANOVA R² uses
Bray–Curtis distances and subject as the grouping factor; LOO is leave-one-timepoint-out
1-nearest-neighbour host classification.

| Panel | Level | Features | PERMANOVA R² | p value | LOO accuracy |
|---|---|--:|--:|--:|--:|
| Current oral panel | Species | 18 | 0.7553 | 0.0002 | 0.7813 |
| Current oral panel | Strain/cluster | 125 | 0.7567 | 0.0002 | 0.9688 |
| GTDB selected79 | Species | 76 | 0.7818 | 0.0002 | 0.9688 |
| GTDB selected79 | Strain/cluster | 293 | 0.7675 | 0.0002 | 1.0000 |
| HOMD selected79 | Species | 62 | 0.7000 | 0.0002 | 0.8125 |
| HOMD selected79 | Strain/cluster | 618 | 0.6837 | 0.0002 | 1.0000 |

**Table S6. Selected Prevotella and Rothia strain profiles in the reference-scope comparison.**
Only species with >= 10 present samples and >= 2 clusters are shown. R² is within-species
strain-profile association with host identity; q is BH correction within each panel.

| Panel | Species | Present samples | Clusters | R² | p | q |
|---|---|--:|--:|--:|--:|--:|
| Current oral | *Prevotella melaninogenica* | 31 | 10 | 0.4640 | 0.0004 | 0.0005 |
| Current oral | *Rothia dentocariosa* | 17 | 6 | 0.6316 | 0.0002 | 0.0003 |
| Current oral | *Rothia mucilaginosa* | 11 | 3 | 0.8521 | 0.0002 | 0.0003 |
| HOMD | Rothia mucilaginosa cluster HROM_0004 | 10 | 7 | 0.5018 | 0.0024 | 0.0029 |
| HOMD | *Rothia aeria* cluster HROM_0198 | 15 | 4 | 0.6187 | 0.0002 | 0.0003 |
| HOMD | *Prevotella melaninogenica* cluster HROM_0976 | 25 | 21 | 0.6801 | 0.0002 | 0.0003 |
| HOMD | *Prevotella nigrescens* cluster HROM_0997 | 21 | 13 | 0.4605 | 0.0002 | 0.0003 |
| HOMD | *Prevotella intermedia* cluster HROM_1000 | 14 | 6 | 0.6824 | 0.0002 | 0.0003 |
| HOMD | *Prevotella nanceiensis* cluster HROM_1004 | 29 | 11 | 0.5409 | 0.0002 | 0.0003 |
| HOMD | *Prevotella baroniae* cluster HROM_1017 | 30 | 10 | 0.5354 | 0.0002 | 0.0003 |
| HOMD | *Prevotella oris* cluster HROM_1026 | 28 | 50 | 0.4531 | 0.0002 | 0.0003 |
| HOMD | *Prevotella pleuritidis* cluster HROM_1032 | 22 | 7 | 0.5246 | 0.0002 | 0.0003 |
| HOMD | *Prevotella loescheii* cluster HROM_1160 | 24 | 15 | 0.4742 | 0.0002 | 0.0003 |
| GTDB | *Prevotella baroniae* | 31 | 8 | 0.4061 | 0.0134 | 0.0143 |
| GTDB | *Prevotella intermedia* | 13 | 5 | 0.9197 | 0.0002 | 0.0003 |
| GTDB | *Prevotella koreensis* | 32 | 6 | 0.6605 | 0.0002 | 0.0003 |
| GTDB | *Prevotella loescheii* | 20 | 8 | 0.7001 | 0.0002 | 0.0003 |
| GTDB | *Prevotella melaninogenica* | 12 | 11 | 0.2994 | 0.1114 | 0.1114 |
| GTDB | *Rothia aeria* | 21 | 6 | 0.7221 | 0.0002 | 0.0003 |
| GTDB | *Rothia dentocariosa* | 14 | 9 | 0.7292 | 0.0002 | 0.0003 |

**Table S7. Composition of the 2,025-sample single-species simulation pool.** Each species contained 2, 3
or 5 co-present truth strains from the same or different 0.95 clusters at five per-strain depths and five
replicates. Cells show sample counts. *M. tuberculosis* contributed only same-cluster 2-, 3- and 5-strain samples; *P. copri* contributed only different-cluster 2-, 3- and 5-strain samples. Cluster coverage reductions made five species deviate from 150 samples.

| Species | Design | Truth strains | 0.5× | 1× | 3× | 5× | 10× | Total |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| *Akkermansia muciniphila* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Clostridioides difficile* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Cutibacterium acnes* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Escherichia coli* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Fusobacterium nucleatum* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Klebsiella pneumoniae* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Lactiplantibacillus plantarum* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 125 |
| *Mycobacterium tuberculosis* | same only | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 75 |
| *Phocaeicola dorei* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 125 |
| *Porphyromonas gingivalis* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Prevotella copri* | different only | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 75 |
| *Salmonella enterica* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Staphylococcus aureus* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Staphylococcus epidermidis* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 150 |
| *Streptococcus pneumoniae* | same/different | 2/3/5 | 5 each | 5 each | 5 each | 5 each | 5 each | 125 |
| **Total** |  |  | **405** | **405** | **405** | **405** | **405** | **2,025** |

**Table S8. Mean species-level accuracy in the 2,025-sample single-species simulation pool.** Values are means over all samples for each species and correspond to Figure 5A.

| Species | n | Mean precision | Mean recall | Mean F1 |
|---|--:|--:|--:|--:|--:|
| Akkermansia muciniphila | 150 | 0.887 | 0.855 | 0.867 |
| Clostridioides difficile | 150 | 0.942 | 0.913 | 0.922 |
| Cutibacterium acnes | 150 | 0.859 | 0.781 | 0.809 |
| Escherichia coli | 150 | 0.984 | 0.937 | 0.953 |
| Fusobacterium nucleatum | 150 | 0.998 | 0.953 | 0.969 |
| Klebsiella pneumoniae | 150 | 0.544 | 0.506 | 0.519 |
| Lactiplantibacillus plantarum | 125 | 0.969 | 0.917 | 0.934 |
| Mycobacterium tuberculosis | 75 | 1.000 | 1.000 | 1.000 |
| Phocaeicola dorei | 125 | 0.993 | 0.943 | 0.962 |
| Porphyromonas gingivalis | 150 | 0.834 | 0.800 | 0.811 |
| Prevotella copri | 75 | 0.976 | 0.902 | 0.929 |
| Salmonella enterica | 150 | 0.753 | 0.708 | 0.725 |
| Staphylococcus aureus | 150 | 0.790 | 0.754 | 0.767 |
| Staphylococcus epidermidis | 150 | 0.978 | 0.938 | 0.953 |
| Streptococcus pneumoniae | 125 | 0.984 | 0.934 | 0.952 |

**Table S9. Accuracy across per-strain depth in the 2,025-sample single-species simulation pool.** Values are means over all samples at each depth and correspond to Figure 5B.

| Per-strain depth | n | Mean precision | Mean recall | Mean F1 |
|---|--:|--:|--:|--:|--:|
| 0.5× | 405 | 0.884 | 0.729 | 0.786 |
| 1× | 405 | 0.891 | 0.850 | 0.865 |
| 3× | 405 | 0.890 | 0.880 | 0.883 |
| 5× | 405 | 0.891 | 0.885 | 0.886 |
| 10× | 405 | 0.893 | 0.886 | 0.888 |


**Table S10. Failure-aware sensitivity for all 225 matched single-species entries.** Absent StrainScan final reports were retained and scored as zero detection. Failure-as-absence assigns zero recall to absent reports and uses a species-cluster bootstrap; precision and F1 are not assigned to no-report failures.

| Analysis | n | No-calls | Mean recall difference (95% CI) | Mean F1 difference (95% CI) | No-call rate |
|---|--:|--:|:--:|:--:|--:|
| Completed pairs | 204 | 0 | +0.063 (−0.037 to 0.133) | +0.005 (−0.091 to 0.069) | 0% |
| Failure as absence | 225 | 21 | +0.127 (0.007 to 0.248) | n/a | 9.33% |

**Table S11. Matched comparison of the historical NCBI-derived and GTDB r226 simulation panels.**
GTDB simulations used up to 50 representative genomes per canonical species, balanced across GTDB
letter-suffixed species groups, and the recommended 14-enzyme marker space. Pairing is by identical
species/strategy/strain-count/replicate/depth design label, not by identical truth genomes. CIs are
percentile bootstrap intervals for paired mean differences (10,000 resamples, seed 42).

| Metric | Matched runs | GTDB mean | Historical mean | Mean difference | 95% CI |
|---|--:|--:|--:|--:|--:|
| Precision | 1,900 | 0.9596 | 0.9584 | +0.0011 | −0.0100 to 0.0127 |
| Recall | 1,900 | 0.9479 | 0.8503 | +0.0976 | 0.0873 to 0.1081 |
| F1 | 1,900 | 0.9401 | 0.8874 | +0.0526 | 0.0424 to 0.0630 |

**Table S12. Gate-matched full-depth saliva comparison across all 32 PRJNA1131785 pairs.** WMS and native BcgI 2bRAD libraries were profiled with the original oral panel (19 species), species gate (20 panel-specific markers and two detected markers), support threshold (two markers) and coverage threshold (0.01). Cluster calls were matched by species and cluster label. Differences in sequencing depth, read layout and representation prevent interpretation as accuracy validation.

| Sample | WMS calls | Native calls | Shared | WMS-only | Native-only | WMS species |
|---|--:|--:|--:|--:|--:|--:|
| S11-1 | 89 | 36 | 24 | 65 | 12 | 16 |
| S11-11 | 77 | 52 | 22 | 55 | 30 | 19 |
| S11-12 | 83 | 71 | 26 | 57 | 45 | 15 |
| S11-14 | 136 | 25 | 10 | 126 | 15 | 18 |
| S11-2 | 73 | 56 | 12 | 61 | 44 | 16 |
| S11-6 | 72 | 35 | 14 | 58 | 21 | 16 |
| S11-7 | 104 | 18 | 7 | 97 | 11 | 18 |
| S11-9 | 39 | 23 | 13 | 26 | 10 | 11 |
| S13-1 | 82 | 53 | 17 | 65 | 36 | 17 |
| S13-11 | 85 | 52 | 10 | 75 | 42 | 14 |
| S13-12 | 49 | 61 | 17 | 32 | 44 | 13 |
| S13-14 | 105 | 22 | 5 | 100 | 17 | 17 |
| S13-2 | 84 | 56 | 16 | 68 | 40 | 14 |
| S13-6 | 82 | 30 | 14 | 68 | 16 | 17 |
| S13-7 | 114 | 33 | 17 | 97 | 16 | 18 |
| S13-9 | 78 | 20 | 9 | 69 | 11 | 17 |
| S17-1 | 83 | 35 | 19 | 64 | 16 | 17 |
| S17-11 | 71 | 67 | 15 | 56 | 52 | 13 |
| S17-12 | 63 | 37 | 21 | 42 | 16 | 16 |
| S17-14 | 121 | 25 | 7 | 114 | 18 | 18 |
| S17-2 | 56 | 67 | 18 | 38 | 49 | 15 |
| S17-6 | 63 | 25 | 12 | 51 | 13 | 17 |
| S17-7 | 80 | 27 | 18 | 62 | 9 | 15 |
| S17-9 | 47 | 25 | 16 | 31 | 9 | 15 |
| S9-1 | 81 | 59 | 22 | 59 | 37 | 18 |
| S9-11 | 70 | 71 | 20 | 50 | 51 | 15 |
| S9-12 | 45 | 103 | 27 | 18 | 76 | 10 |
| S9-14 | 109 | 23 | 6 | 103 | 17 | 17 |
| S9-2 | 55 | 65 | 16 | 39 | 49 | 15 |
| S9-6 | 38 | 27 | 20 | 18 | 7 | 12 |
| S9-7 | 116 | 52 | 15 | 101 | 37 | 17 |
| S9-9 | 37 | 17 | 10 | 27 | 7 | 11 |

**Table S13. WMS saliva profiling with a complete-genome GTDB r226 selected79 panel.**
All 32 WMS libraries were profiled with 14-enzyme GTDB species databases. PERMANOVA and LOO
metrics match Table S14; the native GTDB rows are repeated for the controlled modality contrast.

| Data/reference | Level | Libraries | Features | R² | p value | LOO accuracy |
|---|---|--:|--:|--:|--:|--:|
| Native BcgI / GTDB selected79 | Species | 32 | 76 | 0.7818 | 0.0002 | 0.9688 |
| Native BcgI / GTDB selected79 | Strain/cluster | 32 | 293 | 0.7675 | 0.0002 | 1.0000 |
| WMS recommended / GTDB selected79 full genomes | Species | 32 | 123 | 0.0699 | 0.8636 | 0.0000 |
| WMS recommended / GTDB selected79 full genomes | Strain/cluster | 32 | 589 | 0.0483 | 0.9996 | 0.0000 |

**Table S14. Public-run manifest and exploratory profiling outcomes.** SRA spots, bases and instrument metadata were retrieved from NCBI on 2026-10-11. Marker and call counts are from the generic MSA screen; body-site-panel calls are shown for PRJNA1517970. P08 run-to-week mapping follows SRA submitter titles.

| Run | Project | Role/site | SRA spots | SRA bases | MSA markers | MSA strain calls | Body-site calls |
|---|---|---|--:|--:|--:|--:|--:|
| SRR32121885 | PRJNA1191223 | preterm infant P08 stool W1 | 4,862,900 | 1,215,725,000 | 748,209 | 1 | n/a |
| SRR32121884 | PRJNA1191223 | preterm infant P08 stool W2 | 4,684,342 | 1,171,085,500 | 694,111 | 2 | n/a |
| SRR32121883 | PRJNA1191223 | preterm infant P08 stool W3 | 4,403,456 | 1,100,864,000 | 830,986 | 6 | n/a |
| SRR32076429 | PRJNA1191225 | Bifidobacterium bifidum LHCA82 isolate WGS | 265,039 | 78,810,882 | 129,681 | 0 | n/a |
| SRR32076422 | PRJNA1191225 | Bifidobacterium breve LHCA81 isolate WGS | 292,272 | 87,006,759 | 142,707 | 0 | n/a |
| SRR32076444 | PRJNA1191225 | Bifidobacterium longum LHCA43 isolate WGS | 117,024 | 34,917,748 | 65,183 | 0 | n/a |
| SRR32076385 | PRJNA1191225 | Escherichia coli LHCA45 isolate WGS | 530,692 | 157,695,345 | 219,245 | 0 | n/a |
| SRR32076393 | PRJNA1191225 | Escherichia coli LHCA56 isolate WGS | 694,301 | 206,230,492 | 242,121 | 0 | n/a |
| SRR32076407 | PRJNA1191225 | Escherichia coli LHCA72 isolate WGS | 405,951 | 120,852,478 | 183,313 | 0 | n/a |
| SRR40410776 | PRJNA1517970 | extraction blank | 969 | 181,397 | 464 | 0 | 0 |
| SRR40410528 | PRJNA1517970 | meconium | 130,092 | 35,779,278 | 116,410 | 0 | 0 |
| SRR40410657 | PRJNA1517970 | meconium | 63,704 | 12,967,250 | 31,171 | 0 | 0 |
| SRR40410851 | PRJNA1517970 | meconium | 37,274 | 8,265,014 | 23,718 | 0 | 0 |
| SRR40410567 | PRJNA1517970 | vagina | 29,852 | 5,373,843 | 9,693 | 0 | 0 |
| SRR40410734 | PRJNA1517970 | vagina | 123,942 | 24,263,782 | 24,067 | 0 | 0 |
| SRR40410753 | PRJNA1517970 | vagina | 71,724 | 13,985,625 | 14,802 | 0 | 0 |
| SRR6748033 | PRJNA288562 | subject T23 distal gut GD273 | 3,803,560 | 1,120,072,205 | 1,595,769 | 2 | n/a |
| SRR6748028 | PRJNA288562 | subject T23 distal gut GD84 | 2,804,411 | 824,219,750 | 1,918,932 | 7 | n/a |
| SRR6748088 | PRJNA288562 | subject T23 saliva GD273 | 771,556 | 226,981,334 | 876,200 | 11 | n/a |
| SRR6748097 | PRJNA288562 | subject T23 saliva GD84 | 377,872 | 111,169,454 | 533,573 | 13 | n/a |
| SRR6747958 | PRJNA288562 | subject T23 vagina GD273 | 636,817 | 186,911,987 | 226,983 | 1 | n/a |
| SRR6748207 | PRJNA288562 | subject T23 vagina GD84 | 243,062 | 71,385,301 | 45,805 | 0 | n/a |

**Table S15. GTDB r226 rerun of the 22-library public-cohort benchmark.**
The panel contained 18 target species and 880 genomes. Isolate compatibility is expected-species
self-call in the GTDB panel; PRJNA1191225 had three *E. coli*, one *B. breve*, one *B. bifidum*
and one *B. longum* isolate read set.

| Cohort | Gate | Libraries | Positive libraries | Calls | Expected-isolate species calls |
|---|---|--:|--:|--:|--:|
| All public cohorts | Default | 22 | 11 | 54 | 4/6 |
| All public cohorts | Low biomass | 22 | 14 | 311 | 5/6 |

**Table S16. Rhesus macaque GI analysis set and legacy monkey MAG panel.** The cohort contains 128 GI
samples (66 luminal and 62 mucosal); 20 body-control libraries were retained only as contamination
controls. The monkey-specific panel used 315 selected study MAGs across 18 species and 303 0.95
strain-cluster units. Counts use the same BcgI gates listed in Methods.

| Metric | Value |
|---|--:|
| Libraries processed | 148 |
| GI spatial samples | 128 |
| GI luminal samples | 66 |
| GI mucosal samples | 62 |
| Body-control samples | 20 |
| Excluded vendor extra samples | 4 |
| Panel species | 18 |
| Minimum MAG/sample support per species | 11 MAGs / 11 samples |
| Selected study MAGs | 315 |
| Strain-cluster units | 303 |
| Panel markers before cross-species filtering | 30,008 |
| Usable markers after cross-species filtering | 29,162 |
| GI samples with ≥1 2bRAD strain call | 113/128 (88.3%) |
| Luminal samples with ≥1 call | 56/66 (84.8%) |
| Mucosal samples with ≥1 call | 57/62 (91.9%) |
| Body controls with ≥1 call | 2/20 (10.0%) |
| Total body-control calls | 3 |

**Table S17. Matched mucosal/luminal strain clusters in the legacy MAG-only panel.** Samples were matched
within monkey, GI region and position; absent cluster calls were treated as zero within-species abundance.
Only clusters with Bonferroni q < 0.05 are shown.

| Species | Cluster | Matched pairs | Mucosal positive | Luminal positive | p | Bonferroni q |
|---|---|--:|--:|--:|--:|--:|
| *Treponema_D_succinifaciens* | C25 | 50 | 15 | 27 | 6.0 × 10⁻⁶ | 9.6 × 10⁻⁴ |
| *UBA4372_sp900543815* | C13 | 50 | 4 | 24 | 1.8 × 10⁻⁵ | 2.8 × 10⁻³ |
| *Treponema_D_succinifaciens* | C6 | 50 | 7 | 23 | 2.7 × 10⁻⁵ | 4.1 × 10⁻³ |
| *Treponema_D_succinifaciens* | C22 | 50 | 8 | 22 | 3.1 × 10⁻⁵ | 4.7 × 10⁻³ |
| *UBA4372_sp900543815* | C5 | 50 | 7 | 32 | 4.2 × 10⁻⁵ | 6.5 × 10⁻³ |
| *Cryptobacteroides_sp900546445* | C13 | 50 | 4 | 24 | 4.4 × 10⁻⁵ | 6.7 × 10⁻³ |
| *Cryptobacteroides_sp900546445* | C3 | 50 | 4 | 27 | 8.7 × 10⁻⁵ | 1.3 × 10⁻² |
| *WG_1_sp900539665* | C20 | 50 | 16 | 30 | 1.2 × 10⁻⁴ | 1.8 × 10⁻² |
| *Cryptobacteroides_sp900546445* | C14 | 50 | 4 | 22 | 1.2 × 10⁻⁴ | 1.8 × 10⁻² |
| *Cryptobacteroides_sp000433355* | C3 | 50 | 5 | 28 | 2.1 × 10⁻⁴ | 3.1 × 10⁻² |
| *Treponema_D_succinifaciens* | C10 | 50 | 9 | 20 | 2.1 × 10⁻⁴ | 3.3 × 10⁻² |
| *Treponema_D_succinifaciens* | C12 | 50 | 4 | 21 | 2.1 × 10⁻⁴ | 3.3 × 10⁻² |
| *Treponema_D_berlinense* | C10 | 50 | 4 | 17 | 2.9 × 10⁻⁴ | 4.5 × 10⁻² |

**Table S18. Representative LI strain-cluster associations with bile acids in the legacy MAG-only panel.** LI strain composition was residualized against monkey identity and LI position and associated with bile-acid class composition using Spearman correlation and Benjamini–Hochberg FDR. Cluster labels are not mapped to the hybrid primary panel. These are sample-level ecological associations, not gene-to-cluster assignments.

| Strain cluster | Feature | rho | p | BH q |
|---|---|--:|--:|--:|
| *Cryptobacteroides_sp000433355* C1 | Conjugated/high-mass bile acids | −0.943 | 1.8 × 10⁻¹¹ | 1.0 × 10⁻⁸ |
| *Cryptobacteroides_sp000433355* C5 | Cholate-like bile acids | −0.935 | 6.6 × 10⁻¹¹ | 1.4 × 10⁻⁸ |
| *Treponema_D_succinifaciens* C25 | Conjugated/high-mass bile acids | −0.923 | 3.6 × 10⁻¹⁰ | 5.2 × 10⁻⁸ |
| *Succinivibrio_sp000431835* C25 | Cholate-like bile acids | −0.909 | 1.9 × 10⁻⁹ | 1.4 × 10⁻⁷ |
| *UBA4372_sp900543815* C3 | Conjugated/high-mass bile acids | −0.895 | 8.1 × 10⁻⁹ | 2.7 × 10⁻⁷ |
| *UBA636_sp900546285* C11 | Dihydroxy bile acids | 0.648 | 8.2 × 10⁻⁴ | 2.5 × 10⁻³ |

**Table S19. Representative LI strain-cluster associations with microbial pathways in the legacy MAG-only panel.** LI strain composition was residualized against monkey identity and LI position and associated with HUMAnN pathway composition using Spearman correlation and Benjamini–Hochberg FDR. Cluster labels are not mapped to the hybrid primary panel. These are sample-level ecological associations, not gene-to-cluster assignments.

| Strain cluster | Feature | rho | p | BH q |
|---|---|--:|--:|--:|
| *UBA4372_sp900543815* C4 | Pyruvate fermentation to butanoate | 0.926 | 1.2 × 10⁻¹¹ | 4.0 × 10⁻¹⁰ |
| *UBA4372_sp900543815* C4 | Acetyl-CoA fermentation to butanoate II | 0.905 | 2.2 × 10⁻¹⁰ | 4.9 × 10⁻⁹ |
| *Oribacterium_sp900768305* C2 | Pyruvate fermentation to butanoate | 0.955 | 3.7 × 10⁻¹⁴ | 2.9 × 10⁻¹² |
| *Cryptobacteroides_sp000433355* C5 | Pyruvate fermentation to propanoate I | 0.981 | 1.5 × 10⁻¹⁸ | 5.6 × 10⁻¹⁶ |
| *UBA4372_sp900543815* C3 | Succinate fermentation to butanoate | −0.951 | 1.0 × 10⁻¹³ | 7.1 × 10⁻¹² |
| *Treponema_D_succinifaciens* C2 | N-acetylneuraminate degradation | 0.964 | 2.2 × 10⁻¹⁵ | 2.6 × 10⁻¹³ |
| *Treponema_D_succinifaciens* C2 | N-acetylglucosamine/mannosamine/neuraminate degradation | 0.965 | 1.8 × 10⁻¹⁵ | 2.1 × 10⁻¹³ |
| *Succinivibrio_sp000431835* C4 | N-acetylglucosamine/mannosamine/neuraminate degradation | 0.789 | 2.0 × 10⁻⁶ | 1.2 × 10⁻⁵ |

**Table S20. Strain-sharing groups in the 128-sample rhesus macaque GI spatial cohort using the legacy MAG-only panel.** Rates are pairwise
and restricted to GI samples. Pooled rates divide shared species-pairs by all analyzable species-pairs.

| Comparison | Analyzable pairs | Mean any-cluster rate | Mean dominant-cluster rate | Pooled any-cluster rate |
|---|--:|--:|--:|--:|
| Within monkey, between positions, same region/compartment | 260 | 0.649 | 0.379 | 0.819 |
| Within monkey, mucosal/luminal, same region | 297 | 0.680 | 0.251 | 0.838 |
| Between monkeys, same age, same region/compartment | 289 | 0.535 | 0.159 | 0.728 |
| Between ages, corresponding region/compartment | 589 | 0.495 | 0.157 | 0.679 |
| Between monkeys, between regions, same compartment | 1,321 | 0.336 | 0.100 | 0.457 |
| Between compartments | 2,222 | 0.382 | 0.102 | 0.546 |

**Table S21. Old/young rhesus strain sharing at corresponding GI sites using the legacy MAG-only panel.** Corresponding-site pairs matched
GI region and compartment across O/Y monkey IDs. Region codes are retained from cohort metadata; rates use
only pairs with at least one species detected in both samples.

| Region | Compartment | Pairs | Analyzable pairs | Mean any-cluster rate | Mean dominant-cluster rate |
|---|---|--:|--:|--:|--:|
| E | Luminal | 6 | 4 | 0.275 | 0.194 |
| K | Luminal | 2 | 2 | 0.500 | 0.125 |
| LI | Luminal | 196 | 196 | 0.870 | 0.222 |
| LI | Mucosal | 196 | 196 | 0.368 | 0.071 |
| SI | Luminal | 72 | 72 | 0.408 | 0.253 |
| SI | Mucosal | 143 | 119 | 0.149 | 0.131 |
| S | Luminal | 2 | 0 | n/a | -- |
| S | Mucosal | 6 | 0 | n/a | -- |

**Table S22. Marker density and unified-tree usability for restriction versus FracMinHash sources on a 28-genome panel.** Values are medians; "usable" denotes tree traversal under the Cluster Search Tree support floor.

| Marker source | Markers per cluster (median) | Internal-node group-specific markers (median) | Tree usable |
|---|--:|--:|---|
| BcgI (1 enzyme) | 650 | 2 | No |
| Recommended (14 enzymes) | 11,711 | 32 | Marginal |
| All (16 enzymes; ceiling) | 16,008 | 45 | Marginal |
| Sketch scale 100 | 18,991 | 40 | Marginal |
| Sketch scale 30 | 63,554 | 134 | Yes |
| Sketch scale 10 | 189,986 | 372 | Yes |
