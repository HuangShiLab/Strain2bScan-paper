# Strain2bScan: strain-level 2bRAD-marker profiling of microbiomes

## Abstract

**Background.** Strain-level variation underlies clinically important microbial phenotypes, but 16S rRNA gene
surveys resolve species rather than strains, whereas full-k-mer strain profilers can incur repeated
per-species search costs and lose signal in host-rich samples.

**Results.** We present Strain2bScan, a Rust profiler that converts type-IIB 2bRAD restriction markers into a
strain-cluster-resolved, digest-once framework for native BcgI 2bRAD-M libraries and conventional shotgun
reads. Across 15 species, 2bRAD markers preserved genome-wide strain relationships that 16S rRNA genes did
not (median Spearman ρ = 0.94 versus 0.36). Native profiling retained F1 = 1.0 at a 10⁻⁴ abundance threshold
in the MSA-1002 99% human-DNA mock and F1 = 0.095 at 99.9% host DNA, which bounds the assay. In 225 matched
simulations, Strain2bScan matched StrainScan species-median precision and had higher failure-as-absence
recall (+0.127; 95% CI 0.007–0.248), although multi-species F1 was lower; StrainGST reached precision and
recall 1.0 at every depth in its own 0.90-reference space. In 32 gate-matched saliva libraries from eight
subjects, full-depth whole-metagenome shotgun (WMS) and native profiles shared 495 strain-cluster calls. In
a published cohort of 128 rhesus macaque gastrointestinal (GI) libraries from four animals, a hybrid GTDB
r226 plus study-MAG panel recovered strain calls in 56.3% of samples (72/128) and resolved 114
large-intestine-enriched strain clusters (Benjamini–Hochberg q < 0.05). Companion analyses in a legacy
MAG-only cluster space showed sample-level coupling to bile-acid classes and SCFA/glycan-associated
pathways. Pairwise dominant-cluster sharing was higher within hosts than between hosts. Strain2bScan used
median 0.56 s and 0.059 GiB per sample versus 4.79 s and 0.811 GiB for StrainScan.

**Conclusions.** Strain2bScan extends reduced-representation sequencing from species profiles to scalable
strain-cluster resolution, with accuracy governed by reference completeness and niche-matched panel design.
