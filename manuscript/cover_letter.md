# Cover letter

27 December 2026

The Editor
*Microbiome* (BMC)

**Re: submission of a research article — "Strain2bScan: strain-level 2bRAD-marker profiling of microbiomes"**

Dear Editor,

We submit the above research article for consideration as a research paper in *Microbiome*.

**What the paper establishes.** Strain-level variation carries the clinically and ecologically important
variation within a species, but the two routes to it are expensive in different ways. Marker-gene surveys
resolve species and not strains. Full-k-mer and mapping-based strain profilers resolve strains but pay a
per-species cost for every sample, and they lose precisely the low-biomass, host-rich material where strain
resolution would be most useful. We show that a sparse, reproducible restriction-marker space — the type-IIB
2bRAD tag set released by BcgI digestion, roughly 1–2% of the genome — is sufficient for strain-cluster
resolution, and we build a profiler, Strain2bScan, around that observation in Rust.

**Why the result is more than a faster implementation.** One marker space serves two data modes that are
normally served by different tools. For native BcgI 2bRAD-M libraries, reduction happens before host DNA
dominates the library, and we show detection and abundance retained up to 99% human DNA in the MSA-1002
mock, where shotgun comparators lost one or both quantities. For conventional shotgun cohorts, a single
in-silico digest indexes against every species panel, so the marginal cost of another species is one panel
search rather than a second pass over sample k-mers. That is the property behind the approximately flat
multi-species cost we report, and it is a structural difference rather than a tuning result.

**Evidence base.** The claims rest on 15 genome panels comparing 2bRAD-tag and 16S rRNA gene distances
against whole-genome distance; four ATCC DNA mocks including a host-DNA ladder to 99.9% and an input
titration to 0.001 ng; 2,025 single-species simulations plus 225 matched four-tool simulations; and three
real cohorts — 32 saliva libraries from eight subjects, 32 paired whole-metagenome shotgun libraries, and a
published 128-library rhesus macaque gastrointestinal cohort spanning five regions and two compartments.

**Positioning against recent work.** ZipStrain (Genome Biology, 2026) makes mapping-based population
comparison fast through compressed per-position nucleotide-frequency profiles. Our approach is
complementary: Strain2bScan never aligns reads, its cost scales with panel searches rather than mapped
positions, and it accepts native 2bRAD-M input, which mapping-based tools do not document. We state the
scope of the comparison explicitly in the Discussion and Table 9 so that the two sets of performance
numbers are not read against one another.

**Scope of the claims.** We report accuracy as conditional rather than uniform, and we map the conditions:
the 99.9% host boundary, the near-clonal recall limit, the *K. pneumoniae* cluster-partition deficit and
the clean-mock deficits for MSA-1005 and MSA-1007 are all reported with their source values. Strain
identity is claimed at 0.95 marker-cluster resolution, and we say so wherever SNV-level identity would be
a stronger claim than the data support.

**Availability.** Strain2bScan is open source (Apache-2.0) at https://github.com/HuangShiLab/Strain2bScan.
All benchmark configurations, frozen result tables, checksums and figure-generation scripts are at
https://github.com/HuangShiLab/Strain2bScan-paper. Every public dataset used is identified by BioProject
accession in the manuscript. No new human or animal data were generated; the rhesus cohort is a previously
published resource and its use is described in the Ethics declaration.

The manuscript is not under consideration elsewhere, and both authors have approved this submission. The
authors declare no competing interests.

We suggest the following reviewers, none of whom has a conflict with either author, and none of whom is a
collaborator: [to be completed by the corresponding author].

Yours sincerely,

Shi Huang (corresponding author)
Faculty of Dentistry, The University of Hong Kong
Hong Kong SAR, China
shihuang@hku.hk

Yufeng Zhang
Faculty of Dentistry, The University of Hong Kong
Hong Kong SAR, China
