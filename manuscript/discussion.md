# Discussion

Strain2bScan couples a sparse 2bRAD marker space to StrainScan-style [1] strain-cluster resolution in a
compact Rust implementation. The resulting capability is not another full-k-mer profiler with a faster
engine. It is a single marker framework in which native reduction precedes host depletion for low-biomass
libraries and one in-silico digest serves every species panel for cohort-scale shotgun analysis. Across the
benchmarks, 2bRAD markers preserved genome-wide strain relationships, precision matched StrainScan in
completed paired simulations, and the strongest operational gains appeared in database construction,
multi-species runtime and retention at 99% host DNA (Figs 2, 5–9).

Native 2bRAD-M addresses the setting in which shotgun coverage is most constrained. Because reduction occurs
before host DNA dominates the library, the primary MSA-1002 comparison retained both detection and abundance
at 99% human DNA, whereas the primary shotgun comparators lost one or both quantities in their own call
spaces (Fig 9). The saliva analysis extended this observation from a synthetic host ladder to person-specific
profiles: with the species-first GTDB r226 Method1 panel, species and strain features each identified the
subject in 96.9% of leave-one-timepoint-out tests, and within-subject dominant-cluster sharing exceeded
between-subject sharing by 0.320 (bootstrap 95% CI 0.264–0.375) (Fig 4; Supplementary Table S3). On the
original 19-species oral panel used for the shotgun comparison, strain features reached 96.9% while species
features reached 78.1%, which is where the WMS species baseline originates (Fig 10C). The full-depth
32-library comparison showed both modality-specific sensitivity and modality-specific omissions, reinforcing that
these real-data comparisons describe assay scope rather than validate either modality (Fig 10).

A rhesus macaque GI spatial cohort extended this logic from person-specific stability to spatial ecology.
The primary hybrid GTDB r226 plus study-MAG panel, which combined 315 study MAGs with 164 GTDB
representatives into 150 strain clusters, recovered strain calls in 72/128 GI samples (56.3%; 38/66 luminal
and 34/62 mucosal), and 114 of the 150 clusters were LI-enriched after Benjamini–Hochberg correction
(Fig 11; Supplementary Table S2). A complementary analysis with the legacy MAG-only panel recovered calls
in 113/128 GI samples and 56/66 luminal samples, and identified 89 LI-enriched and 13 luminal-enriched
clusters under matched-position Bonferroni correction (Supplementary Table S17); those legacy cluster
labels are not mapped into the hybrid cluster space and are reported separately. In shotgun/HUMAnN/bile-acid subsets, strain composition was associated with bile-acid classes,
butyrate and propionate programs and N-acetyl-sugar degradation. These are cohort-level ecological
associations rather than assignments of individual pathway genes to strains, but they show that
reduced-representation strain calls can support spatial and metabolic hypotheses in real animal cohorts (Supplementary Tables S18 and S19).
Dominant-cluster sharing followed the same ecological logic: it was higher within monkeys between GI
positions than between monkeys, and old/young sharing was higher for LI luminal than LI mucosal calls
(Fig 11; Supplementary Tables S20 and S21). This cluster-sharing summary is a population-resolution ecological measure rather than
SNV/popANI-level transmission proof.

In shotgun mode, the structural advantage is a change in search economics. A sample is digested once and the
resulting tags index against all species, so adding species increases panel searches rather than sample
k-mer counting. This design produced the 121–146× projected cohort-level advantage on the 55-species
analysis and made the marginal cost of community profiling approximately flat in species count.
The head-to-head timing comparison is an end-to-end engineering comparison under a cross-platform setup
(Strain2bScan native arm64; comparators in linux/amd64 containers under host emulation): it measures the
combined effect of the sparse marker space, Rust implementation and compact data structures, and was not
designed to apportion these contributions causally or to support like-for-like algorithmic attribution.
Clean-mock accuracy was composition-dependent in both directions (MSA-1005 and MSA-1007 reached mean F1
0.611 and 0.721 against StrainScan 1.000, Fig 9C), so the scale claim should be read together with the
accuracy and cluster-space conditions in Tables 1 and 2. The framework's strongest
current position is therefore scalable strain resolution across mixed cohorts, rather than uniform
higher precision on every mock.

The biological unit of the claim is the strain cluster. At a 0.95 similarity cut, diverse species can
resolve close to individual genomes, whereas near-clonal populations resolve to fewer clusters. This is an
inherent property of short-read evidence shared by StrainScan [1] and Strain2bScan, not a loss introduced by
reduced-representation markers. Precision remained high in low-diversity species, while near-clonal recall
defined the most important algorithmic boundary (Fig 7). A within-cluster overlap or regression layer that
uses read placement after occurrence-based uniqueness would directly test whether near-clonal recall can
increase without sacrificing precision.

The same boundary explains the one large per-species accuracy deficit. *K. pneumoniae* combined high
within-species diversity with closely related clusters, and Strain2bScan partitioned its 47-genome pool into
28 clusters against 27 for StrainScan while reaching only F1 0.286 (Table 1). Because 13 of the 14 completed
species had median F1 1.000 for both tools, this is a cluster-partition failure at one point in diversity
space, not a general loss; it is also the clearest case where the reported species medians and the
species-level distributions disagree, which is why both are reported. The clean shotgun mocks show the same
composition dependence from the other direction: MSA-1005 and MSA-1007 reached mean F1 0.611 and 0.721
against StrainScan 1.000 (Fig 9C). Read together, the accuracy claim is therefore conditional: 2bRAD
markers recover strain clusters reliably where the reference partitions cleanly and the community is
host-dominated, and less reliably where closely related clusters must be separated on sparse markers.

Panel and reference quality control the transportability of all strain calls. A niche-appropriate,
genome-rich oral panel recovered individual-specific structure that a generic pathogen panel did not, and
body-site-complete pangenomes are needed before sparse vaginal or meconium marker evidence can support
biological absence calls (Tables 5-8). The containment mode addresses incomplete genomes that have a more
complete relative, but markers absent from every reference remain unavailable. Broader pangenome panels,
completeness-aware gating and explicit absent-strain models are therefore the next tests for open-world
surveillance rather than optional engineering refinements.

The relationship to mapping-based strain profilers is complementary rather than competitive. ZipStrain
[11] aligns reads to references, stores per-position nucleotide frequencies in a compressed columnar
profile built on Polars, DuckDB and PyTorch, and uses that representation for population-scale pairwise
comparison, gene-level comparisons and identity-by-state analytics; on one NVIDIA A100 it completed more
than 300 million pairwise comparisons across 25,000 samples in approximately 16 hours for a single reference
genome. Its headline speed-up, summarized as over 500-fold, was measured against inStrain and spans a wide
range by mode: 2.8-fold for standard single-genome comparison, 664-fold for the GPU matrix mode, and 10-fold
for all-genomes comparison at 100 samples. Those numbers describe a different operation from
the one benchmarked here. Strain2bScan never aligns reads: it searches a sparse marker space, so its cost
scales with panel searches rather than with mapped positions, and it accepts native BcgI 2bRAD-M libraries,
which mapping-based tools do not document as input. ZipStrain's accuracy analysis also found genome-wide,
population-diversity-aware profiling superior to StrainPhlAn's marker-gene profiles [11], and that result
does not transfer to 2bRAD tags: type-IIB restriction sites are sampled across the whole genome rather than
from a small set of conserved loci, and Fig 2 shows that tag distances track whole-genome strain distances.
The failure mode that does transfer is the 16S rRNA gene collapse reported here. The 121–146× cohort-level
projection reported here is a
per-species k-mer search comparison and should not be read against ZipStrain's pairwise-comparison
throughput. What the two approaches do share is the underlying statistics of strain comparison, and two of
ZipStrain's constructs transfer directly to marker space: the longest identical stretch between two strains
is computable from shared 2bRAD tags and would give a continuous, alignment-free analogue of the binary
cluster call, which is exactly where near-clonal and *K. pneumoniae*-type recall is weakest; and
identity-by-state sharing, applied to the saliva and rhesus cohorts analysed here, would replace the
dominant-cluster Jaccard summaries with a metric that has an established population-genetic reading. Neither
is implemented in the present release, and both are the most direct route from the current cluster calls to
SNV-level questions without adopting a mapping step.

The scope of the executed comparators is equally explicit. StrainScan [1] and inStrain [14] were executed on the shotgun
benchmarks, whereas StrainGST [2] was analyzed in StrainGE's 0.90-reference space and reported separately
because those calls cannot be pooled with 0.95-space Strain2bScan or StrainScan metrics (Tables 4 and 9). The
other comparators likewise used their own call units, so cross-tool accuracy panels are descriptive rather
than pooled estimates. This
StrainGST analysis covered the primary simulations and ATCC shotgun mocks, but native BcgI input for StrainGE, StrainGR
and the supplementary curated-database subset remain untested. The comparison therefore establishes cost and
feasibility boundaries for the tested StrainGST workflow without claiming equivalence to the full StrainGE
family.

Two applications follow directly from the evidence. Native 2bRAD-M is appropriate when host content, input
mass or degradation limits shotgun recovery, with tumour, FFPE and skin as priority targets that remain to
be tested. In-silico digestion is appropriate for large shotgun cohorts in which repeated per-species
k-mer searches dominate cost. The rhesus GI analysis illustrates the second use: one panel spans multiple
species and links strain-cluster structure to regional, mucosal/luminal and metabolic contrasts. Two
constraints on that illustration should travel with it. The cohort contributes 128 libraries but only four
animals, so every sharing contrast is an unweighted description of these four hosts rather than a
population estimate, and no library is an independent replicate of its host. The large-intestine enrichment
is likewise computed in a panel whose species are themselves regionally structured, so cluster-level
enrichment mixes species biogeography with within-species turnover; separating the two requires the
within-species contrasts that the cluster calls alone cannot supply. Resolving
those regimes in one marker space turns reduced-representation sequencing from a species-profile protocol
into a practical route to strain-resolved microbiome analysis.
