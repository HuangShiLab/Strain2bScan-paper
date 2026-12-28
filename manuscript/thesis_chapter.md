# Strain2bScan: strain-level 2bRAD-marker profiling of microbiomes

*Thesis chapter. Extended background, technical methods and discussion relative to the manuscript version (`full_manuscript.md`).*

---

## Summary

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

## 1. Introduction

Bacteria of a single named species are not interchangeable. Isolates that a 16S survey; or even a
species-level shotgun profile; would report as one taxon can differ by tens of thousands of single-
nucleotide variants, by the presence or absence of whole genomic islands, plasmids and prophages, and,
consequently, in phenotypes that matter directly to health: virulence, antibiotic-resistance carriage,
toxin production, metabolic capacity and the ability to colonise a particular host. *Escherichia coli*
ranges from harmless commensal to enterohaemorrhagic pathogen; *Cutibacterium acnes* phylotypes partition
with healthy versus acne-associated skin; *Klebsiella pneumoniae* lineages differ sharply in
carbapenem resistance and hypervirulence. Resolving *which* strains are present in a sample, and at what
relative abundance, is therefore a central problem for microbiome science and for clinical metagenomics ;
and it is a fundamentally different problem from cataloguing which species are present.

#### The limits of 16S and the promise of shotgun strain typing

The 16S rRNA gene, the historical workhorse of community surveys, is structurally unable to resolve this
variation. The gene is short, highly conserved, and often present in multiple, non-identical copies per
genome; its between-strain distances are essentially uncorrelated with genome-wide divergence. This
chapter quantifies that failure directly (Fig 2): across fifteen species, the rank correlation between
16S distance and whole-genome distance has a median of only 0.36, with several species indistinguishable
from zero. 16S resolves species, not strains.

Whole-genome shotgun metagenomics does carry strain information, and over the past decade a family of
tools has learned to extract it. They fall into a few families. *Reference k-mer methods*; StrainScan,
StrainGE; index the k-mer content of a curated set of reference genomes per species and assign a sample's
k-mers to the best-supported combination of reference strains (or clusters of near-identical strains).
*Marker-gene methods* (StrainPhlAn) call SNPs within a fixed set of clade-specific marker genes and
reconstruct per-sample haplotypes. *Sketch/containment estimators*; sylph, and the Mash/sourmash
lineage they build on; estimate the containment of reference genomes in a sample from subsampled k-mer
sketches, trading per-SNP resolution for speed. These tools have made strain-level profiling routine for
individual samples and individual species, and each embodies a different point on the accuracy/speed/
generality trade-off surface.

#### Two settings where shotgun strain typing struggles

Two obstacles keep shotgun-based strain profiling out of two settings that are becoming central to the
field.

**Scale.** Modern microbiome studies span hundreds to thousands of samples and increasingly aim to
resolve strains across the dozens-to-hundreds of species that co-occur in a community, not one species at
a time. Full k-mer methods index and query the entire k-mer content of every reference genome; the
dominant per-sample cost is counting the k-mers of the sample, and (critically) that cost is *paid
again for every species database queried*, because there is no shared per-sample representation across
species. For *S* species across *N* samples the work scales as *N × S ×* (k-mer count + search): the
species dimension multiplies rather than amortises. In practice this means hours-to-days of compute and
hundreds of megabytes to gigabytes of resident memory for a community-scale, multi-species survey; a
ceiling that this chapter shows is not intrinsic to the strain-typing problem but to the full-k-mer
representation.

**Low biomass and host contamination.** Many of the clinical niches where strain resolution would be most
valuable yield very little microbial DNA against an overwhelming human background. Saliva and other oral
sites, tumour and formalin-fixed paraffin-embedded (FFPE) tissue, and skin routinely present ≥90–99 %
host DNA. Ordinary shotgun sequencing spends its reads in proportion to DNA abundance, so at 99 % host a
sequencing run devotes ~99 % of its reads to the human genome; the informative bacterial fraction, and
with it the rarer strains, is simply not sequenced deeply enough to be resolved. Strain resolution
collapses in exactly the samples where it would matter most, and no amount of downstream computation can
recover reads that were never generated.

#### Reduced-representation 2bRAD sequencing

Reduced-representation sequencing offers a route around both obstacles. Type-IIB restriction enzymes
(the basis of the "2bRAD" method) cut on *both* sides of a short, degenerate recognition site, excising a
fixed-length fragment (the 2bRAD tag, here 25–33 bp) at every occurrence of the site in a genome. The
result is a sparse, reproducible, genome-wide sample of roughly 1–2 % of the genome. Because the tag set
is defined by the recognition sequence rather than by abundance, the *same* loci are recovered from any
genome that contains them, making tags directly comparable across samples and reference genomes.

Two properties make this attractive for the two problem settings above. First, the tag set is 50–100×
smaller than the full k-mer set of a genome while remaining genome-wide and taxonomically structured ;
precisely the low-redundancy, informative marker set that a strain-resolution framework needs, since such
frameworks never use the whole genome but only the *unique* markers that distinguish a strain or a cluster
of near-identical strains. Second, and decisively for the low-biomass problem, 2bRAD can be realised as a
*wet-lab* protocol (2bRAD-M and its faster variant Fast2bRAD-M): the reduction to informative tags happens
at the bench, during library preparation, *before* host DNA can swamp the sample. A native 2bRAD library
of a 99 %-host sample concentrates sequencing on bacterial tags rather than on the human genome, giving
accurate profiles from picogram inputs and heavily contaminated or degraded material.

To date, however, 2bRAD has been used only for **species**-level profiling. The tags carry strain-level
signal (this chapter demonstrates that they track whole-genome divergence where 16S does not) but no
method had yet exploited that signal for strain resolution, and it was not obvious *a priori* that a marker
set 50–100× sparser than a full k-mer index would retain enough discriminating, single-copy loci to
separate near-identical strains at realistic sequencing depths.

#### Contribution of this chapter

This chapter presents **Strain2bScan**, a tool that applies two strain-resolution principles established
for full-k-mer profilers [1]—within-species clustering into a search structure, followed by unique-marker
detection and abundance estimation—to 2bRAD tags, implemented in dependency-free Rust for speed and
portability. Its tag
lengths and recognition patterns match Fast2bRAD-M / `2bRADExtraction.pl` exactly, so its markers are
interoperable with the Fast2bRAD-M species layer and the two operate in one shared tag space. Uniquely,
Strain2bScan accepts **two input modes**, one for each of the obstacles above:

1. **Native BcgI 2bRAD experimental libraries**, whose reads *are* the tags; enabling, for the first
   time, strain-level analysis of low-biomass, high-host microbiomes. Because the reduction happens at the
   bench, Strain2bScan holds precision 1.0 and full strain recall at 99 % host DNA, where in-silico
   digestion of ordinary shotgun of the same material loses most of its strains; on real saliva it
   resolves individual-specific, temporally stable strain signatures and recovers low-abundance strains
   host-limited shotgun cannot reach.

2. **In-silico digestion of conventional shotgun metagenomes**; enabling community-scale strain
   profiling. The sample is digested **once** into a shared tag representation and matched against every
   per-species database, so the marginal cost of an additional species is a hash-set lookup rather than a
   re-count, and per-sample cost is essentially independent of the number of species. This turns the
   *N × S ×* (count + search) scaling of full-k-mer methods into *N ×* (digest + *S·ε*), an *S*-fold
   structural saving that this chapter measures directly.

The two modes are shown to agree; in-silico and native digestion of the same material recover the same
strains; so a single tool, operating on one 2bRAD tag space, spans both the low-biomass clinical regime
and the cohort-scale regime. The chapter first establishes the shared foundation (the 2bRAD-versus-16S
motivation, core accuracy, sensitivity, and the effect of reference-genome quality), then develops the two
input-mode pillars in turn, and closes with a systematic head-to-head against StrainScan on a common
simulated benchmark that isolates the accuracy and the cost of the two approaches under identical inputs.

## 2. Results

#### Overview of Strain2bScan and its two data modes (Fig 1)

Strain2bScan converts single-copy type-IIB 2bRAD tags into a strain-cluster-resolved marker database and supports both native BcgI 2bRAD-M reads and in-silico digested shotgun reads (Fig 1). The same canonical marker counts feed species gating, cluster detection, depth–breadth consistency filtering and abundance estimation. This overview motivates the two evaluation streams below: native 2bRAD-M data first, followed by shotgun data.

#### Part I. Native 2bRAD data

##### 2bRAD tags retain strain-level signal that 16S does not (Fig 2)

Across 15 species with complete or near-complete genomes, between-strain 2bRAD-tag distance tracked whole-genome distance (median Spearman ρ = 0.94), whereas 16S distance did not (median ρ = 0.36; Fig 2A). All 15 per-species rank–rank comparisons showed the same separation (Fig 2B): 2bRAD preserved within-species strain ordering, whereas 16S collapsed divergent strains into discrete 16S-distance bands. Thus, the reduced 2bRAD marker space retained information that is lost by 16S. Because real panels include incomplete references, we also tested reference-degradation behaviour: under default Jaccard clustering, median precision and recall across the 14 resolvable species fell from 1.00/0.96 on complete references to 0.84/0.80 at 90% completeness, whereas opt-in containment clustering kept both at 0.92/0.92 and preserved near-clonal *Mycobacterium tuberculosis* recall at 1.0 down to 90% completeness (Supplementary Fig S1).

##### DNA mock communities (Fig 3, Supplementary Fig S2)

Native BcgI 2bRAD-M profiling of four ATCC DNA mocks recovered strain-cluster composition in high-host and low-input settings. In MSA-1002, F1 was 0.976–1.0 at 90–99% human DNA and Bray–Curtis similarity was 0.745–0.756, with F1 = 1.0 and Bray–Curtis similarity 0.698 retained at the 99% host point (Fig 3A). Pushing the same ladder one step further to 99.9% host DNA collapsed F1 to 0.095, so 99% host DNA is the upper bound of reliable native calling rather than an interior point of a wider plateau (Fig 3A). A 0.1-ng input retained F1 = 0.952, whereas 0.01 ng approached the marker-depth noise floor and 0.001 ng was below the detection floor. At 90–99% host DNA, AUPR = 1.0 (area under the precision–recall curve). Supplementary Fig S2 shows the separate 62-species species-level titration and is not directly comparable with the primary cluster-resolved benchmark. Clean MSA-1003/1005/1007 profiles tested composition rather than the host ladder; expanding the unified database tree from 20 to 28 species left MSA-1002 unchanged and confined MSA-1003 differences to the approximately 1× marker-depth noise floor (Supplementary Fig S3). The species-to-strain mapping for all mock communities is provided in Supplementary Table S1.

##### Real saliva contains individual-specific strain signatures (Fig 4)

Thirty-two native BcgI 2bRAD-M saliva libraries from eight subjects and four within-day timepoints were profiled with the species-first GTDB r226 Method1 panel (defined in Methods; Supplementary Table S2). Species- and strain-level Bray–Curtis profiles both recovered strong host structure (PERMANOVA R² = 0.774 and 0.721; p = 2.0 × 10⁻⁴), and leave-one-timepoint-out nearest-neighbour classification reached 96.9% for both feature spaces (Fig 4). The 32 libraries are repeated measures of eight hosts, and the PERMANOVA permutations were unconstrained, so these R² values are library-level between-host fractions and are not adjusted for within-host correlation; the classification accuracy, which is scored per held-out library, is the conservative companion estimate. The primary strain matrix contained 894 features. Of 110 species with at least ten present samples and at least two clusters, 72 had significant host-associated strain profiles after Benjamini–Hochberg (BH) correction; R² ranged from 0.368 to 1.000 among the 72 significant species (0.212–1.000 across all 110 species), and strong examples included *Aggregatibacter aphrophilus* (R² = 0.907), *Streptococcus cristatus* (0.907), *Rothia mucilaginosa* (0.995) and *Gemella haemolysans* (0.979). Within-subject pairwise sharing exceeded between-subject sharing by 0.320 for dominant clusters (bootstrap 95% CI 0.264–0.375) and by 0.233 for any-cluster sharing (0.191–0.271) (Fig 4G,H; Supplementary Table S3). Thus, species-guided GTDB references preserved the within-day, individual-specific saliva strain signature while expanding strain resolution beyond the narrow oral panel.

A controlled reference-scope sensitivity comparison evaluated two broader panels matched to 79 species selected from species-level saliva abundances (defined in Methods; Supplementary Table S5). The GTDB selected79 panel contained 157 species databases and yielded 76 species and 293 strain features, with host R² of 0.782 and 0.768 for species and strain profiles. The HROM selected79 panel [12] contained 153 species databases matched to 255 HROM species clusters and yielded 62 species and 618 strain features; it gave perfect leave-one-timepoint-out host classification but lower overall R². The expanded GTDB reference recovered a strongly host-specific *Prevotella intermedia* profile (R² = 0.920) plus additional *Rothia* and *Prevotella* lineages (Supplementary Tables S5 and S6). Thus, reference scope—not only marker density—controls strain-level host discrimination.

#### Part II. Shotgun data

##### Accuracy across the complete 15-species simulation pool (Fig 5, Supplementary Tables S7–S9)

Strain2bScan was evaluated on all 2,025 ART error-modelled shotgun simulations from 15 species, followed by in-silico 2bRAD digestion. The pool comprised 2/3/5 co-present 0.95-cluster strains per species, five depth levels (0.5–10× per strain) and five replicates; Supplementary Table S7 enumerates the complete design, Supplementary Table S8 lists the per-species means behind Fig 5A and Supplementary Table S9 lists the per-depth means behind Fig 5B. Median precision, recall and F1 were 1.000. Mean precision, recall and F1 were 0.890, 0.846 and 0.862, and mean F1 increased from 0.786 at 0.5× to 0.888 at 10×. Mean F1 was lowest for *Klebsiella pneumoniae* (0.519) and *Salmonella enterica* (0.725), whereas nine species had mean F1 above 0.90 (Fig 5; failure-as-absence sensitivity in Supplementary Table S10).

A GTDB r226 reference rerun tested whether this result depended on the NCBI-derived genome pool. The GTDB panel contained 750 representative genomes, with up to 50 per canonical species balanced across GTDB letter-suffixed species groups. The resulting 2,050 simulations followed the same 2/3/5-strain, five-depth and five-replicate design, except that 40 `same_k5` configurations could not be constructed from the GTDB panel. Among the 1,900 runs whose species/strategy/strain-count/replicate/depth labels matched the historical simulation, mean precision was essentially unchanged (+0.0011; bootstrap 95% CI −0.0100 to 0.0127), whereas recall increased by +0.0976 (95% CI 0.0873–0.1081) and F1 by +0.0526 (95% CI 0.0424–0.0630; Supplementary Table S11). Thus, broad GTDB representation mainly recovered true co-present clusters that the narrower reference missed rather than increasing false calls.

##### Enzyme ladder is a marker-density control (Fig 6)

A cumulative enzyme ladder on 225 matched simulations asked whether additional restriction sites improve strain resolution. Increasing enzymes from one to 14 increased median strain-specific markers from 816 to 12,298 while median cluster count remained 19. Median precision/recall/F1 improved from 0.667/0.333/0.500 to 1.000/1.000/1.000; four enzymes reached median precision 1.000 and F1 0.667 (Fig 6). This experiment identifies marker density as a design constraint; the native 2bRAD and primary shotgun comparisons below use the prespecified BcgI and all-enzyme settings, respectively.

##### Gate calibration and ported-resolution layers (Fig S4)

Species gating was calibrated on the 55-species panel at normal and low (median 0.62×) depth. The default absolute marker floor gave species precision 1.0 at both depths at every panel fraction, with cross-species leakage correctly held in the detected-but-not-resolvable tier (Fig S4). At this panel size the breadth fraction only traded recall, so a breadth fraction of 0 was optimal and is the shipped default. The breadth term is scale insurance: relaxing the floor to 50 markers admitted cross-species leakage at normal depth (precision 0.968; eight false species), and a small breadth fraction (0.02) restored precision to 1.0 at negligible recall cost. At equal precision, the default floor retained higher low-depth species recall (0.967) than the relaxed floor with breadth fraction (0.954), so the default (floor 200, breadth 0) was used for all primary analyses (Fig S4).

The two ported StrainScan resolution layers were measured and disabled by default. On a dense conspecific panel (543 *Cutibacterium acnes* genomes), 373 of 542 cluster-search-tree internal nodes carried no group-specific markers, and a sketch-density sweep crossed the tree from unusable to usable only between sketch scales 100 and 30 (median 40 to 134 group-specific markers), a density the enzyme path cannot reach. The joint ElasticNet layer worsened abundance accuracy on identical detections (Bray–Curtis 0.035 to 0.127; mean absolute relative error 0.183 to 0.794) because approximately 99.7% of each cluster's ~33,100 markers are shared with its neighbour, and increasing the penalty made it monotonically worse. Both mechanisms assume a dense k-mer marker set, and their preconditions fail on a 1–2% genomic subsample, so the unique-marker flat path remained the default (Methods). Cross-species marker restriction corrected a corresponding quantification artifact: in a two-congener mock, the affected cluster's depth was overstated 3× (29.9× against a true 10×) without the restriction and 10.2× with it.

##### Matched 225-sample multi-tool comparison (Fig 7; Tables 1-4)

On 225 matched single-species shotgun simulations generated in all-enzyme marker space, Strain2bScan, StrainScan, StrainGST and inStrain were compared in their own reference or call spaces. Strain2bScan and StrainScan both achieved species-median precision 1.0 across the 204 completed StrainScan pairs. Strain2bScan reached full median recall from 1× onward, whereas StrainScan was non-monotonic. Among completed pairs, paired mean differences included zero (+0.063 recall; 95% CI −0.037 to 0.133; +0.005 F1; 95% CI −0.091 to 0.069). StrainGST had precision and recall 1.0 at all depths in its 0.90-reference space, including 0.5×, because its strain-search reference set retained more separate low-divergence references than the 0.95-cluster panels. The species medians also conceal one large per-species deficit: for *K. pneumoniae*, Strain2bScan reached precision 0.333, recall 0.333 and F1 0.286 against StrainScan F1 0.889, with 28 Strain2bScan clusters against 27 StrainScan clusters from the same 47-genome pool (Table 1). Excluding *K. pneumoniae*, the median F1 across the remaining 13 completed species was 1.000 for both tools, so this is a species-specific cluster-partition failure rather than a uniform loss of accuracy. inStrain showed high recall but reduced precision at ≥1× because mappings to the full genome pool were assigned to 0.95 truth clusters (Fig 7A–C). In a failure-as-absence sensitivity for StrainScan, Strain2bScan had +0.127 higher recall (95% CI 0.007 to 0.248). Multi-species F1 was lower for Strain2bScan than StrainScan at all three depths (Table 3), so the scale advantage should not be interpreted as a uniform accuracy advantage. On three StrainScan-curated single-species reference sets, Strain2bScan matched or exceeded recall for *P. copri* and *M. tuberculosis* (*A. muciniphila* recall 0.93 versus StrainScan 1.0) with lower time and memory, and completed near-clonal *M. tuberculosis* in 0.89 s where StrainScan did not complete (Supplementary Fig S5).

##### Opt-in FracMinHash mode

An opt-in FracMinHash k-mer mode (k = 31; scale 100) was evaluated on all 225 matched simulations. Mean
precision, recall and F1 were 0.824, 0.750 and 0.776; medians were 1.000, 1.000 and 0.889. Mean F1 was
0.626 at 0.5× and reached 0.830–0.835 at ≥3×. This mode retained full-k-mer sensitivity for many
high-diversity panels but was less robust than the 2bRAD primary mode across low-diversity and
near-clonal species.

##### Computational performance across 225 simulations and 15 species (Fig 8)

Computational performance was summarized from the 15-species simulation design rather than a single-species panel (Fig 8). Across the matched per-depth Strain2bScan/StrainScan runs, median wall time and peak RSS were 0.56 s and 0.059 GiB for Strain2bScan versus 4.79 s and 0.811 GiB for StrainScan. StrainGST required 18.66 s and 1.21 GiB per single-species sample because it k-merized the sample and searched species pan-genome databases. inStrain BAM profiling required a median 1.8 s but 18.4 GiB peak RSS; this timing excludes Bowtie2 alignment and is therefore not an end-to-end runtime. Database construction showed the same pattern across the 15 species panels, and multi-species profiling remained approximately flat in species count for Strain2bScan, whereas per-species comparator workflows scaled with the number of species searched. Projecting the measured sample-count gradient on the 55-species panel (3.06 s per sample at 10 samples falling to 2.56 s per sample at 200 samples; 31 s to 512 s total), and holding per-species comparator search costs at their measured per-sample values, gave a projected cohort-level wall-clock advantage of 121× at 10 samples and 146× at 200–500 samples. This projection extrapolates linear per-sample cost beyond the measured range and assumes unchanged panel composition; it is an engineering estimate, not a measured cohort benchmark.

##### Shotgun DNA mocks separate tools under host contamination (Fig 9)

Four ATCC shotgun mocks were profiled with Strain2bScan, StrainScan and inStrain in their own call units. In MSA-1002 at 99% host, Strain2bScan retained F1 1.0 and Bray–Curtis dissimilarity 0.302, whereas StrainScan and inStrain had F1 0.095 and 0.333 (Fig 9A,B). These are descriptive tool-specific contrasts, not pooled estimates. The host advantage did not extend to the clean mocks: at the 10⁻⁴ threshold, mean F1 across three replicates was 0.970 for MSA-1003, 0.611 for MSA-1005 and 0.721 for MSA-1007, against 0.889, 1.000 and 1.000 for StrainScan (Fig 9C). The MSA-1005 and MSA-1007 deficits were pure precision losses: recall was 1.000 with no false negatives in either mock, against 11–21 false-positive clusters per replicate, and inStrain is not plotted for those two mocks because its required dereplicated reference was not built for them (Fig 9C). Clean-mock accuracy is therefore composition-dependent and should be read as a scope limit on the shotgun mode, not as a host-contamination effect.

##### Real shotgun saliva shows dense calls but not denser strain-level host discrimination (Fig 10)

The complete PRJNA1131785 comparison used 32 whole-metagenome shotgun (WMS) libraries and their 32 gate-matched native 2bRAD partner libraries, drawn from the same eight subjects and four within-day timepoints as Figure 4, with the same original oral panel and gates (Supplementary Table S12). Full-depth WMS produced 2,487 strain-cluster calls (median 79 per sample) versus 1,368 native calls (median 35.5); 495 calls were shared (Fig 10A). Thus, 19.9% of WMS calls were present in native profiles and 36.2% of native calls were recovered in WMS. Unique calls were abundance-poor: WMS-only calls represented 80.1% of WMS calls but only 14.8% of WMS-detected sample fraction, whereas native-only calls represented 63.8% of native calls but 26.6% of native-detected sample fraction (Fig 10B).

Full-depth WMS also reproduced the saliva time-course analysis. WMS species and strain profiles gave subject PERMANOVA R² of 0.628 and 0.572, respectively, and leave-one-timepoint-out subject accuracy of 78.1% and 84.4%, versus 78.1% and 96.9% for the native libraries on the same original oral panel (Fig 10C,D). Thus, denser WMS calling did not produce stronger strain-level host discrimination than native 2bRAD. The ten top-ranked full-depth WMS species showed within-species strain-level subject PERMANOVA R² values of 0.49–0.72 (Fig 10E). Native accuracies differ between Figure 4 and Figure 10 because the two analyses used different references: Figure 4 profiles all 32 libraries against the species-first GTDB r226 Method1 panel (96.9% for both feature spaces), whereas Figure 10 retains the original 19-species oral panel for WMS/native comparability. Because sequencing depth, representation and host content differ, this is a modality-scope comparison rather than accuracy validation.

A second WMS sensitivity rerun used a complete-genome GTDB r226 oral panel matched to the GTDB selected79 species list. This broader panel generated 1,933 strain-cluster calls across all 32 libraries but did not improve host discrimination: subject R² was 0.070 for species and 0.048 for strain features, and leave-one-timepoint-out accuracy was zero (Supplementary Table S13). In contrast, the BcgI GTDB sensitivity panel gave strong subject associations for the same subjects (R² 0.782 species and 0.768 strain). Broad shotgun references therefore add calls but can also add sparse, unresolved features; input processing and panel scope (not reference breadth alone) determine real-sample host discrimination.

##### Real shotgun cohorts (Tables 5-8)

Public WGS cohorts showed application boundaries set by panel scope and sample type (Supplementary Table S14). A pregnancy multi-site subset produced 34 strain-cluster calls across five of six libraries, with saliva cluster-rich two-time-point descriptive profiles. Preterm vaginal/meconium libraries produced no strain calls because strain-marker evidence was sparse and panels were incomplete. Preterm-infant stool profiling detected weekly turnover with a generic panel and persistent *Bifidobacterium bifidum* LHCA82 with a cohort-specific panel. Six isolate WGS read sets recovered their expected panel units (6/6), but this was a panel/read compatibility result rather than independent classification.

A GTDB r226 rerun expanded the public-cohort panel to 18 target species (880 representative genomes; NCBI *Gardnerella vaginalis* represented by GTDB *Bifidobacterium vaginale*). At default shotgun gates, 11 of 22 libraries produced 54 strain-cluster calls; low-biomass gates increased this to 311 calls in 14 libraries, including all six PRJNA288562 pregnancy libraries, but no Gardnerella call (Supplementary Table S15). Species-level self-calls rose from 4/6 to 5/6 isolates, with *Bifidobacterium longum* remaining undetected. Default and low-biomass batches required 229 s and 180 s for 22 libraries, with 370 MiB peak RSS. Thus, broad GTDB references improved low-biomass detection and infant isolate compatibility but did not eliminate niche-coverage limits.

##### Strain2bScan resolves compartment- and host-specific strain structure in the rhesus macaque gut (Fig 11)

To test Strain2bScan in a host-associated, spatially structured community, we profiled a published rhesus macaque GI cohort [13] with a hybrid GTDB r226 plus study-MAG panel. The analysis set comprised 128 native BcgI 2bRAD-M libraries from four monkeys (two old, O1–O2; two young, Y1–Y2) sampled across five GI regions and two compartments (66 luminal and 62 mucosal samples; Fig 11A). The primary panel covered 18 prevalent species and combined 315 study MAGs with 164 GTDB r226 representatives. The complete analysis-set and panel metadata are summarized in Supplementary Table S16. 0.95 BcgI-Jaccard clustering retained 150 strain-cluster units after collapsing redundant GTDB and MAG genomes. Strain2bScan recovered at least one strain call in 72/128 GI samples (56.3%): 38/66 luminal and 34/62 mucosal samples, so 56 libraries (43.7%) returned no call at the shipped gates and are absent from every downstream sharing contrast (Fig 11B,I; Supplementary Table S2).

The hybrid-panel calls preserved GI spatial structure. In luminal libraries, 114 of 150 strain clusters were significantly enriched in LI relative to other regions after BH correction (Fig 11C,E). Because GI region also determines which species are present, this cluster-level enrichment mixes species-level biogeography with within-species cluster turnover and should not be read as evidence of strain-level niche partitioning independent of species; the clusters with the largest prevalence differences included *UBA4372 sp900543815* C5, *Cryptobacteroides sp000433355* C26 and *WG-1 sp900539665* C18. Among 31 matched mucosal–luminal site pairs, however, exact cluster-set Jaccard was low (median 0.053; Fig 11D), consistent with compartment-specific strain populations rather than simple matched transfer. Pairwise profiles showed the following contrasts in Figure 11G order: within-monkey dominant-cluster sharing 0.45; same-region cross-compartment sharing 0.20; same-age same-site sharing 0.17; old/young corresponding-site sharing 0.22; and between-region sharing 0.17. Old/young corresponding-site sharing was detectable in SI and LI but absent in the sparse E, K and S comparisons (Fig 11H). These patterns support compartment- and host-specific retention of 0.95 marker-cluster profiles but do not establish single-nucleotide-variant (SNV) or population-average-ANI (popANI) level strain identity or transmission. The sharing contrasts are also unweighted mean pairwise rates over 128 libraries from only four animals, so they describe this cohort's compartment and host structure rather than a population-level estimate, and no library is an independent replicate of its host.

#### Comparator scope

The executed strain-resolved comparators were StrainScan, StrainGST and inStrain. StrainPhlAn was not included in precision/recall/F1 benchmarking because it infers strain phylogeny and types rather than cluster abundance calls. Accuracies are descriptive within prespecified, tool-specific resolution spaces and are not pooled.

## 3. Discussion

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
into a practical route to strain-resolved microbiome analysis

**Positioning within the strain-typing landscape.** Strain2bScan is best understood as a
*representation* change to the reference-k-mer family rather than a new inference principle: it keeps
StrainScan's two-layer logic; cluster near-identical strains, then score samples on markers unique to a
cluster; but swaps the full k-mer set for the 2bRAD tag set, which is 50–100× sparser yet still
genome-wide and single-copy. That single change is what buys the two-to-three orders of magnitude in build
and profiling cost measured here (Fig 9–11), and it is orthogonal to the inference logic, so the accuracy
of the framework is preserved (equal precision, matched-or-higher recall). Relative to the other families,
the trade-offs are explicit. *Marker-gene SNP methods* (StrainPhlAn) reconstruct within-clade haplotypes
and can in principle exceed cluster resolution, but require sufficient depth over a fixed marker set and do
not natively serve the low-biomass or the native-2bRAD regime. *Sketch/containment estimators* (sylph)
are extremely fast at the species/genome-containment level but are not designed to resolve co-present
strains within a species at the cluster level. *Reference-k-mer methods* (StrainScan, StrainGE) sit
closest to Strain2bScan in what they claim, and the head-to-head against StrainScan on a common benchmark
is therefore the sharpest test: same genomes, same reads, each tool in its own cluster space. Strain2bScan
matched StrainScan's precision, exceeded its recall, and completed a species (*K. pneumoniae*) StrainScan
could not build; while being dramatically cheaper. A fuller comparison against StrainGE, sylph and
StrainPhlAn on identical inputs is the natural next benchmark; the framework and evaluation harness built
here are designed to accommodate it.

**Interpreting the head-to-head, and its caveats.** Three points bound the interpretation of Fig 8 and
Table 1. First, StrainScan is Linux-x86-only and was run under emulation on the Apple-silicon test
machine; its *wall-clock* is therefore an upper bound, which is why the profiling comparison is reported in
a same-environment ratio (an emulated `linux/amd64` build of Strain2bScan) rather than native-vs-emulated,
and why the build-time comparison is framed as an order-of-magnitude structural difference rather than a
precise multiplier. Even after discounting emulation by a generous ~10×, the build-cost gap (minutes-to-
tens-of-minutes and 8–28 GB, versus seconds and ≤0.4 GB) and the memory gap remain large and are structural
;  StrainScan's peak memory is set by the full-k-mer matrix, not by emulation. Second, each tool is scored
in *its own* cluster space; because the two tools cluster the same genomes slightly differently (e.g. 27 vs
30 clusters for *E. coli*), the precision/recall values are not paired at the level of individual clusters
but at the level of "was each truth strain's cluster detected"; the only fair comparison when two tools
define clusters independently, and the honest resolution unit for short reads. Third, the recall advantage
is concentrated at shallow depth and on minor co-present strains: at 10× both tools saturate, so the
practical benefit is the ability to recover the low-coverage tail at a given sequencing budget, consistent
with the low-biomass results of Part I. The one species StrainScan could not build under emulation
(*K. pneumoniae*, 47 genomes × 5.5 Mb) is an extreme illustration of the same build-cost problem rather
than a separate failure mode.

**Why cluster resolution is the right unit; and where it can be pushed.** Both tools resolve to clusters
of near-identical strains because short reads cannot separate genomes that share almost all of their
sequence; reporting a specific strain when the data support only a cluster would be over-claiming. The
cluster-to-genome ratio is a per-species property of genuine diversity: for diverse species (*C. acnes*)
clusters are essentially single strains, whereas for near-clonal *M. tuberculosis* a handful of clusters
is the honest ceiling, and this chapter confirms that resolving to clusters costs no precision even in
low-diversity species. The clearest algorithmic route to *sub-cluster* resolution; the main limitation
shared with all short-read callers; is to layer a within-cluster step on top of the occurrence-based
detection used here: for a called cluster, a per-locus overlap or non-negative regression over the SNP-
bearing tags of its members could apportion signal among within-cluster genomes when depth allows, without
disturbing the between-cluster uniqueness logic that guarantees precision.

**Reference incompleteness: solved in part, and the remaining frontier.** The chapter shows that reference
incompleteness (not the sparsity of the tag set) is the one factor that genuinely degrades strain
identification, because an incomplete genome's markers are a subset of a complete relative's and Jaccard
splits them. The `--containment` mode addresses the *clustering* half of this cleanly (Fig 4): it keeps
subset genomes with their complete relatives and restores precision and recall to near-baseline down to
~80–90 % completeness, and it removes the near-clonal *M. tuberculosis* fragmentation artifact. What
containment cannot do is recover markers that are simply *absent*; a strain represented only by a partial
assembly; nor undo contamination that injects foreign tags; below ~70 % completeness it therefore
converges with Jaccard, and because it merges more aggressively it trades a little resolution on complete
panels (hence opt-in). Making strain identification *more resistant* to incomplete references is a concrete
programme: (i) a **completeness-aware detection gate** that scales the unique-marker floor by each genome's
estimated completeness (or gates on a *fraction* of a cluster's available markers rather than an absolute
count), so genuinely incomplete strains are not gated out; (ii) a **best-quality-representative** marker
set per cluster, defining the cluster's markers from its most-complete member; (iii) **upstream
completeness/contamination estimation and decontamination** (CheckM2, GUNC) feeding the quality filter; and
(iv) **pangenome-based imputation** of missing markers from complete conspecifics. The irreducible case; a
strain whose only reference is a low-completeness, contaminated genome; is a data limit no clustering can
overcome.

**Panel design as a first-class determinant.** A recurring, practically important finding is that
strain-level performance on real, open-world communities depends as much on the reference panel as on the
algorithm. A generic pathogen panel with few genomes per species gave a null result on real saliva, because
real strains map uniformly across arbitrary clusters when the panel does not represent the niche's genuine
diversity; a genome-rich, niche-appropriate oral panel recovered the full individual-discrimination signal.
For deployment this means panel construction (niche-appropriate species, many genomes per species, quality-
filtered) is not a preprocessing detail but part of the method, and it is the main determinant of whether
strain resolution is achievable at all on a given sample type.

**The two modes as one method, and the Fast2bRAD-M tie-in.** A conceptual contribution of the chapter is
that the fast shotgun mode and the sensitive native-2bRAD mode are not two tools but two entry points to
one tag space: the shotgun mode is validated by the mock (20/20 at 0 % host) and by the saliva concordance
(its calls are a confirmed subset of the native-2bRAD calls), and the native mode extends the same method
into the regime where shotgun fails. Because the tags are identical to Fast2bRAD-M's, completing the
species layer so that species and strain calls come from a *single* 2bRAD digest; the species gate taken
from a broad Fast2bRAD-M database and strain resolution from the per-species panels; is a natural and
high-value extension, particularly for the native-2bRAD clinical regime where a single library would then
yield both community composition and strain-level detail.

.

## 4. Methods

### Overview

Strain2bScan applies two strain-resolution principles established for full-k-mer profilers [1]:
cluster near-identical strains, then score samples using markers unique to a strain or cluster.
It implements these principles in the sparse **2bRAD-tag** space rather than over full k-mer sets,
and uses Rust for speed and parallelism. The pipeline is: (i) digest reference genomes and sample reads into 2bRAD-tag markers; (ii) build,
per species, a within-species cluster database annotated with unique markers; (iii) profile a
sample by detecting present clusters from their unique markers and estimating their abundance;
(iv) at the community level, digest each sample once and match it against every per-species
database, gated by a species-level Layer-1 check.

### 2bRAD tag extraction

Type-IIB restriction enzymes cut on both sides of their recognition site, releasing a
fixed-length fragment (the 2bRAD tag, 25–33 bp depending on enzyme). Each of the 16 enzymes in
the Fast2bRAD-M table [7] is modelled as a set of anchored sequence patterns; literal motifs at
fixed offsets within the tag window, plus, for the three IUPAC-degenerate enzymes (BaeI, HaeIV,
Hin4I), single positions restricted to a base class; unanchored positions are unconstrained but
must be A/C/G/T, which excludes tags spanning ambiguity codes. Scanning every offset and testing
the anchors reproduces the enzyme's digestion sites. Only the forward strand is scanned: each
enzyme carries forward and reverse patterns that are exact reverse-complement pairs at its tag
length (the palindromic enzymes BplI, FalI and AlfI carry a single self-complementary pattern),
so one pass finds sites in either orientation. Digestion is therefore strand-invariant (digest(*S*) = digest(revcomp(*S*))) without scanning both strands and without doubling the
marker set; this is asserted for every enzyme by a regression test. Each tag is canonicalised (the lexicographically smaller of
the tag and its reverse complement) and hashed to a 64-bit integer marker (FNV-1a; genome and
sample tags use the same hash, so marker values are internally consistent). Two input modes
are supported: **BcgI only** for 2bRAD experimental libraries whose reads already are tags, or
a user-chosen enzyme set (`--enzyme all` for all 16) for in-silico digestion of conventional
shotgun reads, which enriches the marker set ~*n*-fold for *n* enzymes. Pooling several enzymes
requires care: ten of the sixteen emit 27 bp tags and their recognition sites genuinely coincide
(every AloI site with a C at offset 16 is also a BsaXI site, and a PpiI site as well if offset 19
is C; on 2 Mb of sequence 64 of 257 AloI sites are all three). A locus is therefore counted once
however many enzymes recognise it, deduplicating on (position, tag length) rather than on the
marker, since two enzymes of different tag lengths at the same offset cut genuinely different
loci. Counting per enzyme instead gives such a locus an apparent copy number of 2–3, and the
single-copy filter then discards it; a systematic 6–7% hole in multi-enzyme panels. For reference genomes
we retain only **single-copy** tags (occurring exactly once in the genome), following
StrainScan's and Fast2bRAD-M's use of single-copy markers for unbiased quantification.

### An alternative marker source: FracMinHash sketching

Everything downstream of extraction consumes only a set of 64-bit marker identities and their
per-sample counts; nothing in clustering, the search tree, detection or abundance refers to
restriction sites. Strain2bScan therefore accepts a second, purely computational marker source
(`--marker-source kmer`): every canonical *k*-mer (default *k* = 31) is hashed with the same
function used for tags, and kept iff its hash falls below 2^64 / *S* for a user-chosen scale *S*,
so approximately 1 / *S* of the *k*-mers survive. This is the FracMinHash rule, and like
restriction digestion (but unlike minimizers) it is *context-free*: whether a locus is selected
depends on that locus alone, never on its neighbours, so marker identity is stable across
genomes. The single-copy restriction, clustering, tree construction and both identification
layers are applied unchanged.

The two sources are not interchangeable in practice and are not offered as competitors. 2bRAD is
a wet-lab protocol that delivers markers directly from a mixed sample without assembly;
FracMinHash is an in-silico rule that needs assembled genomes for the reference side. The sketch
is therefore for shotgun analysis, not for native 2bRAD libraries.

What it buys is **density**. An enzyme panel offers 1, 2, 4 or at most 16 discrete steps; the
sketch scale is continuous. This matters because the Cluster Search Tree's internal nodes are
defined by intersection over a subtree minus the union of everything outside it, and are squeezed
from both sides as a panel grows: a marker absent from any one member of the subtree is lost from
the intersection, and the union to subtract only grows. The density-control measurements are reported in Results and Supplementary Table S22. Separate hash-implementation checks are described below.

The sketch implementation was verified to behave as FracMinHash rule requires. Marker count tracked 1 / *S* to within sampling noise across three decades of scale (ratios 0.995–1.008 relative to the unsketched set on *E. coli* K-12). The FNV-1a hash produced no collisions on the 989,962 distinct canonical 31-mers of a 1 Mb window, against approximately 2.7 × 10⁻⁸ expected for a uniform 64-bit hash. The apparent shortfall against genome length (4,523,995 markers from 4,641,622 windows) was entirely the single-copy filter removing the 30,274 multi-copy 31-mers, matching an independent count exactly.

### Reference database construction

**Within-species clustering.** For each species, genomes are grouped by single-linkage
hierarchical clustering at 0.95 marker-set similarity (0.05 distance), matching StrainScan's [1]
`hclsMap_95`. Single-linkage at threshold τ is exactly the connected components of the graph
whose edges join genome pairs with Jaccard ≥ τ, computed with union-find. For panels of ≤96
genomes we use exact all-pairs Jaccard on the tag sets; above that we estimate Jaccard from
bottom-*k* MinHash [15] sketches (*k* = 2000) of each genome's markers, which reduces the pairwise
cost from O(n²·m) to O(n²·k) with *k* ≪ *m* and yields partitions identical to exact on real
data (Results), without the multiple whole-genome alignments used by tools such as SibeliaZ [16]. Clusters are the finest reliable resolution unit: strains within one cluster
are too similar to separate from short reads.

**Containment clustering for uneven-completeness panels (`--containment`).** Jaccard penalises
incompleteness: an incomplete genome's markers are approximately a *subset* of a complete relative's,
so |A∩B|/|A∪B| falls below τ and the two spuriously split. The optional `--containment` mode instead
links on **max-containment**, |A∩B| / min(|A|,|B|), which stays ≈ 1 when one marker set is contained in
the other; the containment estimator used by Mash-screen [17] and sourmash [18] for uneven-completeness genomes.
It is exact for small panels; for large panels the intersection is estimated from the MinHash-sketch
Jaccard and the exact set sizes (|A∩B| = J·(|A|+|B|)/(1+J)), then divided by min(|A|,|B|). Because
max-containment ≥ Jaccard it merges at least as much, so it is opt-in (for reference sets of mixed
completeness) while the default stays Jaccard; the assembly-quality filter below is the
complementary first line of defence.

**Marker classification.** Within a species, each tag is labelled by its within-species
incidence; present in all clusters (*species-core*; detects the species, not strains), in one
cluster with ≥2 genomes (*cluster-specific*), in a single genome (*strain-specific*), or in
several but not all clusters (*shared-partial*). Cluster- and strain-specific tags are the
Layer-2 markers. These markers are derived from **all** tags of the species' genomes, not
from a pre-built species-unique database: species-unique markers (a genome compared against
genomes of *other* species) are computed for species detection and are orthogonal to
within-species strain structure. Each cluster's database is the union of its member genomes'
single-copy tags. A marker is *unique* to a cluster iff it is absent (**at any copy number**) from every other cluster's genomes. The weaker test (degree 1 over the single-copy sets alone)
mislabels a tag as unique when it is multi-copy, and therefore filtered, in another cluster while
still being reachable from that cluster's reads.

**Assembly-quality filtering.** Variable reference completeness biases Jaccard clustering
toward spurious splits: an incomplete genome's marker set is approximately a subset of its
complete twin's, so their Jaccard falls below 1 and they fail to cluster. Because CheckM [19] is
not run in-line, two dependency-free proxies computed from data already at hand are used;
contig count (`--max-contigs`), and single-copy tag count relative to the conspecific median
(`--min-tag-fraction`, a completeness proxy). Genomes far below the median are always flagged;
they are removed only when a threshold is set.

### Layer-2: detection and abundance

Sample reads are digested with the database's enzyme set (recorded in the database header) to
give per-marker counts *c*<sub>*m*</sub>. For cluster *j* with discriminating panel *U*<sub>*j*</sub>:

&nbsp;&nbsp;&nbsp;&nbsp; *N*<sub>*j*</sub> = |*U*<sub>*j*</sub>| &nbsp;(panel size), &nbsp;
*D*<sub>*j*</sub> = |{*m* ∈ *U*<sub>*j*</sub> : *c*<sub>*m*</sub> ≥ 1}|, &nbsp;
coverage<sub>*j*</sub> = *D*<sub>*j*</sub> / *N*<sub>*j*</sub>

**Depth-adaptive singleton policy.** Evidence is counted at a threshold *t*<sub>*j*</sub> that
depends on the estimated depth: *t* = 2 at or above 3 reads/tag, *t* = 1 below it. At high depth a
genuine marker is essentially never observed exactly once, so *c* = 1 is dominated by sequencing
error and is filtered, as in StrainScan. At low depth the reverse holds; under Poisson(λ) the
share of *detected* markers seen exactly once is λ/(e<sup>λ</sup> − 1), 78% at λ = 0.5; so a fixed
*c* ≥ 2 rule discards most of the signal precisely where signal is scarce. Sequencing errors
generate essentially random tags, which almost never coincide with one specific cluster's panel,
so admitting singletons there costs little specificity while the support floor still requires many
independent hits on that one panel.

**Detection.** A cluster is called present when support<sub>*j*</sub> = |{*m* ∈ *U*<sub>*j*</sub> :
*c*<sub>*m*</sub> ≥ *t*<sub>*j*</sub>}| ≥ 8 (`--min-support`) and coverage<sub>*j*</sub> ≥ 0.1
(`--min-coverage`). The support floor follows from the arithmetic of the marker space rather than
being chosen round: support tracks *N* · (1 − e<sup>−λ</sup>), and on 2bRAD both factors are small;
a discriminating panel is a few dozen tags (median 53 across a 419-cluster *C. acnes* panel), and a
strain at 5% of a sample sequenced to ~5× per tag sits at λ ≈ 0.27, where only ~24% of any panel
is observable, giving ~8 expected observations.

**Depth–breadth consistency.** A cluster is rejected when

&nbsp;&nbsp;&nbsp;&nbsp; coverage<sub>*j*</sub> / (1 − e<sup>−depth<sub>*j*</sub></sup>) &lt; 0.5 &nbsp;(`--min-consistency`)

Under Poisson sampling a genuinely present cluster at depth λ must show breadth 1 − e<sup>−λ</sup>,
so this ratio is ≈ 1 for a real cluster at any depth. It is ≈ *f* for a **shadow**, a cluster
called because the strain in the sample happens to carry a fraction *f* of its distinguishing loci,
so those markers appear at the sample strain's full depth across only *f* of the panel. No coverage
floor can separate the two, because a shadow and a genuinely rare strain have the same breadth and
differ only in depth: on a constructed shadow the spurious cluster showed breadth 0.350 against
0.392 for a genuinely present cluster at 0.4×, while their depths were 7.68× and 0.44×. Swept
synthetically, genuine clusters scored 0.949–1.018 across 0.3×–20× and shadows
0.200/0.300/0.495/0.691/0.897 at *f* = 0.2/0.3/0.5/0.7/0.9.

**Abundance.** Each called cluster's depth is the **zero-inclusive** mean count over its whole
discriminating panel, with the top 1% of non-zero observations winsorized to the 99th percentile:

&nbsp;&nbsp;&nbsp;&nbsp; depth<sub>*j*</sub> = (1/*N*<sub>*j*</sub>) Σ<sub>*m* ∈ *U*<sub>*j*</sub></sub> min(*c*<sub>*m*</sub>, κ<sub>*j*</sub>)

Both halves are load-bearing. Averaging over the whole panel (zeros included) is what keeps the
estimate proportional to true depth; an estimator restricted to *detected* markers (for example
their median) pins a rare cluster near 1 read/tag however rare it is, compressing the ratio between
an abundant and a rare cluster and flattening the whole composition. Winsorizing rather than
discarding, and taking the fraction of the *non-zero* observations rather than of the panel,
prevents the guard against collapsed repeats from deleting real signal when few markers are
detected. Because single-copy tags are one per genome copy, reads-per-tag cancels genome size, so
depth is proportional to cell (taxonomic) abundance and depth × *G*<sub>*j*</sub>; where
*G*<sub>*j*</sub> is the cluster's tag count; is proportional to DNA mass.

**Three abundance scopes** are reported, because per-species fractions cannot be concatenated into
a community composition:

| column | definition | denominator | interpretation |
|---|---|---|---|
| `abundance` | depth<sub>*j*</sub> / Σ<sub>*k* ∈ species</sub> depth<sub>*k*</sub> | this species | within-species split (primary) |
| `global_abundance` | depth<sub>*j*</sub> / Σ<sub>*k*</sub> depth<sub>*k*</sub> | clusters this run resolved | community composition, **cell** fraction |
| `sample_fraction` | depth<sub>*j*</sub> · *G*<sub>*j*</sub> / Σ<sub>*m*</sub> *c*<sub>*m*</sub> | all tag observations | share of the sequencing, **DNA** fraction |

The first two compose exactly; global_abundance<sub>*j*</sub> = species_abundance<sub>*s*(*j*)</sub>
× abundance<sub>*j*</sub>; so an externally computed species layer (for example Fast2bRAD-M's) can
be substituted for the species term. `sample_fraction` is the only column whose denominator is
fixed by the sequencing rather than by how well profiling went, and is therefore the only one
comparable *between* samples; the unclassified remainder is reported rather than hidden. Ground
truth stated as taxonomic abundance (as in the ATCC MSA standards) should be compared against
`global_abundance`, and truth stated as genomic DNA against `sample_fraction`; the two differ by
genome size, which spans >6× within a single mock community.

When no cluster passes, Strain2bScan reports the species as detectable but not strain-resolvable
with the given enzyme set.

### Multi-species profiling and species selection

For community samples, the reads are digested **once** into a shared set of tag counts, matched
against every per-species cluster database in parallel; the per-species marginal cost is a
hash-set lookup rather than a re-count. The marginal work of an additional species is one compact database
lookup/search, while total cost remains weakly dependent on panel content; throughput was approximately flat
over the tested 20–55-species range.

**Which species to strain-profile; the Layer-1 gate.** Strain markers are unique only *within* a
species, so a species absent from a sample can be spuriously hit by a present relative's shared
tags. Strain2bScan therefore decides per species from **absolute species-specific marker
evidence**, never relative abundance (which conflates community composition with sequencing
depth). Let *total* be the species-specific markers a species carries; tags unique to a single
species across the panel, the same tag space as the Fast2bRAD-M species layer; and *present* the
subset observed in the sample at count ≥ 2. The gate is

&nbsp;&nbsp;&nbsp;&nbsp; *r* = max(1 − e<sup>−λ<sub>*s*</sub></sup>, 0.25) &nbsp;(the reachable fraction of the panel)

&nbsp;&nbsp;&nbsp;&nbsp; *resolve_gate* = max(⌈*G*·*r*⌉, ⌈*f*·*total*·*r*⌉, *d*, 1), &nbsp; *detect_gate* = min(*d*, *resolve_gate*)

where λ<sub>*s*</sub> is the species' estimated per-tag depth, taken as the zero-inclusive mean
count over its species-specific markers; a quantity that does not presuppose the species passed
any gate, so the rule is not circular. Scaling by *r* is what keeps a fixed 200-marker bar from
being **unreachable by construction** in a low-input or high-host sample: at 0.05× depth only ~5%
of any panel is observable, so an unscaled floor files a genuinely present species as absent
however clean the data are. The scaling is clamped at 25% of the configured floor because an
unbounded version is self-cancelling; the observed count is itself proportional to *r*, so
*present* ≥ *G*·*r* reduces to *total* ≥ *G* at every depth, leaving *d* as the only real
threshold.

with an absolute floor *G* (`--min-species-markers`, default 200), a breadth fraction *f*
(`--min-species-marker-frac`, default 0) that scales the bar to each species' panel size, and a
low detection floor *d* (`--min-species-detect`, default 10). This yields three outcomes per
species: **strain-resolved** (*present* ≥ *resolve_gate*; Layer-2 runs), **detected but not
strain-resolvable** (*detect_gate* ≤ *present* < *resolve_gate*; reported at species level with its
observed marker breadth, no strain claim), or **absent**. The middle tier is the honest treatment
of a low-abundance species (present but too faint to support strain calls) rather than a binary
drop or an over-call. All inputs are computed by Strain2bScan from its own databases and a single
digest of the reads, so the gate needs no external abundance input; for open-world samples the
species presence call can instead be taken from an upstream Fast2bRAD-M step whose species
database is far broader than the strain panel.

**Gate calibration.** Gate calibration on the 55-species panel across normal and low (median
0.62×) depth, including the floor/breadth trade-off, is reported in Results (Fig S4).

### Cross-species restriction on quantification

Cluster-uniqueness is defined only *within* one species database, so a tag can be unique to a
cluster there and still occur in a congener's genomes. When that congener is co-present, its reads
land on the tag and inflate the cluster's depth. Panels routinely contain such pairs;
*S. aureus*/*S. epidermidis*, three streptococci and two lactobacilli in ATCC MSA-1002, and most
oral communities; so this is a systematic abundance error rather than a rare accident.

Under `multi-profile`, detection and depth are therefore restricted to markers that are specific
to their species **across the whole panel**, using the same species-degree index the Layer-1 gate
is built from; the two-congener mock quantifying this effect is reported in Results. The
proportion of markers excluded is
reported per run, and `--no-cross-species-filter` disables it for comparison. Single-species
`profile` carries no such information and cannot apply it; a database on its own knows nothing
about the rest of the panel.

### Ported StrainScan layers, and why neither is the default

Both stages of StrainScan's [1] resolution framework are implemented and selectable, so the
architectural choice can be tested rather than asserted. Neither is default, on measurement.

**Layer-1; Cluster Search Tree (`--layer1 cst`).** A strictly binary hierarchy is built above the
clusters; each node stores the markers core to its subtree and absent from every genome outside it.
The descent prunes a whole subtree on one test and, at a leaf, pools the markers of every ancestor
whose sibling branch was never entered, which lets a leaf with too few markers of its own
be called at all. `--layer1` defaults to **`auto`**, which reads off the database whether a tree can
help *here*: descend only if some cluster falls below the support floor (the only case pooling can
change an outcome) **and** some internal node carries enough markers to pool. Whether a tree helps
is a property of the panel, not of the software, so the decision is made per database and printed
with the counts behind it; on the dense *C. acnes* panel this default disables the tree (Results).

**Layer-2; joint non-negative ElasticNet (`--layer2 enet`).** A design matrix over the *shared*
markers, which the unique-only estimator discards, fitted jointly across co-present clusters. It
can in principle resolve a cluster whose tag set is contained in a relative's; one with no unique
markers at all, invisible to the flat path. Its measured accuracy cost on identical detections,
and the structural collinearity that causes it, are reported in Results.

### Implementation

Strain2bScan is written in Rust with no required third-party runtime dependencies. Data-parallelism (genome digestion, sketch
construction, the pairwise similarity scan, read digestion) uses scoped `std` threads
(`STRAIN2BSCAN_THREADS`; default = all cores).

**Database.** Sparse: per cluster, the set of marker hashes it carries, plus an inverted
marker → cluster-degree index and the enzyme set in the header. A dense strain × marker matrix
reaches tens of GB at real panel sizes.

**Digestion hot path.** Allocation-free end to end. Enzyme scanning is case-insensitive, so
sequences are read directly from the input buffer with no upper-cased copy per read (this also
handles soft-masked reference genomes correctly); canonicalisation chooses the orientation by
comparing the forward strand against its reverse complement one base at a time and hashes the
winner in place, with no reverse-complement buffer; counts land directly in a hash map with no
intermediate vector per sequence. Because marker keys are `u64`, the maps use an inlined FxHash
rather than the default SipHash; marker *values* are unchanged (FNV-1a of the canonical tag), so
only in-memory bucket assignment differs and databases remain readable across versions.

**I/O.** FASTA and FASTQ are streamed, plain or gzipped, with decompression piped through `gzip`
so the zero-dependency property is preserved. Peak memory is one batch rather than the whole file,
which is what makes multi-GB samples tractable.

### Benchmarking

#### Overview

All simulated reads were generated with ART [20] using `art_illumina -p -l 250 -m 600 -s 150`; this
250 bp paired-end configuration includes the ART Illumina quality-error model and was used for every
primary simulation. Reference panels were restricted to complete or near-complete genomes unless stated
otherwise. Detection metrics use cluster-set precision, recall and F1 in each tool's own reference or
call space; abundance error uses Bray–Curtis dissimilarity or L2 distance against sequence-abundance
truth. Timing used the resource manager or `/usr/bin/time` and reports wall-clock time and maximum
resident set size.

#### 2bRAD versus 16S rRNA gene reference panels

For the 15-species motivation analysis, ~50 genomes per species were obtained from NCBI through ENA and
restricted to CheckM [19] completeness ≥ 97%, contamination ≤ 5% and assembly level Complete
Genome/Chromosome. Whole-genome distance used bottom-3000 canonical 21-mer MinHash; 2bRAD distance used
BcgI tags built by Strain2bScan; 16S rRNA gene distance used the longest barrnap [21] 16S rRNA gene, HMMER [22] alignment
and 21-mer Jaccard. Mash [15] distances were converted with
D(J) = −ln(2J/(1+J)), and per-species Spearman correlations against whole-genome distance used 95% CIs
from 500 genome subsamples.

#### Native and shotgun ATCC DNA mock communities

The four ATCC whole-cell mocks were MSA-1002 (20 even strains), MSA-1003 (20 staggered strains),
MSA-1005 and MSA-1007 (six strains each). A combined reference tree contained 28 species and up to six
genomes per species (164 genomes), including the ATCC strain and up to five high-quality conspecific
decoys per species; genomes were clustered at 0.95 similarity with `--containment`. Native BcgI used the
BcgI tree; shotgun used the all-enzyme tree. Strain2bScan used default gates (`--min-support 8`,
`--min-coverage 0.1`, `--min-abundance 0`, `--min-consistency 0.5`). Shotgun StrainScan 1.0.14 [1] used
per-species databases in a `linux/amd64` container. inStrain 1.9.1 [14] used Bowtie2 [23] alignments,
sorted BAM files and skani [24]-dereplicated references at 98% ANI. Genome-level calls required breadth
≥ 0.5 and reference popANI ≥ 0.99999; abundance was normalized and detection thresholded at 10⁻⁴.
Supplementary Fig S6 shows the non-dereplicated control. Mock species-to-ATCC-strain mappings are in
Supplementary Table S1.

#### Real saliva time-course

Native BcgI 2bRAD and paired whole-metagenome shotgun (WMS) saliva from PRJNA1131785 comprised eight subjects and four
within-day timepoints. Libraries were profiled against the original oral panel (19 oral-commensal
species, up to 25 genomes/species; henceforth the original oral panel) with species gates of 20 panel-specific markers and two detected species markers and call
gates of two supporting markers and 0.01 coverage. Strain- and species-level cross-species matrices used
`sample_fraction`; within-species analyses used within-species relative abundance. Bray–Curtis
dissimilarities were tested by PERMANOVA with 4,999 unconstrained label permutations (seed 42) [25];
libraries were treated as exchangeable units, so the resulting R² is a library-level between-host fraction
and is not adjusted for the repeated-measures design. Host assignment used
leave-one-timepoint-out 1-nearest-neighbour classification, and subject-aware cluster bootstrap with
20,000 resamples provided uncertainty. Full-depth paired comparisons used all 32 WMS/native pairs.

#### Reference-scope sensitivity panel

To test whether the primary saliva result depended on reference breadth, we rebuilt BcgI
panels matched to a shared sensitivity list of 79 species. Species were selected from the archived
saliva species-abundance table at species level using abundance >= 0.01% and prevalence >= 0.8
(>=80% of the 32 libraries); no strain-level metric entered this selection. The GTDB-derived build is
the GTDB selected79 panel. The other build used genomes from the Human Reference Oral Microbiome
(HROM) catalog [12], not HOMD; legacy safe identifiers in archived outputs retain the
`HOMD__HROM_...` prefix, but their genome paths and metadata identify HROM. GTDB r226 provided
3,072 matched genomes across 198 species; HROM provided 255 matched species clusters across 153
species databases. Each GTDB/HROM species group was clustered at 0.95 Jaccard with BcgI tags, and the 32
native saliva libraries were reprofiled with the same species and strain gates as above.
Host discrimination used the same PERMANOVA and leave-one-timepoint-out nearest-neighbour
metrics as the primary saliva analysis.

For the WMS sensitivity rerun, complete GTDB r226 genomes matching the saliva selected79 species list
were linked, capped at 50 genomes per GTDB species group and clustered at 0.95 with the recommended
14-enzyme set. The resulting 32 WMS libraries were profiled with the same release and call gates as the
shotgun simulations; native BcgI sensitivity used the separate BcgI-tag panel described above.

For public-cohort sensitivity, an 18-target GTDB r226 panel was selected with up to 50 representative
genomes per canonical species (880 genomes total). Each species was clustered with the recommended
14-enzyme set at 0.95. The 22 public libraries were profiled under both default gates and low-biomass
sensitivity gates (minimum support 2, minimum coverage 0.01, two detected species markers), and
isolate compatibility was scored at the expected-species level.

#### Species-first real-sample panels

For primary real-sample GTDB analyses, species lists were defined before strain-panel construction
from Fast2bRAD-M species abundances. A species entered the panel if its abundance reached 0.01% in at
least 50% of samples and GTDB r226 supplied at least two genomes. GTDB letter-suffixed species groups
were retained as separate species-level groups, and genomes were capped at 20 per group with balanced
selection across groups. This species-first construction with the 20-genomes-per-species cap is the
primary real-sample panel (henceforth the Method1 cap20 panel); Supplementary Table S2 records its
composition for each dataset. Native BcgI saliva analyses used this rule; the resulting saliva panel
contained 4,138 genomes across 301 multi-genome species DBs. The monkey hybrid panel used the 18
prevalent species from the original study-MAG panel and combined 315 study MAGs with 164 GTDB r226
representatives (up to 20 GTDB genomes per species). All hybrid genomes were clustered together with
BcgI at 0.95 Jaccard, collapsing redundant GTDB and MAG genomes into 150 final strain clusters.
Profiling used the same BcgI species and strain gates as the corresponding native analyses.

#### Simulation pool and comparator workflows

A fixed 15-species pool containing 15–50 complete or near-complete NCBI genomes per species was used for
single-species and multi-species simulations. Single-species samples contained 2, 3 or 5 co-present strains
from the same or different 0.95 clusters at per-strain depths of 0.5, 1, 3, 5 and 10×, with five replicates
per cell (2,025 samples). Multi-species samples mixed approximately 18 species across three community depth
gradients (60 samples). Truth tables recorded genome accession and 0.95-cluster assignment. Supplementary
Table S7 enumerates the single-species design.

A GTDB r226 simulation sensitivity rerun selected up to 50 representative genomes per canonical species,
balancing across GTDB letter-suffixed species groups; the rerun targeted the 15 historical simulation species and the executed GTDB panel contained 750 representative genomes (LEDGER record G02); the panel-generation snapshot was later overwritten by the 18-species/880-genome public-cohort snapshot, so the per-genome manifest is not independently released. Reads
were regenerated with ART using the same 2/3/5-strain, 0.5–10× and five-replicate design and profiled in
the recommended 14-enzyme space (the primary NCBI-pool enzyme ladder included all 16 enzymes; the GTDB rerun used the recommended 14-enzyme subset). The 1,900 runs matched by species, strategy, strain count, replicate and
depth to the historical simulation were compared with paired bootstrap differences (10,000 resamples,
seed 42). Source paths for all selected GTDB genomes were verified against the archived `GTDBr226_reference_genome_path_list.txt` in the paper repository (tag `results-simplified-2026-12-17`).

For the matched comparator experiment on the primary NCBI-derived pool, Strain2bScan databases were built with `--enzyme all --similarity 0.95` (the supported 16-enzyme ceiling) and samples were profiled with `profile` or `multi-profile --enzyme all` using default depth-adaptive gates. StrainScan
v1.0.14 [1] clustered the same genome pool independently and was run in a `linux/amd64` Docker container.
Because clustering differs, each tool was scored against truth genomes mapped to its own clusters. The
matched subset contained 225 intended single-species entries; 204 produced StrainScan final reports and 21
were scored as absent final reports in the failure-aware sensitivity. Multi-species analyses used 12
samples, and absent StrainScan species reports were treated as no detection.

StrainGST 1.3.9 [2], the reference-search component of StrainGE, used default k = 23, StrainGE's
near-subset removal and 0.90 Jaccard reference clustering. One species-level pan-genome database was built
for each panel. Each sample was k-merized once and searched against every relevant species database; calls
used StrainGST score ≥ 0.02. Accuracy was mapped through StrainGE's 0.90-reference clusters. Wall time
summed sample k-merization and all species searches; peak RSS was the maximum across those stages.

inStrain 1.11.0 [14] aligned reads to full species genome pools with Bowtie2 and scored genomeCoverage
detections at coverage ≥ 0.1 and breadth ≥ 0.05 after mapping references to truth 0.95 clusters. Profiling
runtime used the same matched simulation set.

#### FracMinHash marker mode

The optional k-mer marker mode was benchmarked with k = 31 and FracMinHash scale 100. Species databases
were clustered from the same genome pool at 0.95 similarity, and all 225 matched single-species samples were
profiled with `--marker-source kmer`. Calls were scored against truth strains mapped to the k-mer-mode
0.95 clusters.

#### Computational profiling

The 225-sample matched simulation set was used for runtime and memory summaries. Strain2bScan/StrainScan
same-container comparisons report median wall time and peak RSS by depth for the 189 completed matched pairs.
StrainGST reports 225 samples as the sum of sample k-merization and species searches. inStrain reports 225
quick-profile runs from sorted BAM files; Bowtie2 alignment was not included in this stage. Database-build cost
was summarized across the 15 species panels. Multi-species throughput used 55 real species panels and the
projection described in Results. Timings were measured on a 16-core arm64 Apple Silicon workstation
(51 GB RAM); Strain2bScan ran natively on arm64 with `STRAIN2BSCAN_THREADS` at its default (all cores),
whereas StrainScan, StrainGST and inStrain ran in `linux/amd64` containers under host emulation
(Table 2). The database-build comparison is therefore a cross-platform engineering benchmark rather than a
like-for-like algorithmic timing. Memory values are binary units throughout (1 MiB = 2²⁰ bytes;
1 GiB = 2³⁰ bytes).

#### Metrics and mock scoring

For primary mock comparisons, precision, recall and F1 use abundance ≥ 10⁻⁴; AUPR summarizes the
threshold-free abundance ranking. Abundance error is Bray–Curtis dissimilarity or L2 distance, and
corresponding similarities are reported as one minus dissimilarity. All mock metrics are evaluated at
0.95-cluster resolution for Strain2bScan/StrainScan and 98%-ANI dereplicated genome references for inStrain.
StrainGST uses its own 0.90-reference space. Metrics were therefore not pooled across tools.

#### Rhesus macaque GI spatial cohort

The final real-cohort application reanalyzed the published rhesus macaque GI spatial cohort [13]. Briefly,
Hou et al. sampled four *Macaca mulatta* (two 20-year-old and two 8-year-old animals) across five GI
regions and paired luminal/mucosal compartments under institutional animal ethics approval. Luminal-content
shotgun libraries used MagPure Soil DNA extraction, Vazyme ND617-02 library preparation and MGISEQ-T7
sequencing. Mucosal and blood tissue 2bRAD-M libraries used CretMag DNA extraction and sequencing by
Qingdao OE Biotech; air, instrument and skin controls were processed in parallel. The primary Strain2bScan
analysis set contained 128 native BcgI libraries (66 luminal and 62 mucosal); 20 body-control libraries were
retained for contamination-control summaries but not included in GI call-rate calculations. Public sequence
data are under NGDC BioProject PRJCA052625.

Clean native BcgI libraries contained 32-bp tags. Because macaque gut species are under-represented in
public references, we built a niche-matched panel from the 1,677-MAG study catalogue. Species were
retained when the original study supplied at least 11 non-redundant MAGs recovered from at least 11
samples; the 18 species meeting this GI prevalence/abundance criterion contributed 315 MAGs. Genomes were
clustered within species at 0.95 Jaccard similarity and per-species BcgI databases represented 303
strain-cluster units. Cross-species marker filtering retained 29,162 of 30,008 markers. Libraries were
profiled with `--enzyme BcgI --min-species-markers 20 --min-species-detect 2 --min-support 2 --min-coverage 0.01 --min-consistency 0.5`.
GI, luminal, mucosal and control summaries used the same gates. LI-enrichment screening required peak LI
prevalence >= 0.3 and region specificity >= 0.8.

For mucosal/luminal tests, luminal and mucosal samples were matched within monkey, GI region and GI
position. Missing strain-cluster values were represented as zero, and within-species global-abundance
compositions were compared with two-sided Wilcoxon signed-rank tests followed by Bonferroni correction.
The 66 luminal libraries were also profiled from processed shotgun reads in the same BcgI marker space.
Species and strain-call concordance used Jaccard distances; dominant clusters were compared only where both
modalities detected the species.

Targeted bile-acid SRM data were acquired by UHPLC–MS/MS in negative MRM mode with internal-standard
calibration in the original study. We reprocessed 44 vendor WIFF-derived mzML files from the original
study's institutional archive; SHA-256 checksums and the public-deposition manifest are in
`monkey_spatial_148/bileacid_mzml_manifest.txt` and
`monkey_spatial_148/zenodo_package_manifest.tsv`. mzML metadata identified an ABI/SCIEX WIFF source,
Analyst acquisition software and ProteoWizard `pwiz_Reader_ABI` v3.0.24360 conversion. Because the converted
transition labels were generic and did not retain the vendor compound mapping, features were interpreted at
precursor-class resolution: LCA-like (Q1 375), dihydroxy (Q1 391), cholate-like (Q1 407) and
conjugated/high-mass. A vendor transition-name mapping, if supplied, can restore individual compound names
within these classes. HUMAnN pathway abundance tables were screened for butyrate/SCFA, propionate, lactate,
mixed-acid, sialic-acid, N-acetyl-sugar, fucose/rhamnose and glucarate pathways. In LI luminal samples
(23 with BA and 26 with functional profiles), strain composition and BA or functional composition were
residualized against monkey identity and LI position before Spearman correlation. Benjamini–Hochberg FDR was
estimated separately for 219 × 4 BA tests and 219 × 14 pathway tests. Displayed associations were selected
from BH-significant rows by absolute ρ to illustrate distinct precursor classes and pathway programs; the
complete BA and pathway results are reported separately. These associations are ecological and do not assign
pathway genes to individual strain clusters.

#### Strain-sharing rates

Pairwise strain sharing was computed only among samples with at least one species-level call and used the
same gate-filtered 0.95 cluster calls as the preceding analyses. For each sample pair, species detected in
both samples formed the denominator, following the strain-sharing-rate framework used in epidemiological
microbiome studies [26,27]. A species contributed to the primary dominant-cluster rate when its
highest-within-species-abundance cluster label was identical in both samples. A species contributed to the
secondary any-cluster rate when at least one cluster label was shared; this secondary metric is more
sensitive to multi-strain coexistence but less conservative. Exact merged labels (for example,
`C0|C1|C2`) were considered shared only when the identical label occurred in both samples.

Saliva comparisons comprised 496 pairs from 32 native BcgI libraries (eight subjects and four within-day
timepoints) and contrasted same-subject between-timepoint pairs with between-subject pairs. Rhesus GI
comparisons comprised 8,128 pairs from 128 spatial libraries. Groups distinguished within-monkey
adjacent-position, within-monkey mucosal/luminal, between-monkey same-age same-site and old/young
corresponding-site comparisons. O1/O2 were 20-year-old animals and Y1/Y2 were 8-year-old animals. Differences
between prespecified groups used 10,000 pair-level bootstrap resamples with seed 20261105. Because samples
are nested within subjects or monkeys, these intervals describe pairwise-rate variability rather than
independent-host inference. Sharing of a 0.95 marker-cluster label is not, without SNV or popANI
validation, evidence of strain identity at nucleotide resolution.

#### Public real-metagenome cohorts and isolate-derived panels

To supplement the controlled analyses, we profiled representative paired-end WGS subsets from four
public BioProjects: PRJNA288562 (pregnancy saliva/vagina/distal-gut time series), PRJNA1517970 (preterm
vaginal and meconium metagenomes), PRJNA1191223 (preterm-infant stool time series) and PRJNA1191225
(preterm-infant isolate WGS). The 22 run accessions, SRA spot/base counts, mean read lengths, instruments, sample roles and generic-panel outcomes are enumerated in `realworld_cohort_benchmark/public_run_manifest.tsv`. These were exploratory application subsets selected to test multi-site
stability, low-biomass specificity and isolate-derived strain recovery; they were not complete
epidemiological cohorts. Reads were supplied directly to Strain2bScan as paired FASTQ without an external host-removal or trimming step; the tool's own streaming I/O and marker-count gates were used as described above. For the generic-panel screen we used the existing 20-species MSA database in
`all`-enzyme mode with `--min-species-markers 20 --min-species-detect 2 --min-support 2
--min-coverage 0.01 --min-abundance 0`. PRJNA288562 analyses used subject T23 at gestational days 84 and
273 for all three body sites. PRJNA1517970 analyses used three vaginal, three meconium and one negative
extraction-control library.

For cohort-specific compatibility testing, six PRJNA1191225 isolate read sets were assembled with SPAdes 4.3.0 [28]
(`--isolate`, 8 threads). Three *E. coli* assemblies were clustered at 0.95 similarity into three
resolvable units; one assembly each from *B. longum*, *B. breve* and *B. bifidum* was built as a
single-genome species database. Panels used `--enzyme recommended`. All six isolate read sets were then
profiled with the cohort panel using `--min-species-markers 50 --min-species-detect 3 --min-support 2
--min-coverage 0.01 --min-abundance 0`. Because these reads also generated the assemblies, the 6/6
self-recovery is a panel/read compatibility check, not an independent classification benchmark. P08
W1–W3 metagenomes were profiled with the same cohort panel using `--min-species-markers 20
--min-species-detect 2` and otherwise the gates above. Timings were measured on a local Apple Silicon
workstation; full command lines and per-sample outputs are provided in the `realworld_cohort_benchmark` release folder.
To avoid reference mismatch in PRJNA1517970, we built a body-site-oriented panel from 13 species commonly
representing vaginal, neonatal-gut and meconium communities: *Bifidobacterium adolescentis*,
*Cutibacterium acnes*, *Enterococcus faecalis*, *Escherichia coli*, *Gardnerella vaginalis*,
*Lactobacillus gasseri*, *Lactobacillus jensenii*, *Prevotella bivia*, *Staphylococcus aureus*,
*Staphylococcus epidermidis*, *Streptococcus agalactiae*, *Streptococcus mitis* and *Streptococcus
mutans*. We used up to six RefSeq or ATCC genomes per species (74 genomes across the 13 species; two *S. mitis* genomes were
available). Databases were built with `--enzyme recommended` and profiled with the same thresholds as the
generic-panel screen. To test behaviour when a true strain is absent from the panel, we also built three
leave-one-isolate-out *E. coli* databases, each containing only the other two *E. coli* assemblies plus
the three Bifidobacterium controls, and profiled the held-out isolate reads.

### Extended algorithmic detail, data structures and complexity

The subsections above summarise the pipeline; the following give the algorithmic detail, data
structures and complexity in full, as implemented in the Rust source (`src/`).

#### Type-IIB tag model and enzyme patterns

Each type-IIB restriction enzyme recognises a short, partially degenerate motif and cleaves a fixed
distance to either side, releasing a tag of constant length. An enzyme is modelled as a triple
(*upstream gap*, *anchored pattern set*, *downstream gap*): for BcgI the excised fragment is 32 bp with a
central `CGA…TGC`-type recognition anchor and *N*-runs on either flank; the sixteen enzymes of the
Fast2bRAD-M table differ in tag length (25–33 bp) and anchor. Digestion scans every offset of a sequence
and tests the anchor set; because type-IIB sites are palindromically constrained, providing both the
forward and reverse anchor patterns lets a single left-to-right pass over one strand recover the tags that
would be produced from both strands, which halves the work and (importantly) yields exactly one canonical
marker per site rather than the two-fold-inflated set an explicit both-strand scan produces (the earlier
both-strand workaround was retired for this reason, ~3.5× fewer, correct-length markers). For conventional
shotgun input the union of a chosen enzyme set is applied (`--enzyme all` uses all sixteen), enriching the
marker yield ~*n*-fold for *n* enzymes; for native BcgI 2bRAD input the single BcgI pattern is used, because
the reads already are BcgI tags.

#### Canonicalisation and hashing

Every tag is reduced to a single 64-bit integer *marker* by (i) taking the lexicographically smaller of
the tag and its reverse complement (the *canonical* form, so a tag and its complement collide), and (ii)
hashing that canonical string with FNV-1a. Genome tags and sample-read tags pass through the identical
canonicalisation and hash, so marker values are internally consistent across the reference database and any
sample; comparison and counting are then exact integer-set operations. Using a 64-bit hash rather than the
raw 2·*L*-bit packed sequence keeps the marker width constant across enzymes (tag lengths differ) and lets
every downstream structure be a hash set or hash map keyed by `u64`; the collision probability at the
marker counts used here (10⁴–10⁶ per species) is negligible.

#### Single-copy filtering

For reference genomes only *single-copy* tags (those occurring exactly once in the genome) are retained,
following the practice of StrainScan and Fast2bRAD-M. Multi-copy tags carry copy-number rather than
presence/absence information and would bias both clustering (a repeat expansion inflates set overlap) and
abundance estimation (a repeat contributes disproportionate counts); dropping them makes every retained
marker a clean presence/absence locus. Sample reads are *not* single-copy-filtered; a marker's observed
count in a sample is the quantity of interest; but detection thresholds are stated in tag (marker) units
throughout.

#### Within-species clustering: single-linkage, union-find, and MinHash acceleration

Genomes of a species are grouped by their marker sets. Two genomes are joined if their similarity meets a
threshold τ = 0.95 (distance ≤ 0.05); the clusters are the connected components of the resulting graph,
i.e. **single-linkage** clustering, computed with a union-find (disjoint-set) structure in near-linear
time in the number of edges. Single-linkage at threshold τ is exactly the transitive closure of the
"similar-enough" relation, which is the correct semantics here: a chain of pairwise-near-identical genomes
should share a cluster even if its endpoints are not themselves within τ.

The default similarity is the **Jaccard index** of the two marker sets, *J*(A,B) = |A∩B| / |A∪B|. For
panels of ≤ 96 genomes the tool computes exact all-pairs Jaccard directly on the tag sets, at cost
O(*n*²·*m̄*) for *n* genomes of mean marker-set size *m̄*. Above that size it estimates Jaccard from
**bottom-*k* MinHash sketches** (*k* = 2000): each genome's marker set is reduced to its *k* smallest hash
values, and *J* is estimated as the fraction of shared values in the union of the two sketches' bottom-*k*.
This lowers the pairwise cost to O(*n*²·*k*) with *k* ≪ *m̄*, and on the real panels used here yields
partitions *identical* to exact Jaccard (verified on the *P. copri* panel, which reproduces StrainScan's own
112→51 clustering). Sketch construction is O(*n*·*m̄*) once, parallel across genomes.

The resulting clusters are the finest resolution the data support: strains within one 0.95 cluster share
almost all of their markers and cannot be separated from short reads. All accuracy is therefore evaluated
at cluster resolution (ground-truth strains mapped to their clusters), which is the honest unit of claim
for any short-read strain caller.

#### Containment clustering for uneven-completeness panels

Jaccard penalises incompleteness. If genome B is an incomplete assembly of the same strain as complete
genome A, its marker set is approximately a subset of A's, so |A∩B| ≈ |B| but |A∪B| ≈ |A|, giving
*J* ≈ |B|/|A|; which falls below τ as soon as B is materially smaller than A, spuriously splitting the two
into different clusters. The consequence is not merely coarser clustering: the shared markers, now present
in *two* clusters, are demoted from *cluster-specific* (discriminating) to *shared-partial*
(non-discriminating), so reads from the complete strain match *both* fragments, injecting false positives
and missing calls (Fig 4A).

The optional `--containment` mode replaces Jaccard with **max-containment**,

&nbsp;&nbsp;&nbsp;&nbsp; *C*(A,B) = |A∩B| / min(|A|,|B|),

which stays ≈ 1 when one marker set is contained in the other and so keeps the incomplete genome clustered
with its complete relative; the merged cluster's marker set is the *union* of its members, so the complete
member supplies the markers the incomplete one lacks and the discriminating tags are preserved (Fig 4A).
This is the containment estimator used by Mash-screen and sourmash for genomes of uneven completeness. It
is exact for small panels; for large panels the intersection is recovered from the sketch-estimated Jaccard
*Ĵ* and the exact set sizes via |A∩B| = *Ĵ*·(|A|+|B|)/(1+*Ĵ*), then divided by min(|A|,|B|). Because
*C* ≥ *J* always, containment merges at least as aggressively as Jaccard and can coarsen clusters on
already-complete panels; it is therefore opt-in (recommended for reference sets of mixed completeness),
with the default remaining Jaccard complemented by the assembly-quality filter.

#### Marker classification and the database

Within a species, each tag is labelled by its incidence across the species' clusters: present in **all**
clusters (*species-core*; identifies the species, not a strain), in exactly **one** cluster of ≥ 2 genomes
(*cluster-specific*), in a **single genome** (*strain-specific*), or in **several but not all** clusters
(*shared-partial*). Cluster- and strain-specific tags are the Layer-2 markers; formally, a marker is
*unique* to a cluster iff it occurs in exactly one cluster. These labels are derived from the
incidence of *all* of the species' single-copy tags, not from any pre-built "species-unique" database:
species-unique markers (a genome compared against genomes of *other* species) are computed separately, for
species detection (Layer-1), and are orthogonal to within-species strain structure.

The database is stored as a **sparse strain × marker table** with the enzyme set in the header and an
**inverted index** from each unique marker to the single cluster that owns it. Profiling therefore reduces
to streaming a sample's markers through the inverted index and incrementing per-cluster counters; the
per-marker work is a single hash lookup.

#### Layer-1: which species to strain-profile

Strain markers are unique only *within* a species, so a species that is absent from a sample can be hit
spuriously by shared tags of a present relative. Species selection is therefore made on **absolute
species-specific marker evidence**, never on relative abundance (which conflates community composition with
depth). Let *total* be the number of species-specific markers a species carries (tags unique to that
species across the panel; the same tag space as the Fast2bRAD-M species layer) and *present* the subset
observed in the sample at count ≥ 2. The gate is

&nbsp;&nbsp;&nbsp;&nbsp; *resolve_gate* = max(*G*, ⌈*f* · *total*⌉),&nbsp;&nbsp;&nbsp; *detect_gate* = min(*d*, *resolve_gate*),

with an absolute floor *G* (default 200), a breadth fraction *f* (default 0) that scales the bar to each
species' panel size, and a low detection floor *d* (default 10). This produces three outcomes per species:
**strain-resolved** (*present* ≥ *resolve_gate*; Layer-2 runs), **detected but not strain-resolvable**
(*detect_gate* ≤ *present* < *resolve_gate*; reported at species level with its observed marker breadth,
no strain claim), or **absent**. The middle tier is the honest treatment of a low-abundance species (present but too faint for a strain claim) rather than a binary drop or an over-call. The breadth term *f*
is scale insurance: on the panels used here *f* = 0 (the shipped default) already gives species precision
1.0, but as a panel grows large enough for a fixed floor to be outrun by cross-species leakage, a small
*f* (≈ 0.02) restores precision by raising the bar in proportion to panel size, where large-panel leakage
concentrates.

#### Layer-2: strain detection and abundance

Within each strain-resolved species, a cluster is **called present** iff at least *N* of its unique markers
are observed at count ≥ 2 (default *N* = 10, in tag units; the full-k-mer StrainScan floor of ~1240 k-mers
is inappropriate for the ~50–100× sparser tag set). Using *only* unique markers makes detection immune to
the shared-marker cross-talk that would otherwise let a greedy set-cover over a large conspecific panel
strip shared markers and starve true strains. Each present cluster's **relative abundance** is estimated
from the *median* sample count over its detected unique markers; robust to repeat and contamination
outliers, and less prone than a joint regression over shared markers to mis-attributing signal between very
similar co-present strains; a non-negative Elastic-Net solver over the marker×cluster incidence matrix is
also provided for users who prefer a regression estimate. Calls are then filtered by a minimum coverage
fraction of their unique markers (`--min-coverage`, default 0.1; suppresses spurious detection of large,
similar clusters whose absolute unique-marker count clears the floor at a tiny coverage fraction) and a
minimum relative abundance (0.02), and renormalised. When no cluster passes, the species is reported as
detectable but not strain-resolvable at the given enzyme set.

#### Complexity and the community-scale argument

Let *n* be genomes per species, *m̄* the mean single-copy marker count, *S* species, *N* samples, and *R*
the reads per sample. **Building** a species database costs O(*n*·(genome length)) to digest, O(*n*·*m̄*)
to sketch, and O(*n*²·*k*) to cluster; dominated in practice by digestion, and independent across species
(embarrassingly parallel). **Profiling** one sample against one species costs O(*R*·*L*) to digest the
reads into markers once, plus O(#markers) hash lookups against the inverted index. The decisive point is
the *community* cost. A full-k-mer tool has no shared per-sample representation across species, so it pays
the sample-side count once *per species*: total ≈ *N × S ×* (k-mer count + search). Strain2bScan digests
each sample **once** into a shared marker multiset and matches it against every species' inverted index at a
marginal cost *ε* of a hash-set intersection: total ≈ *N × (digest + S·ε)*. Because *ε* ≪ (k-mer count),
the ratio grows with *S*; an *S*-fold structural advantage confirmed empirically at 46–105× across the
three measured community sizes (Fig 8D) and reproduced in the head-to-head, where StrainScan, lacking a
multi-species mode, must run each community sample once per species and so pays 100–398 s per sample versus
1–9 s for a single Strain2bScan pass.

#### Implementation and determinism

Strain2bScan is written in Rust with **no third-party dependencies**. data-parallelism (genome digestion,
sketch construction, pairwise clustering, read digestion) uses scoped `std` threads
(`STRAIN2BSCAN_THREADS`, default = all cores). All hashing is deterministic (fixed FNV-1a seed) and
clustering is order-independent (union-find over a symmetric edge set), so a given database and reads
produce identical output across runs, thread counts and platforms; verified here by cross-checking the
native arm64 binary against a `linux/amd64` build of the same source, which produced identical cluster
calls on the benchmark samples.

## 5. Figure legends

### Main figures

**Figure 1. Strain2bScan overview and depth–breadth quality control.** **(A)** Reference construction: type-IIB (2bRAD) digestion into single-copy 25–33 bp tags, within-species clustering at 0.95 Jaccard, marker classification (core, cluster-specific or strain-specific) and the resulting cluster × marker database, built once per species panel. **(B)** Digest-once profiling: a native BcgI 2bRAD-M library or an in-silico-digested shotgun library is reduced once, then species gating, cross-species marker restriction, cluster detection on unique markers, depth–breadth consistency filtering and abundance estimation are applied; the marginal cost of another species is one panel search. **(C)** Depth–breadth consistency: the observed-breadth curve separates a genuine low-depth strain (0.44×, breadth 0.39) from a partial-marker shadow (7.7×, breadth 0.35).

**Figure 2. 2bRAD tags track genome-wide strain distance; 16S rRNA genes do not.** **(A)** Per-species Spearman correlation (95% CI) between whole-genome strain distance and 2bRAD-tag or 16S rRNA gene distance across 15 complete/near-complete genome panels; 2bRAD median 0.94 versus 16S median 0.36. **(B)** Rank–rank scatter panels for all 15 panels, ordered from lowest to highest 16S concordance; 2bRAD follows the diagonal whereas 16S forms off-diagonal horizontal bands. Horizontal red shading marks the rank of each tied 16S-distance value and is a visual guide, not a fitted line.

**Figure 3. Native BcgI 2bRAD-M across four ATCC DNA mocks.** **(A)** MSA-1002 host-DNA ladder (0, 90, 95, 99 and 99.9% human DNA). F1 (blue) was 1.00, 0.98, 1.00 and 1.00 at 0–99% host DNA and 0.10 at 99.9%; Bray–Curtis similarity (orange) was 0.65–0.76 at 0–99% and 0.07 at 99.9%. The shaded band marks the detection floor, so 99% host DNA is the upper bound of reliable native calling. **(B)** MSA-1002 DNA-input titration (0.001, 0.01, 0.1 and 1 ng): F1 0.31, 0.62, 0.95 and 1.00, with the 0.001-ng point below detection. **(C)** Clean mocks MSA-1003/1005/1007, three replicates each. F1 was 0.76–0.82 for MSA-1003, 1.00 for all three MSA-1005 replicates and 0.67–1.00 for MSA-1007; Bray–Curtis similarity ranged 0.75–0.91, and the dashed line marks the 0.90 reference. **(D)** MSA-1002 species composition at 0% versus 99% host DNA against truth. Species-level colour keys correspond to the ATCC strain identifiers listed in Supplementary Table S1.

**Figure 4. Real saliva contains individual-specific strain signatures with the species-first GTDB panel.** **(A,B)** Bray–Curtis PCoA of species-level and strain-level profiles coloured by subject (R² = 0.774 and 0.721). **(C)** Per-species strain-level subject R² for the 15 highest-R² species among the 110 species meeting the prevalence gate (at least ten present samples and at least two clusters); the dashed line marks whole-community strain signal. **(D)** Species-level versus strain-level Bray–Curtis distances. **(E)** Within-subject versus between-subject strain-profile distances. **(F)** Leave-one-timepoint-out subject classification; the dotted line marks chance accuracy (1/8). **(G,H)** Dominant-cluster and any-shared-cluster rates for pairwise saliva comparisons; TP = timepoint, and denominators were species with calls in both samples. Thirty-two native BcgI 2bRAD-M libraries from eight subjects sampled four times in one day were profiled against the species-first GTDB r226 Method1 cap20 panel (185 species; up to 20 genomes per species).

**Figure 5. Accuracy across the complete 2,025-sample single-species simulation pool.** **(A)** Per-species mean accuracy (n = 2,025), with the dashed line marking the overall mean. **(B)** Mean score across per-strain depth; the shaded band is the 95% interval. **(C)** Mean F1 by different-cluster versus same-cluster design. Strain2bScan was evaluated on all 2,025 ART error-modelled shotgun simulations from 15 species, followed by in-silico 2bRAD digestion. Median precision, recall and F1 were 1.000; mean precision, recall and F1 were 0.890, 0.846 and 0.862. Mean F1 increased from 0.786 at 0.5× to 0.888 at 10×. Panel B uses a truncated axis to resolve depth-dependent recall; panels A and C use full 0–1 axes. Underlying per-species and by-depth values are in Supplementary Tables S8 and S9, and failure-aware sensitivity is in Supplementary Table S10.

**Figure 6. The 2bRAD enzyme set is a marker-density and recall control.** **(A)** Species-median precision, recall and F1 across the cumulative enzyme ladder; the axis is truncated at 0.25 to separate the curves, and all values are printed at the plotted points. **(B)** Median strain-specific marker yield on a logarithmic axis, annotated with the cluster count resolved at each enzyme level. On 225 matched simulations per enzyme level (1,125 sample-level predictions across 15 species), increasing enzymes from 1 to 14 raised median strain-specific markers from 816 to 12,298 while median cluster count stayed at 19. Median precision/recall/F1 improved from 0.667/0.333/0.500 to 1.000/1.000/1.000; four enzymes reached median precision 1.000 and F1 0.667. This is an in-silico design experiment, not a native wet-lab library benchmark.

**Figure 7. Matched 225-sample simulation comparison.** **(A–C)** Single-species precision, recall and F1 across per-strain depth for Strain2bScan, StrainScan, StrainGST and inStrain. Strain2bScan and StrainScan use 0.95 clusters, StrainGST uses 0.90 references and inStrain uses full genome pools mapped to truth 0.95 clusters; accuracy is not pooled across these units. StrainGST remained accurate at 0.5× because its 0.90 reference space retained more separate low-divergence references. **(D)** Paired mean differences (Strain2bScan minus StrainScan) with 95% confidence intervals for completed-run recall, completed-run F1 and failure-as-absence recall; the dashed line marks zero difference.

**Figure 8. Computational performance and scalability.** **(A)** Median per-sample profiling wall time across per-strain depth. **(B)** Median peak memory (RSS) across per-strain depth. **(C)** Database-build wall time across the 15 species panels. **(D)** Multi-species community profiling wall time at low, medium and high species richness, annotated with the StrainScan/Strain2bScan ratio. Strain2bScan remained faster and lighter than StrainScan across matched per-depth runs. StrainGST included sample k-merization and species searches. inStrain points show BAM profiling only and exclude Bowtie2 alignment.

**Figure 9. Shotgun DNA mocks separate tools under host contamination.** **(A)** MSA-1002 host-DNA ladder: F1 for Strain2bScan, StrainScan and inStrain. **(B)** The same ladder scored by Bray–Curtis similarity. **(C)** Clean mocks MSA-1003/1005/1007, mean of three replicates; "not run" marks mocks for which the dereplicated reference required by inStrain was not built. **(D)** MSA-1002 species abundance recovery at 99% host DNA. At 99% host, Strain2bScan retained F1 1.0 and Bray–Curtis similarity 0.698, whereas StrainScan and inStrain had F1 0.095 and 0.333; on the clean mocks Strain2bScan reached mean F1 0.970, 0.611 and 0.721 against StrainScan 0.889, 1.000 and 1.000. These are descriptive tool-specific contrasts, not pooled estimates.

**Figure 10. Full-depth paired saliva WMS reanalysis.** **(A)** Native versus WMS strain-cluster calls per library, with point area proportional to shared calls. **(B)** Within-modality partition of detected sample fraction: WMS-only calls represented 80.1% of WMS calls but only 14.8% of WMS-detected sample fraction; native-only calls represented 63.8% of native calls but 26.6% of native-detected sample fraction. **(C)** Full-depth WMS and native subject structure, shown by species and strain PERMANOVA R². **(D)** Leave-one-timepoint-out subject accuracy; the dotted line marks chance (1/8). **(E)** Within-species strain-level subject R² for the top ten full-depth WMS species.

**Figure 11. Strain2bScan resolves compartment- and host-specific strain structure with a hybrid GTDB+MAG rhesus panel.** **(A)** Distribution of 128 GI libraries across four rhesus macaques and five GI regions (region codes E, K, S, SI and LI follow the source cohort metadata; LI = large intestine). **(B)** Hybrid-panel species-call prevalence for the ten most prevalent of 18 species in luminal and mucosal libraries. **(C)** Representative LI-enriched strain clusters. **(D)** Paired mucosal–luminal strain-cluster Jaccard across matched sites. **(E)** Prevalence difference (LI minus other luminal regions) for strain clusters significant after BH correction. **(F)** Regional prevalence of the same representative clusters. **(G)** Mean dominant-cluster sharing for prespecified rhesus GI comparisons; cross-compartment contrasts pair different monkeys from the same GI region, one luminal and one mucosal sample. **(H)** Old/young corresponding-site dominant-cluster versus any-shared-cluster rates by GI region and compartment; "no pairs" marks site pairs absent from the cohort. **(I)** Number of libraries with strain calls by monkey. Exact label sharing describes 0.95 marker-cluster resolution, not SNV/popANI-validated strain identity or transmission.

### Supplementary figures

**Figure S1. Reference-completeness optimization with Jaccard and containment clustering.** **(A)** Mechanism by which an incomplete genome becomes a Jaccard outlier and maximum containment merges it with its complete relative. **(B)** Median precision and **(C)** median recall across 14 resolvable species after reference degradation under Jaccard versus opt-in containment clustering, with near-clonal *M. tuberculosis* shown as an inset series.

**Figure S2. ATCC MSA-1002 DNA-input titration uses native BcgI 2bRAD-M reads.** Native-input species precision and recall are shown for 0.001, 0.01, 0.1 and 1 ng DNA in the original 62-species species-level analysis; precision was 1.0, 0.01-ng recall was 0.95, and recall was complete at 0.1 ng and above. This titration is not directly comparable with the Figure 3 164-genome, 0.95-cluster primary benchmark.

**Figure S3. Cost of unified-database expansion (20- versus 28-species combined tree).** **(A)** F1 and **(B)** Bray–Curtis similarity for MSA-1002 titration points and MSA-1003 replicates on the 20-species (open) and 28-species (filled) trees. MSA-1002 is unchanged by tree expansion; MSA-1003 has one lower-threshold replicate on the larger tree, confining cost to the approximately 1× marker-depth noise floor.

**Figure S4. Layer-1 gate calibration uses the 55-species panel.** Species precision and recall are plotted against the breadth term `--min-species-marker-frac` at the default marker floor (200) for normal (A) versus low depth (B), with the marker floor relaxed from 200 to 50 in panel A; dashed curves are the floor-50 runs. The shaded band in both panels marks the breadth range below 0.065 that contains the selected gate.

**Figure S5. Strain2bScan versus StrainScan on three StrainScan-curated reference sets.** **(A)** Accuracy, **(B)** profiling time and **(C)** peak memory. Both tools that completed reached precision 1.0. Strain2bScan exceeded StrainScan recall for *A. muciniphila* (0.93 versus 0.24) and *P. copri* (0.94 versus 0.90), and completed near-clonal *M. tuberculosis* with recall 0.25 in 0.89 s, whereas StrainScan did not complete (DNF).

**Figure S6. inStrain requires a dereplicated reference (MSA-1002 shotgun).** The non-dereplicated 164-genome reference inflates false positives; 98%-ANI dereplication restores precision to 0.97, recall to 0.97 and F1 to 0.99.

## 6. Tables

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

**Table S5. Saliva host discrimination with expanded GTDB and HROM reference panels.** This controlled reference-scope sensitivity analysis is separate from the primary Figure 4 run. The same 32 native BcgI saliva libraries were profiled against GTDB species databases and HROM species-cluster databases matched to 79 species selected from the species-level saliva abundance table (abundance >= 0.01% and prevalence >= 80%). The primary Figure 4 panel is the separate species-first GTDB r226 Method1 cap20 panel defined in Supplementary Table S2 (374 candidate saliva species, 310 matched GTDB targets, 4,138 genomes capped at 20 per species) and is the default strain-resolution reference for the primary saliva analysis. PERMANOVA R² uses Bray–Curtis distances and subject as the grouping factor; LOO is leave-one-timepoint-out 1-nearest-neighbour host classification.

| Panel | Level | Features | PERMANOVA R² | p value | LOO accuracy |
|---|---|--:|--:|--:|--:|
| GTDB selected79 | Species | 76 | 0.7818 | 0.0002 | 0.9688 |
| GTDB selected79 | Strain/cluster | 293 | 0.7675 | 0.0002 | 1.0000 |
| HROM selected79 | Species | 62 | 0.7000 | 0.0002 | 0.8125 |
| HROM selected79 | Strain/cluster | 618 | 0.6837 | 0.0002 | 1.0000 |

**Table S6. Selected Prevotella and Rothia strain profiles in the reference-scope comparison.**
Only species with >= 10 present samples and >= 2 clusters are shown. R² is within-species
strain-profile association with host identity; q is BH correction within each panel.

| Panel | Species | Present samples | Clusters | R² | p | q |
|---|---|--:|--:|--:|--:|--:|--:|
| HROM | *Rothia mucilaginosa* cluster HROM_0004 | 10 | 7 | 0.5018 | 0.0024 | 0.0029 |
| HROM | *Rothia aeria* cluster HROM_0198 | 15 | 4 | 0.6187 | 0.0002 | 0.0003 |
| HROM | *Prevotella melaninogenica* cluster HROM_0976 | 25 | 21 | 0.6801 | 0.0002 | 0.0003 |
| HROM | *Prevotella nigrescens* cluster HROM_0997 | 21 | 13 | 0.4605 | 0.0002 | 0.0003 |
| HROM | *Prevotella intermedia* cluster HROM_1000 | 14 | 6 | 0.6824 | 0.0002 | 0.0003 |
| HROM | *Prevotella nanceiensis* cluster HROM_1004 | 29 | 11 | 0.5409 | 0.0002 | 0.0003 |
| HROM | *Prevotella baroniae* cluster HROM_1017 | 30 | 10 | 0.5354 | 0.0002 | 0.0003 |
| HROM | *Prevotella oris* cluster HROM_1026 | 28 | 50 | 0.4531 | 0.0002 | 0.0003 |
| HROM | *Prevotella pleuritidis* cluster HROM_1032 | 22 | 7 | 0.5246 | 0.0002 | 0.0003 |
| HROM | *Prevotella loescheii* cluster HROM_1160 | 24 | 15 | 0.4742 | 0.0002 | 0.0003 |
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

## 7. References

1. Liao H, Ji Y, Sun Y. **High-resolution strain-level microbiome composition analysis from short reads.**
   *Microbiome* 2023; 11:183.
   doi:10.1186/s40168-023-01615-w.
2. van Dijk LR, Walker BJ, Straub TJ, *et al.* **StrainGE: a toolkit to track and characterize
   low-abundance strains in complex microbial communities.** *Genome Biology* 2022; 23:74.
   doi:10.1186/s13059-022-02630-0.
3. Truong DT, Tett A, Pasolli E, Huttenhower C, Segata N. **Microbial strain-level population structure
   and genetic diversity from metagenomes.** *Genome Research* 2017; 27(4):626–638. doi:10.1101/gr.216242.116.
4. Shaw J, Yu YW. **Rapid species-level metagenome profiling and containment estimation with sylph.**
   *Nature Biotechnology* 2025; 43(8):1348–1359 (published online 2024). doi:10.1038/s41587-024-02412-y.
5. Wang S, Meyer E, McKay JK, Matz MV. **2b-RAD: a simple and flexible method for genome-wide
   genotyping.** *Nature Methods* 2012; 9(8):808–810. doi:10.1038/nmeth.2023.
6. Sun Z, Huang S, Zhu P, *et al.* **Species-resolved sequencing of low-biomass or degraded microbiomes
   using 2bRAD-M.** *Genome Biology* 2022; 23:36. doi:10.1186/s13059-021-02576-9.
7. Huang S. **Fast2bRAD-M: high-performance Rust reimplementation of the 2bRAD-M microbiome profiling
    pipeline.** Software, https://github.com/HuangShiLab/Fast2bRAD-M.
8. Kim Y, Acharya S, van Dijk LR, Alfonsetti D, Gromko Z, Azimzadeh PN, Dodson KW, Gerber GK, Hultgren SJ, Earl AM, Berger B, Gibson TE. **Longitudinal profiling of low-abundance strains in microbiomes with ChronoStrain.**
   *Nature Microbiology* 2025; 10(5):1184–1197.
   doi:10.1038/s41564-025-01983-z.
9. Luo RS, Kille B, Vaughan EE, Clark JR, Maresso AW, Nute MG, Treangen TJ. **Strainify: strain-level microbiome profiling for low-coverage short-read metagenomic datasets.**
   *bioRxiv* 2025; 2025.10.10.681738 (preprint).
   doi:10.1101/2025.10.10.681738.
10. Sahil R, Jain M. **Benchmarking of reference-based tools for strain-level resolution of plant microbiome.**
   *Molecular Ecology Resources* 2026; 26(7):e70197.
   doi:10.1111/1755-0998.70197.
11. Ghadermazi P, Emerson JB, Olm MR. **ZipStrain enables rapid and precise strain-resolved metagenomics.**
   *Genome Biology* 2026. doi:10.1186/s13059-026-04391-6.
12. Cha JH, Kim N, Ma J, Lee S, Koh G, Yang S, *et al.* **A high-quality genomic catalog of the human
    oral microbiome broadens its phylogeny and clinical insights.** *Cell Host & Microbe*
    2025; 33(11):1977–1994.e8. doi:10.1016/j.chom.2025.10.001.
13. Hou S, Jiang Y, Zhang D, Xu Z, Li Y, Liu X, Zhang H, Zhang J, Zhai Q, Zhang C, Wang X, Huang S.
    **A high-resolution spatial model of the primate gut microbiome defines niche-specific functions and
    host-adapted microbial metabolism.** *Gut Microbes* 2026; 18(1):2748153.
    doi:10.1080/19490976.2026.2748153.
14. Olm MR, Crits-Christoph A, Bouma-Gregson K, Firek BA, Morowitz MJ, Banfield JF. **inStrain profiles
    population microdiversity from metagenomic data and sensitively detects shared microbial strains.**
    *Nature Biotechnology* 2021; 39(6):727–736. doi:10.1038/s41587-020-00797-0.
15. Ondov BD, Treangen TJ, Melsted P, *et al.* **Mash: fast genome and metagenome distance estimation using
   MinHash.** *Genome Biology* 2016; 17:132. doi:10.1186/s13059-016-0997-x.
16. Minkin I, Medvedev P. **Scalable multiple whole-genome alignment and locally collinear block
    construction with SibeliaZ.** *Nature Communications* 2020; 11:6327.
    doi:10.1038/s41467-020-19777-8.
17. Ondov BD, Starrett GJ, Sappington A, *et al.* **Mash Screen: high-throughput sequence containment
   estimation for genome discovery.** *Genome Biology* 2019; 20:232.
   doi:10.1186/s13059-019-1841-x.
18. Brown CT, Irber L. **sourmash: a library for MinHash sketching of DNA.** *Journal of Open Source
   Software* 2016; 1(5):27. doi:10.21105/joss.00027.
19. Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW. **CheckM: assessing the quality of
    microbial genomes recovered from isolates, single cells, and metagenomes.** *Genome Research*
    2015; 25(7):1043–1055. doi:10.1101/gr.186072.114.
20. Huang W, Li L, Myers JR, Marth GT. **ART: a next-generation sequencing read simulator.**
    *Bioinformatics* 2012; 28(4):593–594. doi:10.1093/bioinformatics/btr708.
21. Seemann T. **Barrnap: basic rapid ribosomal RNA predictor.** Software, https://github.com/tseemann/barrnap.
22. Eddy SR. **Accelerated profile HMM searches.** *PLoS Computational Biology* 2011; 7(10):e1002195.
    doi:10.1371/journal.pcbi.1002195.
23. Langmead B, Salzberg SL. **Fast gapped-read alignment with Bowtie 2.** *Nature Methods* 2012;
    9(4):357–359. doi:10.1038/nmeth.1923.
24. Shaw J, Yu YW. **Fast and robust metagenomic sequence comparison through sparse chaining with skani.**
    *Nature Methods* 2023; 20(11):1661–1665. doi:10.1038/s41592-023-02018-3.
25. Anderson MJ. **A new method for non-parametric multivariate analysis of variance.** *Austral Ecology*
    2001; 26(1):32–46. doi:10.1046/j.1442-9993.2001.01070.x.
26. Beghini F, Pullman J, Alexander M, *et al.* **Gut microbiome strain-sharing within isolated village
    social networks.** *Nature* 2025; 637(8044):167–175.
    doi:10.1038/s41586-024-08222-1.
27. Heidrich V, Fackelmann G, Ricci L, *et al.* **Strain transmission links human microbiomes along the
    oral-gut axis and across cohabiting individuals.** *Cell Press Blue* 2026; 1(3):100034.
    doi:10.1016/j.cpblue.2026.100034.
28. Bankevich A, Nurk S, Antipov D, *et al.* **SPAdes: a new genome assembly algorithm and its
    applications to single-cell sequencing.** *Journal of Computational Biology* 2012; 19(5):455–477.
    doi:10.1089/cmb.2012.0021.
