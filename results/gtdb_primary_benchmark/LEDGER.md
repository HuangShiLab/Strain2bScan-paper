# GTDB r226 primary reference benchmark ledger

| ID | Task | Dependency | State | Acceptance evidence |
|---|---|---|---|---|
| G00 | Lock project frame and persist execution ledger | none | done | `PROJECT_FRAME.md` committed locally; HPC copy synchronized |
| G01 | Pin and rebuild current Strain2bScan release on HPC | G00 | done | HPC source `0dec9dc`; binary SHA256 `8b3e515dd64e9869717fd6e36b2f4197e4adf8f7fcb3dc1fb948997dc1eb5295`; all 3,902 selected FASTA links verified against `GTDBr226_reference_genome_path_list.txt` |
| G02 | Map 15 simulation species to GTDB r226 genomes and select <=50 per canonical species | G01 | done | HPC `reference/gtdb_simulation_panel_manifest.tsv`; 750 genomes, 50/species, 0 broken links. Note: this path was later overwritten by the 18-species/880-genome public-cohort snapshot, so the original 15-species/750-genome manifest is not independently released. |
| G03 | Build GTDB all-enzyme per-species cluster databases | G02 | done | HPC job 4528251 completed in 1:09; 15 cluster DBs plus member tables |
| G04 | Generate deterministic GTDB single-species simulation reads | G03 | done | HPC job 4528449 generated 2,050 libraries; 40/450 `same_k5` configs impossible; manifest-glob repair and reconciliation under job 4528758 |
| G05 | Generate deterministic GTDB multi-species simulation reads | G02 | doing | HPC job 4528953; previous run exposed a missing script entrypoint and generated no files |
| G06 | Profile simulations and summarize accuracy | G04/G05 | done | Jobs 4528966/4528967 completed; 2,050 single-species and 60 multi-species profiles scored |
| G07 | Build/run GTDB WMS saliva 32-library workflow | G01 | done | Array job 4528412 completed; 32 libraries, 1,933 calls; broad GTDB full-genome panel gave low host R2 (species 0.0699, strain 0.0483) versus native BcgI GTDB (0.782/0.768), so this is a negative real-WMS reference-scope result |
| G08 | Build/run GTDB public-cohort workflow | G01 | done | HPC job 4528335 completed; valid full-genome 18-target GTDB panel; default 54 calls/11 positive libraries; low-biomass 311 calls/14 positive libraries; 4/6 and 5/6 isolate species self-calls |
| G09 | Controlled comparison to NCBI/custom primary outputs | G06-G08 | done | 1,900 design-label-matched simulation runs compared; WMS compared with native BcgI in the same GTDB selected79 species scope; public GTDB rerun summarized separately by gate |
| G10 | Update manuscript methods/results/tables and pass release checks | G09 | done | Results/Methods/Tables S16–S18 updated; assemble, claim check, figure manifest, monkey verification, diff check and DOCX generation passed |

Legend: `todo`, `doing`, `done`, `blocked`. This ledger is the execution memory;
update it immediately after each task unit.
