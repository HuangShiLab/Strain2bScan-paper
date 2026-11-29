# GTDB r226 primary reference benchmark ledger

| ID | Task | Dependency | State | Acceptance evidence |
|---|---|---|---|---|
| G00 | Lock project frame and persist execution ledger | none | done | `PROJECT_FRAME.md` committed locally; HPC copy synchronized |
| G01 | Pin and rebuild current Strain2bScan release on HPC | G00 | done | HPC source `0dec9dc`; binary SHA256 `8b3e515dd64e9869717fd6e36b2f4197e4adf8f7fcb3dc1fb948997dc1eb5295` |
| G02 | Map 15 simulation species to GTDB r226 genomes and select <=50 per canonical species | G01 | done | HPC `reference/gtdb_simulation_panel_manifest.tsv`; 750 genomes, 50/species, 0 broken links |
| G03 | Build GTDB all-enzyme per-species cluster databases | G02 | done | HPC job 4528251 completed in 1:09; 15 cluster DBs plus member tables |
| G04 | Generate deterministic GTDB single-species simulation reads | G03 | doing | Resumable generation reached 143 libraries before thread-count increase; current HPC job 4528449; profile dependency job 4528450 |
| G05 | Generate deterministic GTDB multi-species simulation reads | G02 | todo | 60 samples at low/medium/high depth |
| G06 | Profile simulations and summarize accuracy | G04/G05 | todo | persample, by-species, by-depth and by-strategy tables with runtime and checksums |
| G07 | Build/run GTDB WMS saliva 32-library workflow | G01 | doing | Full-genome selected79 all-enzyme DB build completed by job 4528362; serial profile was replaced by four-chunk array job 4528406 (8 libraries/chunk) |
| G08 | Build/run GTDB public-cohort workflow | G01 | done | HPC job 4528335 completed; valid full-genome 18-target GTDB panel; default 54 calls/11 positive libraries; low-biomass 311 calls/14 positive libraries; 4/6 and 5/6 isolate species self-calls |
| G09 | Controlled comparison to NCBI/custom primary outputs | G06-G08 | todo | design-matched comparison tables; no cross-marker-space comparison |
| G10 | Update manuscript methods/results/tables and pass release checks | G09 | todo | claim check, figure manifest, monkey output verification, diff check, DOCX render |

Legend: `todo`, `doing`, `done`, `blocked`. This ledger is the execution memory;
update it immediately after each task unit.
