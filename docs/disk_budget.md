# Disk budget and cleanup list

Set by the PI on 2 Nov 2026: **50 GB total for the project's added storage** (raised from 20 GB for `~/scfm_models`), "to ensure we are not shortchanging ourselves". Track what can be deleted; **clean up when the paper is ready, not before.** Nothing below is to be deleted until then.

Counted against the budget: `~/scfm_models`, the scFM virtual environments, `data/yeast`, and anything new (DREAM5, fine-tuning, later jobs). Pre-existing project data (`data/perturbseq`, `data/beeline`, M3D, etc.) and `results/` are listed for information and are not counted. Machine: one 954 GB NVMe, 311 GB free on 2 Nov (66% used).

## Counted (2 Nov 2026, 21:50)

| Location | Size | Contents | Deletable when the paper is ready? |
|---|---|---|---|
| `~/scfm_models/step3` | 5.7 GB | frozen step-3 extraction (scPRINT arms A/B, R1, scGPT, controls, K562 step 3); SHA-256 manifest in `results/scfm_step3/` | No: the scored inputs; keep until the repository tag, then recomputable (about 1.5 GPU-hours) |
| `~/scfm_models/smoke_out` | 2.7 GB | step-2 smoke-test outputs | **Yes** (superseded by step 3) |
| `~/scfm_models/scprint` | 1.5 GB | scPRINT checkpoints (medium-v1.5 222 MB; large-v1, small-v1) | Re-downloadable; keep while fine-tuning runs |
| `~/scfm_models/step4_scoring`, `step4_k562` | 1.0 GB + 0.5 GB | derived scoring exports (BEELINE, K562) | **Yes** after the final numbers are archived (re-exportable by `analysis/scfm_score_export.py`) |
| `~/scfm_models/raw` | 0.9 GB | downloaded raw count matrices (GEO) | Re-downloadable; keep until K562/BEELINE inputs are archived |
| `~/scfm_models/scgpt_human` | 0.2 GB | scGPT whole-human checkpoint | Re-downloadable |
| `~/scfm_models/step2`, `lamin_*` | 0.2 GB | gene maps, leakage audit, lamin instances | Keep (small; the audit is cited) |
| `~/venvs/scfm` | 7.1 GB | scGPT environment (torch 2.6, CUDA) | **Yes**, rebuildable from the install notes in `docs/STATUS.md` |
| `~/venvs/scfm_alt` | < 0.01 GB | scprint 2.2.0 environment (links) | Keep |
| `data/yeast` | 2.1 GB | Kemmeren deleteome and series matrices (never scored; verdict 1) | **Yes** if the yeast test is dropped; keep if DREAM5/yeast follow-up goes ahead |

Total counted: about 22 GB of 50 GB.

## Not counted, for information

| Location | Size | Note |
|---|---|---|
| `results/` | 27 GB (gitignored) | largest: `clr_logpt_test` 7.5 GB; `baselines_k562ess_truthgenes_genie3` 2.5 GB; `grnboost2_superseded` 1.9 GB (**superseded GRNBoost2 runs, deletable**); `grnboost2_check` 1.8 GB; `beeline_baselines` and `baselines_k562ess_genie3` 1.6 GB each |
| `data/perturbseq` | 11 GB | K562 Perturb-seq inputs: needed |
| `data/beeline` | 0.75 GB | BEELINE inputs: needed |
| `~/venvs/clr-baselines`, `gb2-legacy-check*` | 0.6 + 0.5 + 0.5 GB | `gb2-legacy-check-py311-failed` is a failed environment: **deletable** |
| `docs/whitepapers/figures/pb_runs/` | 0.16 GB (untracked) | old PaperBanana runs; keep only the round-4 layout reference |

## New items (append below; one row each: path, size, source, deletable yes/no)

| `data/dream5` | 0.24 GB now (login-free expression archive, zip + extracted); expected about 0.5 GB with the Synapse training files and scoring code | DREAM5 network-inference data (login-free GeneNetWeaver-site archive; Synapse `syn2787209` for TF lists, gene IDs, gold standards). Counted. Added 3 Nov 2026 (`docs/plans/dream5_design.md`) | **Yes**, re-downloadable (hashes in `docs/dream5_selections/download_log.tsv`); keep until the DREAM5 scoring is archived |
| `results/dream5` (planned) | expected 2-4 GB, ceiling 5 GB for all of DREAM5 | method score caches (PIDC edge lists about 1.5 GB are the largest), refit-replicate tables. Counted for DREAM5 even though under `results/` | **Yes** for PIDC edge lists and score caches after the final numbers are archived; keep the committed tables |
| `~/venvs/dream5` | 0.07 GB | `synapseclient` 4.14 only (downloads; holds no credentials) | **Yes**, rebuildable |

| `results/dream5/net{1,3,4}/*.scores` (step 5, 4 Nov 2026) | measured at the time of writing: 1.0 GB (expression exports 13 + 65 + 80 MB, symmetric score caches 11 / 82 / 142 MB per method on net1 / net3 / net4, TF-row caches 2-16 MB, GRNBoost2 edge lists 9-70 MB); expected final about 2.5 GB after the PIDC gzip job, but up to about 5.5 GB while the PIDC edge lists are plain tsv (Julia writes both orientations: 0.08 / 1.3 / 2.1 GB for nets 1 / 3 / 4; job 2093_d5_pidc_gzip compresses them once the score caches exist; measured 80 MB on net1), then 11 / 82 / 142 MB caches and the all-genes tree runs (GENIE3 full matrices 22 / 163 / 283 MB, GRNBoost2 edge lists) | method score caches (upper-triangle doubles, SHA-256 sidecars; manifests `results/dream5/SCORE_MANIFEST.tsv` and `results/dream5/net4/refit/REFIT_MANIFEST.tsv` are the committed record). Counted for DREAM5 | **Yes** after the final numbers are archived: PIDC edge lists (gzip them after conversion), expression exports, GRNBoost2 edge lists; keep the committed manifests |
| `results/dream5/net4/refit` | < 0.01 GB | per-replicate SHA-256 sidecars of the 100 experiment-jackknife refits (hashes only: storing 100 x 4 gene-gene matrices would take 57 GB; the truth stage recomputes the refits and checks them against these hashes) | Keep (small) |

DREAM5 projected total: well under 5 GB, so the counted total stays at about 22 to 27 GB of 50 GB.

## scFM fine-tuning

Step 3.10 (E17, E18), 3 Nov 2026. The fine-tuned state dicts (14 scPRINT at 74 MB, 4 scGPT at 207 MB, about 1.9 GB written) were deleted by the extraction jobs 1041 and 1052 after the truth-free QC gate; `~/scfm_models` is 13 GB after the deletion (15 GB while the state dicts existed). Counted total: the project stays well under 50 GB.

| Path | Size | Source | Deletable |
|---|---|---|---|
| `~/scfm_models/step5_ft/scprint_attn` | 1.8 GB | fine-tuned scPRINT attention (`.attn.npy`, `.nets.npz`, json), 14 cases; frozen by `results/scfm_ft/sha256_manifest.csv` | No while the arm is cited (the scored input); recomputable by `analysis/scfm_finetune_scprint.py` plus `scfm_extract_scprint.py --load-state-dir` (about 2 GPU-hours) |
| `~/scfm_models/step5_ft/scgpt_attn` | 0.25 GB | fine-tuned scGPT attention, 4 cases | As above (about 1 GPU-hour) |
| `~/scfm_models/step5_ft/scoring` | 0.23 GB | float32 exports of the fine-tuned networks for the R scoring (`scfm_score_export_ft.py`) | **Yes**, re-exportable from the manifest-checked attention files |
| `~/scfm_models/step5_ft/scprint_ckpt`, `scgpt_ckpt` | < 0.001 GB | per-case training json only (loss curves, SHA-256 of the deleted state dicts); the `.pt` files are gone | Keep (tiny, record of the training) |
| `results/scfm_ft`, `results/scfm_score_ft` | < 0.001 GB | manifest, QC tables, metric table, contrasts (force-added to git) | No |

| `data/dream5/truth_extracted`, `truth_extracted_tools`, `truth_extracted_universe` | about 0.1 GB incl. converted null densities (17 MB) | Truth stage 6 Nov 2026: extracted official scoring code, gold standards, Python port and converted densities (gitignored) | **Yes** after the DREAM5 scoring is archived; the zip is re-sealed and re-extractable |
| `results/dream5/_pidc_par_test` | 0.08 GB | scratch test of parallel PIDC on net1 | **Yes**, any time |
| `data/dream5/published_extracted` | about 0.26 GB (predictions 0.25 GB, results xls and CSV, symlink dir `flat_pred`, tidy table) | Scorer gate 10 Nov 2026: extraction of `Network_predictions.zip` and `DREAM5_NetworkInference_MethodScoringResults.xls` (PI's downloads, `data/dream5/synapse/published`), gitignored | **Yes** after the gate report is archived; re-extractable from the zip, `flat_pred` and the tidy CSV rebuilt by `analysis/dream5_published_table.py` |

| `results/dream5/truth_net{1,3,4}` (11 Nov 2026) | < 0.5 MB each (CSV tables, universe lists, run_info) | Truth stage primary scoring runs of our methods (step 7 part 3). Force-added to git | No (the committed record of the truth stage) |

| `results/robust_z/{m3d,k562}` (11 Nov 2026) | 36 MB (tables and CSVs about 2 MB; `cache/` rds with replicate-level results 34 MB, gitignored and not committed) | Exploratory robust row-z run (`analysis/robust_z/`). Tables, CSVs and logs force-added to git | `cache/` **yes** (recomputable by the two scheduler jobs, about 5.5 h); the rest no |

| `results/granularity_log` (11 Nov 2026) | 0.9 MB (CSV curves, bootstrap draws, two PNGs, logs; force-added to git) | Log-scale depth re-test (`analysis/granularity_log.R`, `depth_log_analysis.py`) | No (the committed record of the re-test) |

| `results/explore_ideas47/` (12 Nov 2026) | 2.3 MB measured (rds readout caches of ideas 4 and 7: 3 scopes x 100 replicates x 10 truths per readout; no matrices are kept) | exploratory ideas 4 and 7 (`docs/plans/explore_ideas47_plan.md`); caches not committed, small CSVs copied to `docs/explore_ideas47_tables/` | **Yes** (recomputable in about 3 h; keep the committed tables) |

| `results/idea5` (12 Nov 2026) | 0.02 GB kept (prep X matrix 16 MB, model run records and curves, score tables); 6.7 GB of exported logits was transient and deleted after scoring | exploratory idea 5 (`docs/plans/explore_idea5_plan.md`); small CSVs committed | **Yes** (recomputable in about 2.5 h on GPU 1 plus 1 h CPU) |

| `results/explore_ideas12/` (12 Nov 2026) | 0.52 GB kept (rds readout caches 0.36 GB, attention graphs 0.14 GB, memberships and tables); 1.9 GB of uint8 count matrices deleted after scoring | exploratory ideas 1-2 (consensus co-membership sweep, partner-less gate); regenerable from `analysis/explore_ideas12/` | **Yes** after the numbers are archived |

| `results/explore_stack/` (12 Nov 2026) | 0.8 MB measured (CSV, md, logs; rds readout caches under `cache/` about 0.3 MB, not committed; no matrices kept) | exploratory stacked a3r layers (`docs/plans/explore_stack_plan.md`); small tables force-added to git | **Yes** for `cache/` (recomputable in about 40 min); keep the committed tables |

| `data/complex_confirm_raw` (13 Nov 2026) | 1.3 MB (Complex Portal 559292 complextab, UniProt 559292 map, SHA256SUMS) | complex confirmation design (`docs/plans/complex_confirm_design.md`); gitignored. `results/complex_confirm` (planned) expected under 1 GB (three net4 score caches of about 0.14 GB plus tables). Counted | **Yes**, re-downloadable (hashes in the design); caches deletable after the numbers are archived |

| `results/scoreboard/` (13 Nov 2026) | 0.4 MB measured (CSV tables, equivalence gates, logs; no matrices kept) | scoreboard figure compute (`docs/plans/scoreboard_plan.md`, `analysis/scoreboard/`); small tables force-added to git; figures `docs/whitepapers/figures/graphical_abstract_p3{,b}.{png,pdf}` (0.9 MB) | No (the committed record of the scoreboard cells computed now) |

| `results/complex_confirm/` (13 Nov 2026) | 410 MB measured (net4 label-free caches 0.41 GB incl. CLR, attention, a3r score matrices and MI row mean, SHA-256 in `score_manifest.tsv`; gate-a K562/M3D caches (0.1 MB); per-replicate refit rows `expjack/reps` 1.6 MB; truth tables 1.9 MB); small CSV/md/logs force-added to git | complex estimation on DREAM5 net4 (`docs/plans/complex_confirm_design.md`, `analysis/complex_confirm/`); the only large items are the `cache/` directories (`net4/labelfree/cache`, `gate_a/*/cache`), not committed | **Yes** for the `cache/` directories (recomputable in about 15 min and 20 min) after the numbers are archived; keep the committed tables |

| `results/scoreboard/complex_competitors` (16 Nov 2026) | 0.03 MB measured (gates.csv, pooled.csv, job log; the saved competitor matrices of earlier runs were reused in place, nothing copied) | competitor cells on the complex-truth scoreboard rows (`docs/plans/scoreboard_competitors_plan.md`) | No (tiny; the record of the gates) |
| session scratchpad RPE1 timing files (expression export 0.17 GB, PIDC subsamples) | 0.25 GB at the peak, deleted after the timing | RPE1 runtime estimates for the 2-hour rule | already deleted |
| `data/cyc2008_raw` (16 Nov 2026) | 0.1 MB (CYC2008 complexes, Internet Archive capture of 16 Feb 2020; licence not verified) | tcaCLR confirmatory plan, Arm B truth (`docs/plans/tcaclr_prereg_candidates.md`); do not commit until the licence is checked |
| `data/complex_portal_human_raw` (16 Nov 2026) | 5.7 MB (Complex Portal 9606 complextab) | tcaCLR confirmatory plan, Arm A truth; never scored |
| `results/prereg_candidates/` (16 Nov 2026) | under 0.1 MB (counts-only CSVs) | tcaCLR confirmatory plan, structure counts |

| `results/scoreboard/complex_competitors/rpe1_work` (16 Nov 2026, RPE1 competitor runs) | 1.4 GB at the peak (expression export 0.17 GB, GENIE3 matrix 0.61 GB, GRNBoost2 edge list 0.28 GB, PIDC packed weights 0.31 GB, timing subsets), deleted after scoring; the folder `results/scoreboard/complex_competitors` is 0.09 MB now (gates, pooled cells, job logs) | RPE1 GENIE3, GRNBoost2 and PIDC scores (`docs/plans/scoreboard_competitors_plan.md`, section 8); the scores are recomputable with `tools/pidc_chunked.jl` (20 min), `analysis/scoreboard/sb_cx_rpe1_genie3.R` (7.3 h at 32 workers) and `tools/grnboost2.py` (3.7 h) | already deleted |
| `data/hepg2_perturbseq` (17 Nov 2026) | 5.6 GB (GSE264667 HepG2 h5ad, 145,473 cells x 9,624 genes) | tcaCLR confirmatory plan, Arm A data (`docs/plans/tcaclr_confirm_freeze.md`); gitignored; deletable once the Arm A runs are complete and the matrix is archived |
| `results/tcaclr_confirm/pseudobulk` and `results/tcaclr_confirm/armA` (17 Nov 2026) | 0.45 GB (HepG2 and K562-validation pseudobulk; 136 MB is a deletable K562 validation file) | tcaCLR confirmatory plan build stage; gitignored |
| `docs/tcaclr_confirm_selections/` (17 Nov 2026) | 2.5 MB (truth members, excluded pairs, hash files) | tcaCLR confirmatory plan; committed |
| `data/perturbseq/rpe1_raw_singlecell_01.h5ad` (21 Nov 2026) | DELETED the same day (was 8.70 GB; sha256 9b05ef1f81526216fa008d677e9e0d03dce9a2f7a95499a4fb81e505e9d88ef1) | scGPT extension, RPE1 control cells; deletion approved by the PI after extraction; the extracted controls (`results/scfm_rpe1`, about 25 MB expression plus cell totals and scGPT extraction outputs) are kept; re-download from figshare article 20029387 if ever needed |
| `data/jurkat_perturbseq/GSE264667_jurkat_raw_singlecell_01.h5ad` (21 Nov 2026) | DELETED the same day (was 9.37 GB; sha256 ffbe15f2c8f7ffcfd7b0ba9e6937d4ebc2d03b0179fa8234648a59bcb82c04a3) | scGPT extension, Jurkat control cells; deletion approved by the PI after extraction; extracted controls (`results/scfm_jurkat`) kept; re-download from GEO GSE264667 if needed |
- results/symlog_arm/cache (300 MB score vectors, 7 Dec; deletable)
- results/nested_cv_width/{m3d,ecomac}/pair_scores.rds (about 1.2 GB, 8 Dec; deletable)
- results/baselines_{hepg2,yeast,kemmeren}/*_scores.rds (about 2.9 GB, 8 Dec; rebuildable from stored arm outputs)

| `results/sparse_attention_arms/cache` (20 Dec 2026) | 4.1 GB (observed fits of M3D, EcoMAC, K562, HepG2: 0.3 + 0.3 + 0.5 + 1.5 GB; attention-weight triplets of all arms: 0.2 + 0.2 + 0.3 + 1.1 GB); the 10 permuted fits of each E. coli set (about 5.6 GB) were deleted after Stage 1 | sparse attention, empirical Bayes and Berk-Jones study (`docs/plans/sparse_attention_eb_bj_plan.md`); gitignored | **Yes**, rebuildable by `analysis/sparse_attention_arms/` jobs (about 1 hour); the committed tables are the record |

## Resolution-dial pilots (20 Dec 2026)

`results/dial_pilots/cache/` 76 MB (per-replicate and per-control caches of the pilots; git-ignored; deletable once `pilot2_replicates.csv`, `pilot3_null.csv` and the pilot 4 tables are archived).

## Bridging check (20 Dec 2026)

`results/bridging_check/cache_*.rds` 854 MB in total (pair scores of the nine arms on the pairs of the two evaluation axes, plus the truth-group structure, per dataset; git-ignored; deletable once `bootstrap_summary.csv`, `tests.csv`, `mdd.csv`, `boot_*.rds` and the figure are archived; rebuildable by `analysis/bridging_check/bc_run.R`). `boot_*.rds` (per-replicate ratios, small) are kept.

## Learning curves (21 Dec 2026)

No large cache. `results/learning_curves/subsets/` (596 small per-subset files, 3.6 MB with the tables and figures; git-ignored, `subset_scores.csv` force-added) and `results/learning_curves_smoke/` (32 KB, yeast smoke test; not part of the grid) are deletable once `subset_scores.csv` and the tables are archived; rebuildable by `analysis/learning_curves/lc_run.R` (about 12.8 compute hours).

## Arabidopsis DAP-seq truth rule (22 Dec 2026)

`data/arabidopsis/` 0.62 GB in total, gitignored, counted: `dapseq_raw/` 445 MB (Plant Cistrome peak and target-gene archives, 75 MB and 9.7 MB, plus their unpacked copy, 361 MB; SHA-256 in `SHA256SUMS`), `annotation_raw/` 31 MB (Ensembl Plants TAIR10 release 63 annotation; GEO GPL198 platform table), `geo_series_matrix/` 140 MB (31 AtGenExpress series-matrix files, used only for the duplicate-array check), `geo_meta/` 1.9 MB. **Yes**, all re-downloadable; the unpacked copy can go at once (rebuild with unzip). `results/arabidopsis_truth/` 0.4 MB (tables and the two edge lists, force-added). The 915 CEL files (size UNVERIFIED, about 4 to 8 GB) are not downloaded.

## Signed z / empirical z rescoring (23 Dec 2026)

`results/signed_z/` 1.6 GB (gitignored, under `results/`, not counted): `cache_<dataset>.rds` (pair scores of every arm on the truth pairs, input of the bootstrap) and `cache_yeast_smoke.rds`. **Deletable:** the smoke cache at any time; the six caches once the tables are final (recomputable in about 1.5 hours with `analysis/signed_z/jobs/995*`). Small CSVs, the figure and caption are force-added.
| `results/all_partners/cache_*.rds`, `boot_*.rds` | about 0.55 GB | Partner-limit comparison, 26 Dec 2026: pair scores and bootstrap replicates (gitignored; summary CSVs are force-added) | **Yes**, regenerated by `analysis/all_partners/ap_run.R` and `analysis/signed_z/sz_boot.R` in about 40 minutes |
| `results/method_refresh/cache_*.rds`, `boot_*.rds` | 665M | Final method refresh, 28 Dec 2026 (gitignored) | **Yes**, regenerated by `analysis/method_refresh/jobs` |

## Held-out truth files (1 January 2027)

`data/heldout/` 106 MB (gitignored): truth files and gene lists of *M. tuberculosis* and *P. aeruginosa* (sources, dates and SHA-256 in `data/heldout/SOURCES.tsv`, copied to `docs/plans/heldout_sources.tsv`). Largest: `paer_genes/PAcompendium.rda` 41 MB (only its gene-identifier column was read) and `mtb_rustad` 49 MB (the 20 MB spreadsheet and its text conversion). **Deletable** after the freeze, re-downloadable from the listed URLs; `results/heldout_counts/` (about 1 MB) is kept.
