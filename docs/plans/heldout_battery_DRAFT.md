# Held-out battery: pre-registration DRAFT (not frozen) and per-dataset feasibility

**SUPERSEDED on 1 January 2027 by `heldout_plan_DRAFT.md`, which merges the two held-out tests. Kept as history; nothing here will be frozen.**

Status: DRAFT. Nothing here binds until the PI has decided the items in section 9 and the freeze entry (section 8) is committed before any arm is scored on any dataset below. No arm output has been computed on any dataset in this document. For counting and identifier checks only, the new-organism truth tables were read (M. tuberculosis, P. aeruginosa, Arabidopsis; section 2). B. subtilis stays SEALED. None of its files were opened. Its two extra expression sets (PY79, GSE67023; the 782-sample RNA-seq set) use the same sealed truth. They are therefore replications of the B. subtilis test, not part of this battery.

Sources: the arms, metric and bootstrap come from `docs/plans/bridging_check_plan.md`. The noise levels come from `results/bridging_check/` (mdd.csv, tests.csv, margin.csv). The decision structure follows `docs/plans/bsub_preregistration_DRAFT.md`. Candidates come from `docs/plans/heldout_dataset_survey.md` and `docs/plans/heldout_mammalian_pseudobulk_survey.md`.

**Power (added 22 Dec).** The power figures of section 6 counted regulator-block noise only. Section 6a replaces them with figures that include profile noise (`docs/plans/heldout_battery_power_addendum.md`). Section 6b adds regulator overlap (effective N). Text marked "[Superseded]" or "[Proposed]" below is a proposal for the PI, not a decision.


## Clipping (decision by the principal investigator, not yet carried into the numbers below)

Where two directions are combined by Stouffer, negative z is no longer set to zero. This applies to the first CLR score that feeds attention, in every attention arm, as well as to the read-out.

- Every number in this document that comes from spent data (effects, spread, power) was computed with a clipped first score. Those numbers must be recomputed before this draft can be frozen.
- The primary with unit attention width has not been scored with the sign kept at the first step.
- The comparator called "CLR 2007" in the spent-data runs is the Stouffer combination of clipped row z, not the Euclidean rule of the paper. Whether the comparator also drops clipping is open, and its name must say which it is.

## Partner limit and clipping (decision by the principal investigator, 26 Dec 2026)

- Frontier arms (the two co-primaries): no limit of 50 partners, every other gene is a partner; no clipping. Decided knowing that on the six spent datasets this scored about 10% lower in Q than top 50 (`docs/plans/all_partners_results.md`).
- Legacy methods keep their original behaviour: CLR 2007 (Euclidean, clipped) and the original attention CLR (clipped first score, top 50). This replaces the wording elsewhere in this draft that drops clipping in every attention arm.
- Open before freezing: at a fixed width of 1 with every gene as a partner, 38 to 76% of the median gene's probability falls outside its top 50, and that share depends on the number of genes. Effects and power must be recomputed for the new arms.

## 1. Arms (frozen; no constant changes for any dataset)

| Arm (name used throughout) | Bridging-check id | Role |
|---|---|---|
| unit temperature, sign kept (global softmax temperature 1, every other gene a partner, lazy walk of 9 steps, unclipped Stouffer read-out) | A1 | co-primary |
| local attention + symmetrised-log (10 effective partners per gene, every other gene a partner, symmetrised-log read-out) | A5 | co-primary |
| CLR 2007 (first-stage CLR score) | A3 | comparator in the primary tests |
| local attention, registered (registered clipped read-out) | A4 | reported, descriptive, outside the multiplicity family |
| unit temperature, clipped (registered read-out) | A2 | reported, descriptive, outside the multiplicity family |

Metric: Q = (TF-to-gene area under the precision-recall curve / base rate) x (co-membership area under the precision-recall curve / base rate). Both axes are always reported separately as well. Q_best and regret are computed as in the bridging check.

## 2. Per-dataset feasibility (metadata, download sizes and truth-table counts only)

Counts follow the project rules: a regulator counts if it has at least one target among the compendium's genes, self-edges are dropped, and the TF-to-gene universe is known regulators x genes with at least one known edge (unordered pairs). Co-membership groups are regulons of 5 to 500 genes, with same-operon pairs removed. "Verified" means counted here from the deposited file or read on the record. UNVERIFIED means taken from a survey or search summary, and must be checked by hand before freeze.

### 2a. Organism stratum (new organisms)

| Dataset | Expression (accession, size) | Profiles | Truth (source) | Regulator blocks | Known genes; TF-to-gene positives (base rate) | Co-membership groups | Independence verdict | Feasible |
|---|---|---|---|---|---|---|---|---|
| M. tuberculosis, binding | All public H37Rv RNA-seq, Yoo et al. 2022, log2(TPM+1) matrix `log_tpm.csv` in github.com/Reosu/modulome_mtb (38 MB) | 647 profiles, 53 studies, 231 conditions, 3,906 genes (verified from the published sample table and gene table; the survey's "657" is superseded) | ChIP-seq, Minch et al. 2015, Supplementary Data 3 (binding in the -150 to +70 promoter window, operon members as the authors assigned them) | 137 (verified) | 2,477; 6,319 of 329,896 (1.9%) | 92 (2,432 genes; positives 15%) | Independent. The ChIP was done in tagged, induced strains in one condition, so the truth shows binding, not regulation. None of the truth's samples (BioProject PRJNA255984; GSE59086; GSE43466) is in the compendium (verified on the study list). Some compendium studies come from the same consortium's laboratories: disclosed, not excluded | Yes |
| M. tuberculosis, overexpression | same matrix | same | Overexpression responses, Rustad et al. 2014, Additional file 1, Table S2: absolute log2 change above 1 and adjusted p below 0.01 (the authors' rule) | 179 (verified; 183 before mapping, as published) | 2,725; 8,754 of 471,665 (1.9%) | 124 (2,408 genes; 20%) | Independent. The truth comes from 698 tiling arrays (GSE59086), and no array is in the RNA-seq compendium, so the brief's requirement to remove these arrays holds by construction. The truth includes indirect effects. 602 edges are shared with the binding truth, and 122 regulators are in both truths | Yes |
| P. aeruginosa PAO1, binding | eADAGE Affymetrix compendium (Pae_G1a; ArrayExpress A-AFFY-30, released up to 31 Jul 2015), RMA log2, `PAcompendium.rda` in github.com/greenelab/ADAGEpath (42 MB) | 1,051 arrays, many labs and strains (paper; verified as the package's stated build) | ChIP-seq, Huang et al. 2026, deposited peak files of GSE241603 (158 files, 851 KB) and GSE271817 (135 files, 2.1 MB): 172 factors, 117,553 peaks (verified) | 170 with the proposed window rule (peak summit -150 to +70 from the start codon, union of both series); 140 if a factor must have a target in both series (verified) | 4,483; 39,818 of 747,575 (5.3%). Reproducible rule: 2,437 genes, about 3.5% | 141 (median regulon 215 genes) | Independent. No expression is in the truth, and the compendium ends 8 years before the ChIP. Factors were overexpressed from plasmids in LB at mid-log phase in one laboratory, and the truth is dense. The paper reports 81,009 significant peaks, against 117,553 deposited, so the rule that reproduces 81,009 must be fixed at freeze | Yes |
| P. aeruginosa, response-regulator DAP-seq (Trouillon et al. 2021) | same | same | 55 response regulators (51 in PAO1; UNVERIFIED after mapping) | at most 51 | not counted | not counted | Independent | Descriptive at most (blocks near the floor of 50) |
| Arabidopsis thaliana | AtGenExpress ATH1 set (GPL198): 31 GEO series titled AtGenExpress (development, abiotic stress and light, hormone and chemical, pathogen), CEL files for all 915 arrays, one consortium, one platform (verified) | 915 independent arrays in 31 series (verified): no super-series, 915 distinct samples, no duplicated array (highest correlation between two arrays 0.983, between replicates) | DAP-seq, O'Malley et al. 2016, Plant Cistrome peak files (fraction of reads in peaks at least 5%): 568 experiments, 387 factors, 345 measured on ATH1 (verified). [Proposed, not frozen] rule: one experiment per factor (native DNA preferred), top 1,000 peaks by signal, target = protein-coding gene whose start lies 0 to 1,000 bp downstream of the summit (`docs/plans/arabidopsis_truth_rule.md`) | 345 (verified under the proposed rule; all with at least 20 targets) | 14,441; 72,404 of 4,922,460 (1.47%); median 210 targets per regulator. Sensitivity rule (top 500, nearest gene): 33,613 (1.02%), median 98. Published gene lists: 20% (fail) | 345 regulons of 5 to 500 genes (14,374 genes; positives 4.7%; strong redundancy within the 43 families) | Independent (in vitro binding on naked DNA; no array in the truth). 20,349 genes measured (unique probe sets); 103 million co-membership pairs, 24 times HepG2 (decision 12) | Yes under the proposed rule [Proposed; PI decision 5] |
| Drosophila, C. elegans (modERN ChIP, 605 and 356 factors) | No fixed expression compendium identified | UNVERIFIED | Kudron et al. 2024 | UNVERIFIED | | | Binding only; peak-to-gene assignment is uncertain in animal genomes | No (deferred) |
| C. glutamicum | Curated compendium, 927 profiles | | CoryneRegNet | UNVERIFIED | | | Excluded by the rule: curated edges come partly from deletion-mutant arrays of the same institute, which are likely in the compendium and cannot be removed edge by edge | No |
| S. aureus, Synechocystis, others in the survey | | | No large experimental truth | | | | | No |

### 2b. Mammalian cell-type stratum (replications across cell types and labs, not new organisms)

DoRothEA and GTEx are not used. Pseudobulk rules follow the mammalian survey, section 4:
- sum raw counts per unit;
- at least 50 cells per perturbation unit, at least 20 per donor x cell-type unit;
- a gene-detection filter (detected in at least 10 percent of units, mean count at least 10);
- the K562 profile recipe;
- donors, not units, are the resampling unit wherever profiles are resampled.

| Dataset | Expression | Profiles | Truth | Regulator blocks | Independence verdict | Feasible |
|---|---|---|---|---|---|---|
| Primary CD4 T-cell Perturb-seq (Zhu et al. 2026) | GEO GSE314342 (577 GEO samples, verified; raw archive 160 GB, verified, so it is outside the disk budget). Use the pseudobulk on the CZI Virtual Cell Models portal (size, and whether it is split by donor: UNVERIFIED) | Thousands of knockdown x stimulation units, 4 donors (UNVERIFIED after filters) | CollecTRI (primary; a spent truth style) and T-cell ChIP from ChIP-Atlas (second truth) | CollecTRI about 200 to 400; T-cell ChIP UNVERIFIED | Independent if the screen's own knockdown responses are never used as truth. Same design family as K562 and HepG2 | Partial (portal file to verify) |
| Lymphoblastoid cells, GEUVADIS | ArrayExpress E-GEUV-1, bulk RNA-seq | 462 (abstract; Expression Atlas lists 465) | ENCODE GM12878 ChIP (156 targets, 120 in CollecTRI; survey-verified); separate knockdown truth GSE50588 (201 arrays on GPL10558, verified; 59 factors) | up to 156 (binding), 59 (knockdown) | Independent (separate experiments and labs). Variation is mostly cis-genetic, so this is a regime test | Yes (counts after rules at freeze) |
| Mouse embryonic stem cells, factor-induction bank | Nishiyama 2011; Yamamizu 2016 (185 lines) | array count UNVERIFIED | ChIP-Atlas mouse embryonic stem cell ChIP (at least 167 factors, repository lower bound) | about 150 to 250 (UNVERIFIED) | New expression, reused truth source (BEELINE mouse embryonic stem cells) | Partial |

Open items resolved here:
- The M. tuberculosis compendium is 647 RNA-seq profiles (verified), with a ready matrix.
- The 2,325-array set of Peterson et al. 2014 cannot be obtained as a matrix. The legacy TB database at tbdb.bu.edu offers genomes, ChIP tracks and interaction files only. The tbdb.org domain now serves an unrelated site. Rebuilding the set would mean merging many two-colour platforms from GEO and removing the overexpression arrays (GSE59086, GSE43466). Recommendation: do not use it.
- Regulator counts after the project rules: 137 (binding) and 179 (overexpression) for M. tuberculosis; 170, or 140 under the reproducibility rule, for P. aeruginosa.

## 3. Preprocessing, universe and inclusion rules (fixed before any score, not outcome-dependent)

1. **Expression.** Use the published log-scale matrix as distributed, with no re-normalisation, and run the same code path as the spent datasets (MI with the same binning, `gl_fit`). For arrays this is RMA log2, as for M3D. Arabidopsis exception to "as distributed" (principal investigator, 23 Dec): the AtGenExpress series matrices hold submitter-processed values (MAS5 in the one checked), so RMA is run over all 915 CEL files in one run (`analysis/arabidopsis_expr/`, `data/arabidopsis/ath1_rma_genes.rds`, 20,349 genes); no array is removed. For bulk RNA-seq it is log2(TPM + 1) as published, which is the one necessary difference. For pseudobulk it is the K562 recipe. Remove genes with zero variance. Collapse probe sets to genes by the existing rule (for ATH1, probe sets mapping to exactly one gene). No orthology mapping is needed.
2. **Replicates.** Use profiles as published, without averaging, as for EcoMAC, Kemmeren and yeast. Replicate averaging is a PI decision (section 9, item 3).
3. **Truth construction.** Use the authors' published target rule where one exists (M. tuberculosis, both truths). For P. aeruginosa, use the -150 to +70 window around the start codon, the same window as M. tuberculosis. The second-series rule is a PI decision. For Arabidopsis, a stricter rule must be chosen at freeze. [Proposed: top 1,000 peaks per factor, gene start 0 to 1,000 bp downstream of the summit; sensitivity top 500, nearest gene; chosen on structure only, `docs/plans/arabidopsis_truth_rule.md`.]
4. **Evaluation universe.** Known regulators x genes with at least one known edge (`v2e_universe` primary). Same-operon TF-target pairs are kept in the headline, as in 2007, and dropping them is a sensitivity analysis.
5. **Co-membership.** Regulons of the same truth (5 to 500 genes) with same-operon pairs removed. Operon sources:
   - M. tuberculosis: the BioCyc operon table bundled with the compendium;
   - P. aeruginosa: the DOOR operons bundled with ADAGEpath;
   - Arabidopsis and mammals: none, so no pairs are removed.
   No bacterial complex truth exists for the three organisms. Mammalian complexes (Complex Portal human or mouse) get point scores only, not in Q, as in the bridging check.
6. **Inclusion rule for a dataset.** A dataset is included if all of the following hold, checked on labels and counts only:
   - (i) at least 100 expression profiles;
   - (ii) at least 50 regulator blocks after the rules;
   - (iii) at least 20 co-membership groups;
   - (iv) TF-to-gene base rate at most 0.10;
   - (v) no sample in the expression set comes from the experiments that produced the truth (checked against accession lists);
   - (vi) the truth was not inferred from expression co-variation.
   A dataset that fails any of these is excluded and reported as excluded, with the reason. The thresholds in (ii) and (iv) are PI decisions.
7. **Ordering and "spent".** Fixed run order: (1) M. tuberculosis, both truths; (2) P. aeruginosa; (3) Arabidopsis, if it meets rule 6; (4) the mammalian stratum (CD4 T cells, GEUVADIS, mouse embryonic stem cells).
   - A dataset is spent the moment any arm is scored on its truth.
   - Every included dataset is scored once with the frozen code, whatever earlier datasets show. There is no stopping, adding or dropping on outcomes.
   - A bug fix after unsealing is logged and applied to every arm and every dataset.

## 4. Independence and spent-data disclosures (printed with the result)

- Both M. tuberculosis truths come from one consortium (Seattle and Boston), and some compendium studies come from its laboratories. Both truths were made in strains that overexpress the factor, in one condition.
- The P. aeruginosa and Arabidopsis truths are binding only (in vivo with overexpression, and in vitro respectively), so a regulator's targets include bound but unregulated genes. The P. aeruginosa truth is 2.8 times denser than the M. tuberculosis truths (base rate 5.3% against 1.9%).
- P. aeruginosa is a gammaproteobacterium like E. coli (a near transfer). M. tuberculosis is a far transfer.
- The mammalian truths are curated (CollecTRI, a spent style) or cell-matched ChIP. Results there are replications, not new-organism evidence.
- The arms were chosen with knowledge of six spent datasets. The disclosures in the B. subtilis draft, section 10, apply verbatim.

## 5. Battery analysis

**Per dataset** (as in the bridging check):
- paired bootstrap with regulator blocks for the TF-to-gene axis and group blocks for the co-membership axis;
- B = 1000, seed fixed at freeze;
- scores computed once;
- log(Q_X / Q_CLR) for both co-primaries, with point, standard error, interval, one-sided p and minimum detectable difference;
- all five arms' Q, both axes, regret and the share of replicates in which each arm is best;
- descriptive comparisons: each co-primary against local attention, registered; and unit temperature, sign kept against local attention + symmetrised-log (log ratio and interval, no decision).

For donor-structured mammalian data, the replicate also resamples donors where profiles are pooled across donors (survey rule 6).

**One organism counts once.** M. tuberculosis enters the organism stratum as one estimate: the mean of its two truths' log ratios.
- Its bootstrap draws the union of the regulators of both truths (194) once per replicate, and applies the counts to both truths. This keeps the two truths' dependence inside the standard error.
- Each truth is also reported separately.
- The same rule applies to any other organism with two truths (P. aeruginosa, if the response-regulator truth is ever added as descriptive; GEUVADIS binding and knockdown truths in the mammalian stratum).

**Pooled estimate, per stratum.** Random-effects meta-analysis of the per-organism log(Q_X / Q_CLR):
- within-dataset variance = bootstrap variance;
- between-dataset variance by restricted maximum likelihood;
- 95% interval and one-sided test by the Hartung-Knapp-Sidik-Jonkman method (t with k - 1 degrees of freedom).

Why this method: the number of datasets k is 2 to 5. The plain DerSimonian-Laird interval is too narrow at small k, and the spent datasets show real heterogeneity. Across the six spent datasets, log(Q_unit temperature, sign kept / Q_CLR) ranged 0.08 to 0.56, with a between-dataset standard deviation of about 0.12 beyond sampling.

Reported alongside each pooled estimate:
- the heterogeneity statistics tau-squared, I-squared and Cochran's Q;
- the 95% prediction interval;
- the equal-weight mean with its bootstrap interval (the bridging "pooled view"), descriptive only.

The same pooling is applied to unit temperature, sign kept against local attention + symmetrised-log, as a descriptive estimate with heterogeneity.

[Updated 22 Dec: the between-dataset standard deviation of 0.12 above was estimated from regulator-block noise only and so includes profile noise. With both noises in the within-dataset variance the restricted-maximum-likelihood estimate over the six spent datasets is 0.060 for unit temperature, sign kept and 0.087 for local attention + symmetrised-log (95% interval 0 to 0.37 and 0 to 0.66). Section 6a reports every result for tau = 0, these values and twice them. A simulation at k = 3 (section 6a) shows the Hartung-Knapp-Sidik-Jonkman interval covers 0.95 whichever within-dataset variance is used; the plain random-effects Wald interval does not (0.89 at twice the tau).]

**Strata.** The organism stratum (M. tuberculosis, P. aeruginosa, Arabidopsis) and the mammalian cell-type stratum are pooled and reported separately. They are never combined into one count of organisms. B. subtilis is not in either stratum. A combined display with B. subtilis may be shown after both are complete, labelled descriptive (section 9, item 10).

**Primary tests (organism stratum; one Holm family of two):**
- H1: pooled log(Q_unit temperature, sign kept / Q_CLR) > 0;
- H2: pooled log(Q_local attention + symmetrised-log / Q_CLR) > 0.

Mammalian stratum: the same two tests in their own Holm family of two, reported as replication. Per-dataset tests are secondary: Holm across the two co-primaries within each dataset, reported for every dataset.

**Outcomes, per co-primary and per stratum** (definitions fixed now, independent of results):

| Outcome | Definition |
|---|---|
| Pass | The Holm-adjusted pooled one-sided p is below 0.05, and no included dataset shows CLR significantly better (per-dataset one-sided p below 0.05, Holm across datasets) |
| Partial | The pooled test passes but at least one dataset shows CLR significantly better; or only one co-primary passes (the other is reported as it stands) |
| Inconclusive | The pooled point estimate is above 0 but the test is not significant. Report the interval and the minimum detectable difference; no claim |
| Fail | The pooled point estimate is 0 or below. This is the headline. No substitute arm, truth rule or dataset is added afterwards. [Proposed replacement, section 6a: fail only if the pooled estimate is significantly worse than CLR 2007 (one-sided, Holm over the two co-primaries); a zero or negative point estimate that is not significantly below zero is inconclusive (no advantage observed). Under no true difference the rule as drafted fails 50% of single co-primaries and 59 to 60% of batteries; the replacement 3% and 4.5%] |

**If few datasets are feasible:**
- k = 3 or more per stratum: the pooled test above.
- k = 2: report both per-dataset results and the pooled random-effects estimate with its interval, and call it an estimate. The t interval with 1 degree of freedom is not informative, so no pass or fail is declared at the battery level.
- k = 1: that dataset follows the single-dataset rules of the B. subtilis draft, section 11.
- k = 0 in the organism stratum: the battery reports feasibility only.

## 6. Label-free power (regulator-block noise only; [Superseded] by section 6a for every number in this section)

The noise of each log ratio is scaled from the six spent datasets. The standard error is assumed to fall as 1/sqrt(N regulator blocks). Measured standard error x sqrt(N) for log(Q / Q_CLR) of unit temperature, sign kept: minimum 0.89, median 1.36, maximum 1.99. The bootstrap omits expression-sampling noise (profile noise), so the true intervals are wider; section 6a adds it.

| Dataset | N blocks | Minimum detectable difference against CLR, log Q (min, median, max) | Unit temperature, sign kept vs local + symmetrised-log | Expected regret half-width (median, all six) |
|---|---|---|---|---|
| M. tuberculosis, binding | 137 | 0.19, 0.29, 0.42 | 0.15, 0.20, 0.32 | about 0.075 |
| M. tuberculosis, overexpression | 179 | 0.17, 0.25, 0.37 | 0.13, 0.17, 0.28 | about 0.066 |
| M. tuberculosis, union bootstrap | 194 | about 0.16, 0.24, 0.36 | | |
| P. aeruginosa | 170 (140) | 0.17, 0.26, 0.38 (0.19, 0.29, 0.42) | 0.14, 0.18, 0.28 | about 0.068 |
| Arabidopsis (if a stricter rule leaves about 300) | about 300 | 0.13, 0.20, 0.29 | 0.10, 0.13, 0.21 | about 0.05 |
| GEUVADIS, binding | up to 156 | 0.18, 0.27, 0.40 | 0.14, 0.19, 0.30 | about 0.07 |
| CD4 T cells, CollecTRI | about 200 to 400 (UNVERIFIED) | median 0.24 (N = 200) to 0.17 (N = 400) | | |

The minimum detectable difference is 2.49 x the standard error (80% power, one-sided alpha 0.05).

[Superseded] Pooled minimum detectable difference against CLR (Hartung-Knapp t, median per-dataset noise at N = 150, between-dataset variance 0.014 from the spent six; regulator noise only): k = 2: 0.88; k = 3: 0.37; k = 4: 0.27; k = 5: 0.22. "The spent advantage over CLR (pooled 0.29 over six datasets, range 0.08 to 0.56) is detectable only with k of at least 4; with k = 3 the power is about 0.55." Section 6a: this conclusion changes (power at k = 3 is 0.50 to 0.78 for unit temperature if the organism stratum behaves like spent growth/deletion data, and 0.14 to 0.37 if like pseudobulk data), and k = 4 and 5 do not exist inside a stratum.

## 6a. Power with profile noise (22 Dec; label-free; proposal; supersedes section 6)

Source: `docs/plans/heldout_battery_power_addendum.md`; code `analysis/battery_power/`; tables `results/battery_power/`. Only spent data were used.

**Method.** Each dataset's log ratio carries two independent variances: regulator-block noise (the bootstrap, scaled by 1/sqrt(N)) and profile noise (spread of the learning-curve replicates at the matching number of profiles n, corrected for finite pools). Profile noise falls as n^-0.64 on growth/deletion data (yeast, Kemmeren, M3D, EcoMAC) and was flat up to n = 400 on pseudobulk perturbation data (K562, HepG2); beyond the spent range the variance falls at most as 1/n. M. tuberculosis, P. aeruginosa and Arabidopsis use growth/deletion noise; the mammalian stratum uses pseudobulk noise (an assumption for GEUVADIS and the stem-cell bank). Pooling: restricted maximum likelihood with the Hartung-Knapp-Sidik-Jonkman interval (t, k - 1 degrees of freedom), simulated at 100,000 draws.

| Dataset | n profiles | N blocks | Standard deviation of log(Q / Q_CLR), unit temperature / local attention + symmetrised-log: profile, regulator, total | Minimum detectable difference, one-sided 0.05, unit temperature / local |
|---|---|---|---|---|
| M. tuberculosis (union of both truths) | 647 | 194 | 0.079, 0.084, 0.115 / 0.103, 0.114, 0.154 | 0.29 / 0.38 |
| P. aeruginosa | 1,051 | 170 | 0.068, 0.089, 0.112 / 0.089, 0.122, 0.150 | 0.28 / 0.37 |
| Arabidopsis (N assumed 300; proposed rule gives N = 345, not re-run) | 915 | 300 | 0.071, 0.067, 0.098 / 0.093, 0.092, 0.130 | 0.24 / 0.32 |
| CD4 T cells (CollecTRI; n and N unverified) | 577 | 200 | 0.075, 0.097, 0.123 / 0.054, 0.081, 0.098 | 0.31 / 0.24 |
| GEUVADIS (binding) | 462 | 156 | 0.075, 0.110, 0.133 / 0.054, 0.092, 0.107 | 0.33 / 0.27 |
| Mouse embryonic stem cells (n and N unverified) | 185 | 200 | 0.075, 0.097, 0.123 / 0.054, 0.081, 0.098 | 0.31 / 0.24 |

Per-dataset noise is 1.3 to 1.5 times the regulator-only value for the three organisms. [Superseded] column of section 6 (regulator-only minimum detectable differences) and the "expected regret half-width" column are not carried forward; regret was not recomputed.

**Pooled results, per stratum.** Spent between-dataset standard deviation (tau): 0.060 (unit temperature) and 0.087 (local attention + symmetrised-log). Minimum detectable difference against CLR 2007 (one-sided 0.05; Holm over 2 in brackets), planned datasets, unit temperature / local attention + symmetrised-log:

| Stratum, k | tau = 0 | spent tau | twice the spent tau |
|---|---|---|---|
| Organism, k = 3 (M. tuberculosis, P. aeruginosa, Arabidopsis) | 0.25 (0.35) / 0.33 (0.47) | 0.29 (0.40) / 0.39 (0.55) | 0.37 (0.53) / 0.52 (0.74) |
| Organism, k = 2 (any pair) | 0.61 to 0.66 / 0.81 to 0.88 | 0.70 to 0.75 / 0.96 to 1.01 | 0.93 to 0.96 / 1.29 to 1.34 |
| Mammalian, k = 3 (CD4 T cells, GEUVADIS, mouse embryonic stem cells) | 0.29 (0.41) / 0.23 (0.33) | 0.32 (0.46) / 0.31 (0.43) | 0.40 (0.57) / 0.46 (0.66) |
| k = 4 and 5 (typical organism dataset, n = 915, N = 194) | k = 4: 0.18 / 0.24; k = 5: 0.15 / 0.20 | k = 4: 0.21 / 0.28; k = 5: 0.17 / 0.23 | k = 4: 0.27 / 0.37; k = 5: 0.22 / 0.31 |

Pooled standard error (known tau), organism k = 3: 0.063 / 0.085, 0.072 / 0.098, 0.094 / 0.131 for the three tau columns. The old list (0.88, 0.37, 0.27, 0.22) is close to the new values only at twice the spent tau, because the old between-dataset variance (0.014) was larger than the new estimate (0.0036 and 0.0076) and the old per-dataset noise was taken at N = 150 from all six datasets.

Power to detect the spent advantage (organism: unit temperature 0.33, local 0.30; Holm over 2; the same numbers if the organism stratum behaved like pseudobulk data are in brackets), unit temperature / local, planned k = 3:

| Stratum, effect type | tau = 0 | spent tau | twice the spent tau |
|---|---|---|---|
| Organism, growth/deletion-size effect | 0.80 / 0.68 | 0.70 / 0.56 | 0.51 / 0.39 |
| Organism, pseudobulk-size effect (0.17, 0.15) | 0.37 / 0.25 | 0.30 / 0.20 | 0.21 / 0.14 |
| Mammalian, pseudobulk-size effect (0.11, 0.10) | 0.16 / 0.16 | 0.14 / 0.13 | 0.11 / 0.09 |
| Mammalian, growth/deletion-size effect | 0.76 / 0.78 | 0.66 / 0.63 | 0.48 / 0.40 |

At k = 2 the Holm power for the growth/deletion-size effect is 0.21 to 0.31 (organism). With a single primary at 0.05 (no Holm), unit temperature at k = 3 has power 0.93 / 0.88 / 0.72.

**Probability of each battery-level outcome (planned k = 3; revised failure rule; both co-primaries).**

| Stratum, true effect | tau (0 / spent / 2x) | pass | partial | inconclusive | fail |
|---|---|---|---|---|---|
| Organism, growth/deletion-size | 0 / spent / 2x | 0.67 / 0.56 / 0.38 | 0.13 / 0.15 / 0.14 | 0.20 / 0.30 / 0.48 | 0.00 |
| Organism, pseudobulk-size | 0 / spent / 2x | 0.22 / 0.18 / 0.13 | 0.17 / 0.15 / 0.10 | 0.61 / 0.67 / 0.77 | 0.00 |
| Mammalian, pseudobulk-size | 0 / spent / 2x | 0.12 / 0.09 / 0.07 | 0.09 / 0.08 / 0.06 | 0.79 / 0.82 / 0.86 | 0.00 to 0.01 |
| Either stratum, no true difference | spent | 0.01 | 0.03 | 0.91 | 0.045 |

Battery pass = both co-primaries pass; partial = at least one passes or partially passes, not both pass; fail = none passes and one is significantly worse than CLR 2007; inconclusive = the rest. The revised failure definition of `docs/plans/bsub_preregistration_DRAFT.md`, section 11, was used, minus its comparator clause (the battery has no comparator tests); the draft's own definition (point estimate at or below zero) gives fail 0.59 to 0.60 under no true difference. All cells, including the draft's definition, are in `results/battery_power/battery_outcome_probabilities_k3.csv`.

**Hartung-Knapp-Sidik-Jonkman interval at k = 3 (simulation).** Coverage 0.947 to 0.951 and one-sided size 0.050 to 0.053 in both strata at tau = 0, spent and 2x, with the within-dataset variance either regulator-only or combined; the minimum detectable difference does not depend on which. The plain random-effects Wald interval covers 0.89 to 0.91 at 2x tau; the truncated variant (variance factor at least 1) is too conservative (coverage 0.99 to 1.00; no power at k = 2). Per-dataset tests do need the combined variance: the regulator-only variance flags "some dataset significantly worse than CLR" in 17 to 24% of no-difference runs at the spent tau (unit temperature) against 8 to 9% with the combined one.

**Sensitivity (organism, k = 3, spent tau, unit temperature).** Minimum detectable difference 0.29 central; 0.22 to 0.41 from every noise source at its lowest to highest spent value; Holm power 0.70 central, 0.85 to 0.46 over the same range. Arabidopsis with only 100 blocks: 0.31 and 0.64.

**Rules that no longer work as drafted (proposals).**
1. *Fail definition* (section 5 table): the point-estimate rule fails 59 to 60% of batteries when there is no true difference. Proposed: the revised definition above.
2. *Per-dataset "CLR significantly better" test*: its p-value must use the combined variance, estimated at freeze for each dataset (half-subsets of profiles, blocked by study where metadata exist, as in section 6 of the B. subtilis draft).
3. *Holm over two co-primaries at k = 3* costs power through the t quantile with 2 degrees of freedom (4.30 against 2.92): unit temperature 0.70 against 0.88. Proposed: a fixed sequence (unit temperature, sign kept first, the simpler arm; local attention + symmetrised-log tested only if the first passes), each at 0.05: power 0.88 and 0.61 (organism, spent tau, growth/deletion-size effect), against Holm 0.70 and 0.56. This is a change to decision 8.
4. *Minimum k of 3* stands, but it makes Arabidopsis decisive for the organism stratum: without it (k = 2) the minimum detectable difference is 0.70 to 0.75 and the Holm power for the spent advantage 0.27 to 0.29, so only an estimate can be reported. Arabidopsis is conditional on a stricter truth rule (decisions 5 and 12). [The proposed rule passes rule 6 with N = 345; `docs/plans/arabidopsis_truth_rule.md`.]
5. *Mammalian stratum as a test*: at k = 3 the pseudobulk-size advantage has Holm power 0.09 to 0.16 and the most likely battery outcome is inconclusive (0.82); a pass has probability 0.4 to 0.75 only if these datasets behave like growth/deletion data. Proposed: report the stratum as an estimate with interval and a pre-stated expectation, with no battery-level pass or fail, or keep the tests but state the expected outcome in advance.
6. *k = 4 and 5* appear in the old list but each stratum has at most three planned datasets; they apply only if datasets are added.
7. *Assumptions that carry the result*: the effect is borrowed from the spent datasets (unit temperature, 0.08 to 0.56 per dataset); tau rests on six datasets (interval 0 to 0.37); profile noise rests on 10 replicates per cell and is extrapolated from n up to 1,500 (growth/deletion) or 400 (pseudobulk); regulator noise of new truths is assumed to resemble the spent ones (standard deviation x sqrt(N) from 0.89 to 1.99). The counts for CD4 T cells and mouse embryonic stem cells are unverified; the Arabidopsis N is 345 under the proposed rule (not yet plugged in).

## 6b. Regulator overlap and effective N [Proposed, not decided; label-free; `docs/plans/heldout_battery_overlap_addendum.md`]

Sections 6 and 6a treated the regulator blocks of a truth as independent (standard error falling as 1/sqrt(N)). Regulators share targets, so the effective number of independent blocks is below N.
- **Measured.** Target-set overlap (Jaccard index of two regulators' target sets), clustered by average linkage at Jaccard 0.25 (fixed rule; cuts 0.10 and 0.50 as sensitivity). Spent truths keep 0.82 to 0.86 of their regulators as clusters (114 to 199 regulators; eigenvalue count 0.8 to 0.9). Arabidopsis under the proposed rule keeps 132 of 345 (eigenvalue count 158; 43 families; 146 near-duplicate pairs, 95% inside one family; 83% of regulators have a partner at Jaccard 0.25 against 26 to 34% on the spent truths). CollecTRI (whole table) keeps 712 of 756. The M. tuberculosis, P. aeruginosa, GEUVADIS and mouse embryonic stem cell truth files are not in the repository, so their overlap is unmeasured (P. aeruginosa is dense, which is the feature that goes with heavy overlap in Arabidopsis).
- **Spent check.** On the six spent datasets the cluster bootstrap standard error of log(Q / Q_CLR 2007) is 1.06 times the regulator bootstrap's (range 0.87 to 1.17; growth/deletion type 1.12 and 1.06 for the two co-primaries, pseudobulk type about 1). The cluster count predicts it best (mean absolute log error 0.06); the spent truths overlap too little to test the model at Arabidopsis's level.
- **Power (organism k = 3, spent tau, growth/deletion-size advantage).** With the other two organisms inflated by the spent ratio and Arabidopsis at 132 (43) effective regulators: unit temperature, sign kept minimum detectable difference 0.31 (0.35) against 0.28; Holm power 0.64 (0.58) against 0.70; fixed-sequence power 0.82 (0.76) against 0.88; local attention + symmetrised-log 0.51 (0.46) and 0.55 (0.49) against 0.56 and 0.61. If P. aeruginosa and M. tuberculosis overlap as heavily as Arabidopsis: Holm power 0.54, fixed sequence 0.74. The mammalian stratum is not affected.
- **Proposals for the PI.** (1) The cluster bootstrap becomes the standard error for every dataset, the plain regulator bootstrap is reported beside it; the clusters are computed from the truth alone and fixed at freeze. (2) N in the inclusion rule (6.ii) and in the freeze entry is reported with its cluster count; the rule is read on clusters (Arabidopsis 132 passes; 43 families would not). (3) Section 6a power tables are read with this section's inflation. The conclusions of the bridging check do not change under cluster standard errors (unit temperature, sign kept beats CLR 2007 on five of six datasets, not on HepG2, with plain and cluster errors alike).

## 7. Implementation (after freeze)

- Loaders: `analysis/heldout_battery/` (one loader per dataset, committed before its truth is opened for scoring). Scoring and bootstrap code is reused from `analysis/bridging_check/`, and the meta-analysis is a new script.
- Jobs run through `jobs_pc/sched`, with declarations from a smoke run.
- Downloads total under 0.5 GB for the three organisms. The CD4 T-cell pseudobulk size is to be checked against `docs/disk_budget.md`, and the raw 160 GB archive is not downloaded.
- The truth files used for counting here are not in the repository. They will be re-downloaded and hashed at freeze.

## 8. Freeze entry (to fill)

Record the following and commit before any score:
- the commit of this document and of each loader;
- the accession and file hash of each expression set and truth;
- N regulator blocks and groups per dataset;
- the inclusion verdict per dataset under rule 6;
- the seed and B;
- the PI's answers to section 9.

Deviations are logged with a time stamp before the affected result is seen.

## 9. Decisions for the PI (recommendation in brackets; none is decided)

1. **Datasets in the organism stratum.** [M. tuberculosis (both truths), P. aeruginosa, and Arabidopsis only if a stricter rule passes rule 6. Fly, worm and C. glutamicum are out.]
2. **Inclusion thresholds:** at least 50 regulator blocks; TF-to-gene base rate at most 0.10. [Accept both.]
3. **Replicates.** Profiles as published, or averaged per condition? [As published; averaging reported as a sensitivity.]
4. **P. aeruginosa peak set.** Union of GSE241603 and GSE271817, or a target required in both series where both exist; and the window. [Union, -150 to +70, to match M. tuberculosis. Report the reproducible rule as a sensitivity.]
5. **Arabidopsis truth rule.** [The top 1,000 peaks per factor by signal; target = a gene whose transcription start lies within 1 kb downstream of the peak summit. Include only if base rate is at most 0.10 and at least 50 regulators remain; the compendium is the 31 AtGenExpress series as listed at freeze.] [Proposed, not frozen (`docs/plans/arabidopsis_truth_rule.md`): this rule, with one native-DNA experiment per factor and ATH1-measured genes only, gives 345 regulator blocks, base rate 1.47%, median 210 targets, 345 co-membership groups, so Arabidopsis passes rule 6; pre-declared sensitivity top 500 peaks, nearest gene (1.02%, median 98). Open: block by regulator (345; 132 effective clusters, section 6b) or by family (43, below the floor of 50); native versus amplified DNA; the alternative window -2,000 to +500, nearest gene, which keeps peaks just downstream of the start.]
6. **M. tuberculosis counted once,** using the mean of the two truths with a bootstrap over the union of regulators. [Yes.] The alternative is to name one truth primary in advance (binding, as the closer analogue to the other binding truths).
7. **Pooling method.** [Random effects, restricted maximum likelihood, Hartung-Knapp-Sidik-Jonkman interval.] The alternative is the equal-weight mean with its bootstrap interval as primary. [Section 6a: the interval has correct coverage at k = 3 in simulation with profile noise; keep it, with the unmodified variance factor.]
8. **Multiplicity.** [Holm over the two pooled tests in the organism stratum; a separate Holm family of two for the mammalian stratum; per-dataset tests secondary.] Whether the "no dataset with CLR significantly better" condition uses Holm-adjusted p (recommended) or unadjusted p (stricter). [Section 6a proposes, for the pooled tests, a fixed sequence (unit temperature, sign kept first) in place of Holm over two, and per-dataset p-values from the combined variance.]
9. **Minimum k for a battery-level pass or fail.** [k at least 3 per stratum.] Whether to accept that k = 3 has power of only about 0.55 for the spent effect. [Proposed change, section 6a: at k = 3 the power for the spent advantage is 0.50 to 0.78 for unit temperature in the organism stratum if it behaves like spent growth/deletion data (0.38 to 0.68 for local attention + symmetrised-log) and 0.14 to 0.37 if like pseudobulk data; the mammalian stratum has 0.1 to 0.16 for pseudobulk-type data. The figure of 0.55 is replaced by these.]
10. **B. subtilis.** It stays a separate pre-registration. [A combined display after both are done, labelled descriptive, never pooled into a test.]
11. **Mammalian stratum truths.** [CD4 T cells: CollecTRI primary and T-cell ChIP second, counted once as for M. tuberculosis. GEUVADIS: ENCODE GM12878 ChIP primary and GSE50588 knockdowns second.] Whether CollecTRI, a spent truth style, is acceptable as primary.
12. **Arabidopsis compute.** About 21,000 genes, about 4.8 times the HepG2 memory. [Verified: 20,349 genes with a probe set mapping to that gene only; co-membership universe 103 million pairs under the proposed rule, 24 times HepG2; 205 genes with several probe sets need a collapse rule (average proposed).] [Allow it, with a smoke run to declare memory.] The alternative is the expressed-gene filter of section 3, item 1 only. [Section 6a: Arabidopsis is the third organism-stratum dataset; without it the stratum has k = 2 and no battery-level claim, so this decision, with decision 5, sets whether the organism stratum can be tested.]
13. **Outcome definitions (new, proposed).** The failure definition of section 5 (point estimate at or below zero) is replaced by significant inferiority, as in section 11 of the B. subtilis draft; the mammalian stratum is reported as an estimate rather than a pass or fail (section 6a, rules 1 and 5). [No recommendation beyond the proposals in section 6a; the PI decides.]

Manual verification still needed before freeze:
- the CD4 T-cell portal pseudobulk (file size, split by donor, unit count after the 50-cell rule) and the T-cell ChIP-Atlas factor count;
- the CollecTRI regulator count on the expressed genes;
- GEUVADIS 462 or 465 profiles, and GM12878 regulators after mapping;
- the mouse embryonic stem cell bank array count and the ChIP-Atlas count;
- AtGenExpress super-series double counting and per-series counts [resolved: none; 915 arrays, 31 series, `results/arabidopsis_truth/expression_series.csv`];
- the P. aeruginosa rule that reproduces the paper's 81,009 peaks;
- the Trouillon response-regulator count in PAO1.
