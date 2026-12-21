# Held-out battery: pre-registration DRAFT (not frozen) and per-dataset feasibility

Status: DRAFT. Nothing here binds until the PI has decided the items in section 9 and the freeze entry (section 8) is committed before any arm is scored on any dataset below. No arm output has been computed on any dataset in this document. For counting and identifier checks only, the new-organism truth tables were read (M. tuberculosis, P. aeruginosa, Arabidopsis; section 2). B. subtilis stays SEALED. None of its files were opened. Its two extra expression sets (PY79, GSE67023; the 782-sample RNA-seq set) use the same sealed truth. They are therefore replications of the B. subtilis test, not part of this battery.

Sources: the arms, metric and bootstrap come from `docs/plans/bridging_check_plan.md`. The noise levels come from `results/bridging_check/` (mdd.csv, tests.csv, margin.csv). The decision structure follows `docs/plans/bsub_preregistration_DRAFT.md`. Candidates come from `docs/plans/heldout_dataset_survey.md` and `docs/plans/heldout_mammalian_pseudobulk_survey.md`.

## 1. Arms (frozen; no constant changes for any dataset)

| Arm (name used throughout) | Bridging-check id | Role |
|---|---|---|
| unit temperature, sign kept (global softmax temperature 1, top-50 cap, lazy walk of 9 steps, unclipped Stouffer read-out) | A1 | co-primary |
| local attention + symmetrised-log (10 effective partners per gene, cap 50, symmetrised-log read-out) | A5 | co-primary |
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
| Arabidopsis thaliana | AtGenExpress ATH1 set (GPL198): 31 GEO series titled AtGenExpress (developmental, abiotic stress, hormone, pathogen), CEL files, one consortium, one platform | 915 summed over the 31 series (verified via the GEO summary service). Super-series double counting is to be checked | DAP-seq, O'Malley et al. 2016, Plant Cistrome "target genes (FRiP at least 5%)" (10 MB): 568 experiments, 387 distinct factors (verified) | 387 before mapping | Published gene lists: median 7,185 targets per factor, base rate about 23% (verified) | 5 regulons of 500 or fewer genes under the published lists | Independent (in vitro binding on naked DNA, no expression), but the published gene lists fail the density rule (section 3). Usable only with a stricter peak-to-gene rule fixed before scoring (section 9, item 5), built from the peak file (78 MB) and the TAIR10 annotation. The expression set has about 21,000 genes, about 4.8 times the memory of HepG2 | Partial |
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

1. **Expression.** Use the published log-scale matrix as distributed, with no re-normalisation, and run the same code path as the spent datasets (MI with the same binning, `gl_fit`). For arrays this is RMA log2, as for M3D. For bulk RNA-seq it is log2(TPM + 1) as published, which is the one necessary difference. For pseudobulk it is the K562 recipe. Remove genes with zero variance. Collapse probe sets to genes by the existing rule (for ATH1, probe sets mapping to exactly one gene). No orthology mapping is needed.
2. **Replicates.** Use profiles as published, without averaging, as for EcoMAC, Kemmeren and yeast. Replicate averaging is a PI decision (section 9, item 3).
3. **Truth construction.** Use the authors' published target rule where one exists (M. tuberculosis, both truths). For P. aeruginosa, use the -150 to +70 window around the start codon, the same window as M. tuberculosis. The second-series rule is a PI decision. For Arabidopsis, a stricter rule must be chosen at freeze.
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
| Fail | The pooled point estimate is 0 or below. This is the headline. No substitute arm, truth rule or dataset is added afterwards |

**If few datasets are feasible:**
- k = 3 or more per stratum: the pooled test above.
- k = 2: report both per-dataset results and the pooled random-effects estimate with its interval, and call it an estimate. The t interval with 1 degree of freedom is not informative, so no pass or fail is declared at the battery level.
- k = 1: that dataset follows the single-dataset rules of the B. subtilis draft, section 11.
- k = 0 in the organism stratum: the battery reports feasibility only.

## 6. Label-free power

The noise of each log ratio is scaled from the six spent datasets. The standard error is assumed to fall as 1/sqrt(N regulator blocks). Measured standard error x sqrt(N) for log(Q / Q_CLR) of unit temperature, sign kept: minimum 0.89, median 1.36, maximum 1.99. The bootstrap omits expression-sampling noise, so the true intervals are wider.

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

Pooled minimum detectable difference against CLR (Hartung-Knapp t, median per-dataset noise at N = 150, between-dataset variance 0.014 from the spent six):
- k = 2: 0.88;
- k = 3: 0.37;
- k = 4: 0.27;
- k = 5: 0.22.

The spent advantage over CLR (pooled 0.29 over six datasets, range 0.08 to 0.56) is therefore detectable at the battery level only with k of at least 4. With k = 3 the power is about 0.55 at that effect.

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
5. **Arabidopsis truth rule.** [The top 1,000 peaks per factor by signal; target = a gene whose transcription start lies within 1 kb downstream of the peak summit. Include only if base rate is at most 0.10 and at least 50 regulators remain; the compendium is the 31 AtGenExpress series as listed at freeze.]
6. **M. tuberculosis counted once,** using the mean of the two truths with a bootstrap over the union of regulators. [Yes.] The alternative is to name one truth primary in advance (binding, as the closer analogue to the other binding truths).
7. **Pooling method.** [Random effects, restricted maximum likelihood, Hartung-Knapp-Sidik-Jonkman interval.] The alternative is the equal-weight mean with its bootstrap interval as primary.
8. **Multiplicity.** [Holm over the two pooled tests in the organism stratum; a separate Holm family of two for the mammalian stratum; per-dataset tests secondary.] Whether the "no dataset with CLR significantly better" condition uses Holm-adjusted p (recommended) or unadjusted p (stricter).
9. **Minimum k for a battery-level pass or fail.** [k at least 3 per stratum.] Whether to accept that k = 3 has power of only about 0.55 for the spent effect.
10. **B. subtilis.** It stays a separate pre-registration. [A combined display after both are done, labelled descriptive, never pooled into a test.]
11. **Mammalian stratum truths.** [CD4 T cells: CollecTRI primary and T-cell ChIP second, counted once as for M. tuberculosis. GEUVADIS: ENCODE GM12878 ChIP primary and GSE50588 knockdowns second.] Whether CollecTRI, a spent truth style, is acceptable as primary.
12. **Arabidopsis compute.** About 21,000 genes, about 4.8 times the HepG2 memory. [Allow it, with a smoke run to declare memory.] The alternative is the expressed-gene filter of section 3, item 1 only.

Manual verification still needed before freeze:
- the CD4 T-cell portal pseudobulk (file size, split by donor, unit count after the 50-cell rule) and the T-cell ChIP-Atlas factor count;
- the CollecTRI regulator count on the expressed genes;
- GEUVADIS 462 or 465 profiles, and GM12878 regulators after mapping;
- the mouse embryonic stem cell bank array count and the ChIP-Atlas count;
- AtGenExpress super-series double counting and per-series counts;
- the P. aeruginosa rule that reproduces the paper's 81,009 peaks;
- the Trouillon response-regulator count in PAO1.
