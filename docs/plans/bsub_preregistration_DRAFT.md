# Pre-registration for the held-out B. subtilis test: DRAFT (not frozen)

**SUPERSEDED on 1 January 2027 by `heldout_plan_DRAFT.md`, which merges the two held-out tests. Kept as history; nothing here will be frozen.**

Status: DRAFT. Not frozen. Nothing here is binding until the PI has decided the items in section 13 and the freeze entry (section 4, 12) has been completed and committed before any B. subtilis data are opened. Power numbers come from `docs/plans/bsub_power_audit_addendum.md` (which supersedes the power section of `docs/plans/bsub_power_audit.md`); fixed arms and noise levels come from `docs/plans/bridging_check_plan.md` and `results/bridging_check/`.


## Clipping (decision by the principal investigator, not yet carried into the numbers below)

Where two directions are combined by Stouffer, negative z is no longer set to zero. This applies to the first CLR score that feeds attention, in every attention arm, as well as to the read-out.

- Every number in this document that comes from spent data (effects, spread, power) was computed with a clipped first score. Those numbers must be recomputed before this draft can be frozen.
- The primary with unit attention width has not been scored with the sign kept at the first step.
- The comparator called "CLR 2007" in the spent-data runs is the Stouffer combination of clipped row z, not the Euclidean rule of the paper. Whether the comparator also drops clipping is open, and its name must say which it is.

## Partner limit and clipping (decision by the principal investigator, 26 Dec 2026)

- Frontier arms (the two co-primaries): no limit of 50 partners, every other gene is a partner; no clipping. Decided knowing that on the six spent datasets this scored about 10% lower in Q than top 50 (`docs/plans/all_partners_results.md`).
- Legacy methods keep their original behaviour: CLR 2007 (Euclidean, clipped) and the original attention CLR (clipped first score, top 50). This replaces the wording elsewhere in this draft that drops clipping in every attention arm.
- Open before freezing: at a fixed width of 1 with every gene as a partner, 38 to 76% of the median gene's probability falls outside its top 50, and that share depends on the number of genes. Effects and power must be recomputed for the new arms.

## 1. Purpose and claim

Purpose: test, on one organism and one truth that were never used to choose or tune anything, whether two fixed arms of the attention method rank genes more accurately than the 2007 context likelihood of relatedness (CLR), and whether any other fixed arm beats them.

Co-primary arms (both must be reported, neither is dropped after the result):
- Unit temperature, sign kept: global softmax temperature 1, every other gene a partner, lazy walk of 9 steps, unclipped read-out.
- Local attention + symmetrised-log: local attention (10 effective partners per gene, every other gene a partner), symmetrised-log read-out.

Claim to be tested for each primary: (a) it scores higher than CLR 2007, and (b) no fixed comparator scores significantly higher than it. The claim is about one organism. It is not a claim of "within 5 percent of the best arm", which one dataset of about 100 regulators cannot resolve (section 9).

## 2. Sealed-data statement

As of this draft, no B. subtilis expression data, regulon table, regulator list, operon table, gold standard or SubtiWiki edge file has been downloaded, opened, read or scored by anyone on the project. Only public titles, abstracts and summary counts of papers were read (listed in the power audit). No B. subtilis result has influenced the arms, the metric or the rules below. The project's standing rule applies: no top regulator or top transcription factor is removed after seeing a score; no new arm, read-out or constant is added after unsealing.

What has been looked at that is not B. subtilis: six spent datasets (M3D, EcoMAC, K562, HepG2, yeast, Kemmeren) and their truths. The arms below were chosen with knowledge of these (section 10).

## 3. Data and truth to be fixed (the PI must decide the items in section 13)

Items marked **[PI]** are open. Each must be filled before freezing.

1. Expression compendium and exact accession. Proposed: the Nicolas et al. (2012) BSB1 tiling-array compendium, GEO series GSE27219 (269 hybridizations, 104 conditions); alternative candidates in the power audit. **[PI]** Which accession, which file (gene-level table or raw), and whether replicates are averaged per condition (as M3D is replicate-averaged).
2. Preprocessing: identical to the other organisms: same normalisation, same removal of constant genes, same gene filtering, same code path as the other six datasets. Any step that cannot be identical (tiling array to gene mapping) is listed here with its rule before opening the data **[PI]**.
3. Truth source and release: SubtiWiki, release and download date, with file hash (checksum) recorded at freeze. **[PI]** Which release, who downloads, and who checks that the file hash matches. The truth is opened only after the freeze.
4. Which regulators count: whether sigma factors and other non-transcription-factor regulators (regulatory RNAs, anti-sigma factors) are regulators **[PI]**. Sigma-factor regulons can be very large and overlap strongly with each other; including them changes N and the co-membership groups. Proposed default for discussion: transcription factors only for the TF-to-gene axis; the decision must be made before opening the table and kept for every arm.
5. Same-operon pair handling: the project's existing rule, as for E. coli: pairs of genes in the same operon are removed from the truth (they are not rows and stay out of every arm's evaluation). Needs an operon source for B. subtilis **[PI]** (SubtiWiki operons, or the transcription units of the Nicolas paper). The operon table is treated as sealed with the truth.
6. Evaluation universe: genes with no known edge in the truth are dropped from every evaluation; TF-to-gene pairs are known regulators times genes with at least one known edge (`v2e_universe(...)$primary`, `pa_restrict`), as in the bridging check.
7. Co-membership groups: the regulons (the target genes of one regulator). Pair weights and the cap on groups per pair follow the bridging-check rule (`docs/plans/bridging_check_plan.md`). The blocks for resampling are whole truth groups.
8. Complexes: no Complex Portal file exists for B. subtilis (checked earlier). Whether any complex truth enters (for example SubtiWiki protein complexes) **[PI]**. Default: descriptive only, and only if a usable complex truth exists at freeze with at least a pre-stated number of positive pairs **[PI]** (suggested: at least 1,000).
9. Minimum size rule: the number of regulator blocks N after all rules above is written down at freeze (before any score). If N is below 50, the test is declared an estimate and not a test (section 9).

## 4. Arms and exact specification

| Arm | Attention | Read-out |
|---|---|---|
| unit temperature (sign kept) (primary) | global softmax temperature 1, every other gene a partner, lazy walk 9 steps | unclipped: row z of log P^9, Stouffer (z_ij + z_ji) / sqrt(2) |
| local attention + symmetrised-log (primary) | 10 effective partners per gene, every other gene a partner | symmetrised-log read-out |
| unit temperature, clipped (comparator) | global softmax temperature 1, top 50 cap, lazy walk 9 steps | clipped = the registered read-out |
| local attention (registered) (comparator) | original attention CLR: 10 effective partners per gene, cap 50, clipped first score | registered read-out |
| CLR 2007 (comparator) | none | as in the 2007 method (Euclidean-only in the paper) |

Code commit hash for each arm and for the scoring and bootstrap code: **to be inserted at freeze** (analysis code `analysis/bridging_check/` is the starting point; any B. subtilis-specific data-loading code is committed before opening the data). The random seed for the bootstrap, B = 1000, is also entered at freeze. No constant of any arm is changed for B. subtilis (including the temperature, the cap, the number of partners, the walk length).

## 5. Metric

Q = (TF-to-gene area under the precision-recall curve divided by its value for a random ranking) times (co-membership area under the precision-recall curve divided by its value for a random ranking). The two factors are the two axes and are always reported separately as well. Random baselines are the positive rates in the evaluation universe of section 3.

Q_best is the maximum of Q over the five arms, recomputed in every bootstrap replicate. Regret of arm X = 1 - Q_X / Q_best. Regret is reported as a continuous number with its 95 percent interval; it is not thresholded.

## 6. Statistics and decision rules

Noise and variance. Two sources of noise are measured and their variances added (independence assumed, `docs/plans/bsub_power_audit_addendum.md` section 2):
- Regulator noise: paired regulator-block bootstrap, B = 1000, the same resample for every arm. Blocks are whole regulators for the TF-to-gene axis and whole truth groups (regulons) for the co-membership axis.
- Profile noise: R = 100 random subsets containing half of the conditions (whole studies or laboratories where the metadata allow), all five arms recomputed with identical code against the same truth. The sample variance of each tested contrast across subsets is used as the profile variance of the full compendium (the variance of half-size subsets of a compendium equals that of the full compendium when variance scales as 1/n; the addendum's finite-pool correction is the same identity).
The variance of a tested contrast is the sum of the two. Point estimates are computed once on the full gene set and all profiles. [Changed from the earlier text, which used the regulator bootstrap alone: with no true difference that rule declared a primary better than CLR in 9 to 19 percent of runs and some comparator better than a primary in 14 to 35 percent, because the observed difference also carries profile noise.]

Tests (all one-sided, normal tail of contrast divided by the combined standard error):
- (a) each primary beats CLR 2007: log(Q_primary / Q_CLR) <= 0.
- (b) no comparator beats each primary: for each comparator X, log(Q_X / Q_primary) <= 0 (a small p means X is significantly better than the primary). Comparators for unit temperature (sign kept): unit temperature, clipped, local attention (registered), local attention + symmetrised-log. Comparators for local attention + symmetrised-log: unit temperature (sign kept), unit temperature, clipped, local attention (registered). CLR 2007 is covered by (a).

Multiplicity: Holm correction within each primary across its three comparator tests in (b). Across the two primaries, Holm over the two (a) tests, and Holm over the two per-primary smallest (b) adjusted p-values. All adjusted and unadjusted p-values are reported. Significance level 0.05. **[PI]** Because (b) is a test where non-rejection supports the claim, Holm adjustment favours the primaries; the PI should decide whether the decision rule uses the adjusted p-values (as proposed) or the unadjusted ones (stricter against the primaries). With the combined variance and no true difference, a comparator is declared significantly better than a primary in 1 to 2.5 percent of runs after Holm, so the adjusted rule is conservative for claims about the primaries.

A non-significant (b) result means "no comparator was detectably better at the resolution of the minimum detectable difference", not "the arms are equal".

## 7. Descriptive read-outs (no decision attached)

- Clipped versus unclipped read-out (unit temperature, sign kept vs clipped; local attention + symmetrised-log vs registered local attention): pre-stated expectation, they differ by less than 3 percent per axis; no direction claimed.
- Scale check: score at log2 temperature -1 and +1 (and 0), to show where the optimum lies in this organism. Descriptive only; the temperature is not changed.
- Human-style complex score, only if a usable complex truth exists (section 3, item 8).
- Per-axis scores, regret and its interval, share of replicates in which each arm is best, per-regulator influence (symmetric analyses only: no regulator is removed to improve a score).

## 8. Power at the available sample size (from the power audit addendum; replaces the earlier power statement)

Source: `docs/plans/bsub_power_audit_addendum.md`, computed from spent data only; B. subtilis is not the spent organisms, so effect sizes are borrowed. The number of regulator blocks N is entered at freeze; the number of profiles is about 104 (replicates averaged) or 269 arrays (replicate hybridizations of the same 104 conditions, so the true behaviour lies between the two).
- Minimum detectable difference in log Q against CLR 2007 (80 percent power, one-sided alpha 0.05, Holm over the two primaries, combined variance), growth/deletion-type behaviour, n = 104: unit temperature (sign kept) 0.66, 0.52, 0.46, 0.43 and local attention + symmetrised-log 0.83, 0.71, 0.66, 0.62 for N = 50, 100, 150, 200 (n = 269: 0.56, 0.45, 0.41, 0.39 and 0.81, 0.69, 0.64, 0.61). These are 1.2 to 1.9 times the regulator-only values used earlier, and doubling N from 100 to 200 buys only 0.09 because profile noise does not shrink with N. A second compendium on the same regulators cannot go below the regulator-only floor (0.33 at N = 100 for unit temperature (sign kept)).
- The spent advantage over CLR 2007 at comparable n is 0.27 to 0.35 for unit temperature (sign kept) and 0.22 to 0.29 for local attention + symmetrised-log on growth/deletion data, and 0.00 to 0.08 on pseudobulk perturbation data. Power to detect the growth/deletion advantage at N = 100: 0.27 to 0.54 for unit temperature (sign kept), 0.13 to 0.27 for local attention + symmetrised-log; at N = 200 and 269 arrays 0.63 and 0.29. On pseudobulk-type data neither primary can be shown better (power 0.04 to 0.09).
- If the true effect equals the learning-curve value (n = 104, N = 100, growth/deletion): unit temperature (sign kept) passes with probability 0.37, is inconclusive 0.61, fails 0.01; local attention + symmetrised-log passes 0.26, inconclusive 0.72, fails 0.02 (rules of section 11; the earlier failure rule would have given 0.07 and 0.14); both pass 0.23, at least one passes 0.40. Pass probability for unit temperature (sign kept) over n = 72 to 269 and N = 50 to 200 is 0.23 to 0.64. The most likely outcome of this test is "inconclusive".
- Regret: 95 percent interval half-width 0.13 (unit temperature (sign kept)) and 0.16 (local attention + symmetrised-log) at n = 104, N = 100 (0.12 and 0.14 at N = 200); the one-sided upper limit of the regret of unit temperature (sign kept) is about 0.2 even when its true regret is under 0.03. "Within 5 percent" and "within 10 percent of the best" are not resolvable at any n or N considered.
- The order of unit temperature (sign kept) against local attention + symmetrised-log changes with n on three of six spent datasets, so no prior favours either.
- A margin calibrated at full sample size (the bridging check) is not valid here: the standard error is 1.6 times larger at N = 100 and the effect depends on n.

## 9. What the test can and cannot resolve

It can detect an advantage of unit temperature (sign kept) over CLR 2007 larger than about 0.4 to 0.5 in log Q at N = 100 to 200 (growth/deletion-type behaviour; about 0.7 for local attention + symmetrised-log), and a comparator ahead of a primary by more than about 0.3 to 0.5 (n = 104). It cannot resolve "within 5 percent" or "within 10 percent", differences between unit temperature (sign kept), local attention + symmetrised-log and local attention (registered) below that, advantages of the size seen on pseudobulk perturbation data, or equivalence. At N around 100 the spent-data advantage is detected in about 4 in 10 runs. The combined variance includes the sampling noise of the expression profiles; the earlier text excluded it. If N is below 50 the result is reported as an estimate with its interval and no pass or fail is declared.

## 10. Disclosures (to be printed with the result)

- The choice of the two co-primaries was informed by spent truths. Unit temperature, sign kept, is the simpler primary. Local attention + symmetrised-log was added because, over six spent datasets, it has the lowest worst-case regret (maximum 10.1 percent, mean 3.0; unit temperature maximum 25.8 percent on Kemmeren, mean 5.0).
- The best temperature differed by organism: E. coli about log2 temperature -0.5 to 0, human 0 to +0.5, yeast about +1. A fixed unit temperature is therefore not expected to be optimal everywhere.
- Kemmeren is a known weak case for unit temperature, sign kept (regret 25.8 percent; co-membership with CYC2008 complexes).
- A dependence on the popularity of target genes was found on E. coli (stationary-probability correction hurts complexes and unit temperature); no such correction is part of any arm.
- Success is not defined as "within 5 percent", because one dataset with about 100 regulators and about 100 profiles resolves only about plus or minus 12 to 16 percent (upper limit of regret about 0.2).
- The method's 2007 ancestor: the 2007 CLR software had both a Euclidean and a Stouffer combination; the paper used Euclidean only (statement from the PI; archived copies in the project show only Euclidean).

## 11. Outcomes

Per primary, with the combined-variance tests of section 6:
- Pass: test (a) significant after Holm, and no comparator significantly better after Holm. Report both primaries; the project claim stands for those that pass.
- Partial pass: (a) holds but a comparator is significantly better than a primary (for example local attention + symmetrised-log ahead of unit temperature (sign kept)), or one primary passes and the other does not. Report all as they are; the surviving primary is named as such, and the other is reported as failed or inconclusive according to its own result.
- Fail: the primary is significantly worse than CLR 2007 (one-sided, Holm over the two primaries), or test (a) is not significant and a comparator is significantly better than the primary after Holm. The failure is the headline held-out result. No substitute arms, no removal of top regulators, no new read-outs, no changed truth rules after unsealing. Cause analysis may be reported as clearly labelled post-hoc description.
- Inconclusive: everything else. A point estimate of log(Q_primary / Q_CLR) at or below zero that is not significantly below zero is reported as "no advantage observed", and is inconclusive, not a failure. Report the interval and the minimum detectable difference; no claim.

[Changed from the earlier text, which declared failure whenever the point estimate was zero or negative, or a comparator was better by more than its minimum detectable difference. At the available sample size that rule fired in 7 to 14 percent of runs when the true advantage is the spent one and in 50 percent when there is no advantage, i.e. it measured noise (the revised rule gives 1 to 2 percent and 5 percent); the second clause also overlapped with partial pass.] Expected probabilities if the true effect equals the learning-curve value are in the addendum (headline_outcomes.csv); the modal outcome is inconclusive, which is not evidence against the method.

(Exact definitions of pass, partial pass, inconclusive and fail are proposals for the PI to confirm.)

## 12. Deviations policy

Any deviation from this document (a data file that cannot be loaded as specified, a gene mapping problem, a code bug found after unsealing) is logged in a deviations file with a time stamp and the reason before the result of the affected analysis is seen. A bug fix that changes any score is applied to every arm. All deviations are listed with the result. The freeze entry records: the commit hash of this document, the code commit hashes (section 4), the truth file hash and release, the expression accession and file hash, the number of regulator blocks N, and the random seed, all committed before any B. subtilis expression or truth file is opened.

## 13. Decisions needed from the PI (separate from the text above)

1. Expression compendium: Nicolas et al. (2012) GSE27219 as the held-out set? Average replicates per condition (about 104 profiles) or use all 269 hybridizations? Is a second compendium (PY79 GSE67023, or the RNA-sequencing compendium) reserved for later replication?
2. How to preprocess tiling-array data to the gene level while staying "identical to the other organisms"; who writes and commits the loader before opening.
3. Truth source and SubtiWiki release; date of download and who records the file hash.
4. Sigma factors and other non-transcription-factor regulators: count or not, for the TF-to-gene axis and for the co-membership groups.
5. Operon source for the same-operon rule.
6. Whether any complex truth enters, and the minimum size for it.
7. Multiplicity: adjusted or unadjusted p-values in the decision rule for test (b); the Holm scheme described in section 6.
8. Definitions of pass, partial pass, inconclusive and fail (section 11), and the minimum N below which no pass or fail is declared (proposed 50).
9. Whether to accept that this test is an estimate rather than a powered test if N is around 50 to 100, or to wait for a larger truth (for example adding regulators from a second source) before unsealing.
10. Who unseals the data, and the date of unsealing (recorded in the freeze entry).

### What the power recalculation changes about these decisions

- Decision 1: averaging replicates (about 104 profiles) is preferred; 269 arrays are replicate hybridizations of the same conditions and the addendum shows little gain (minimum detectable difference 0.52 to 0.45 at N = 100 for unit temperature (sign kept)). A second compendium (PY79 array set or the RNA-sequencing set) reduces only profile noise, not regulator noise; keep it as a later replication, not a pooled test.
- Decisions 3 to 5: they set N. Profile noise does not shrink with N, so going from N = 100 to 200 gains only 0.09 in the minimum detectable difference; including sigma factors only to raise N is not worth a loss of cleanliness.
- Decision 7: with the combined variance the Holm-adjusted rule is conservative about comparators (1 to 2.5 percent false significance); the unadjusted rule is affordable.
- Decision 8: pass, partial, inconclusive and fail are redefined in section 11 (failure no longer fires on the sign of a noisy point estimate); the minimum N of 50 stands.
- Decision 9: at N around 100 the test is an estimate, not a powered test (probability of pass 0.4 for unit temperature (sign kept), 0.3 for local attention + symmetrised-log, even if the spent advantage carries over; about 0.05 if B. subtilis behaves like pseudobulk perturbation data). Recommended wording: report as an estimation study with a pre-stated expectation, and accept that "inconclusive" is the most likely outcome.
- New: before freezing, the PI should confirm the profile-noise procedure of section 6 (R = 100 half-subsets of conditions, blocked by study where the metadata exist), because it sets the standard errors of every test.
