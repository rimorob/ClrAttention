# Pre-registration for the held-out B. subtilis test: DRAFT (not frozen)

Status: DRAFT. Not frozen. Nothing here is binding until the PI has decided the items in section 13 and the freeze entry (section 4, 12) has been completed and committed before any B. subtilis data are opened. Power numbers come from `docs/plans/bsub_power_audit.md`; fixed arms and noise levels come from `docs/plans/bridging_check_plan.md` and `results/bridging_check/`.

## 1. Purpose and claim

Purpose: test, on one organism and one truth that were never used to choose or tune anything, whether two fixed arms of the attention method rank genes more accurately than the 2007 context likelihood of relatedness (CLR), and whether any other fixed arm beats them.

Co-primary arms (both must be reported, neither is dropped after the result):
- A1: unit temperature (global softmax temperature 1, top 50 partners cap, lazy walk of 9 steps), unclipped read-out.
- A5: registered local attention (10 effective partners per gene, cap 50), symmetrised-log read-out.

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
| A1 (primary) | unit temperature: global softmax temperature 1, top 50 cap, lazy walk 9 steps | unclipped: row z of log P^9, Stouffer (z_ij + z_ji) / sqrt(2) |
| A5 (primary) | registered local attention: 10 effective partners per gene, cap 50 | symmetrised-log read-out |
| A2 (comparator) | as A1 | clipped = the registered read-out |
| A4 (comparator) | as A5 | registered read-out |
| A3 (comparator) | CLR 2007 | as in the 2007 method (Euclidean-only in the paper) |

Code commit hash for each arm and for the scoring and bootstrap code: **to be inserted at freeze** (analysis code `analysis/bridging_check/` is the starting point; any B. subtilis-specific data-loading code is committed before opening the data). The random seed for the bootstrap, B = 1000, is also entered at freeze. No constant of any arm is changed for B. subtilis (including the temperature, the cap, the number of partners, the walk length).

## 5. Metric

Q = (TF-to-gene area under the precision-recall curve divided by its value for a random ranking) times (co-membership area under the precision-recall curve divided by its value for a random ranking). The two factors are the two axes and are always reported separately as well. Random baselines are the positive rates in the evaluation universe of section 3.

Q_best is the maximum of Q over A1 to A5, recomputed in every bootstrap replicate. Regret of arm X = 1 - Q_X / Q_best. Regret is reported as a continuous number with its 95 percent interval; it is not thresholded.

## 6. Statistics and decision rules

Resampling: paired regulator-block bootstrap, B = 1000, the same resample for every arm. Blocks are whole regulators for the TF-to-gene axis and whole truth groups (regulons) for the co-membership axis. Scores are computed once on the full gene set; the bootstrap resamples the evaluation blocks only (it measures how results depend on which regulators are labelled, not noise from the expression profiles; section 9).

Tests (all one-sided, bootstrap p-values, as in the bridging check):
- (a) each primary beats CLR: p for log(Q_primary / Q_CLR) <= 0.
- (b) no comparator beats each primary: for each comparator X, p for log(Q_X / Q_primary) <= 0 (a small p means X is significantly better than the primary). Comparators for A1: A2, A4, A5. Comparators for A5: A1, A2, A4. CLR is covered by (a).

Multiplicity: Holm correction within each primary across its three comparator tests in (b). Across the two primaries, Holm over the two (a) tests, and Holm over the two per-primary smallest (b) adjusted p-values. All adjusted and unadjusted p-values are reported. Significance level 0.05. **[PI]** Because (b) is a test where non-rejection supports the claim, Holm adjustment favours the primaries; the PI should decide whether the decision rule uses the adjusted p-values (as proposed) or the unadjusted ones (stricter against the primaries).

A non-significant (b) result means "no comparator was detectably better at the resolution of the minimum detectable difference", not "the arms are equal".

## 7. Descriptive read-outs (no decision attached)

- Clipped versus unclipped read-out (A1 vs A2; A5 vs A4): pre-stated expectation, they differ by less than 3 percent per axis; no direction claimed.
- Scale check: score at log2 temperature -1 and +1 (and 0), to show where the optimum lies in this organism. Descriptive only; the temperature is not changed.
- Human-style complex score, only if a usable complex truth exists (section 3, item 8).
- Per-axis scores, regret and its interval, share of replicates in which each arm is best, per-regulator influence (symmetric analyses only: no regulator is removed to improve a score).

## 8. Power statement (from the power audit)

Expected half-width of the 95 percent regret interval by number of regulator blocks N, median over datasets: all six datasets 0.175 (N = 25), 0.124 (50), 0.088 (100), 0.062 (200); yeast and Kemmeren 0.316, 0.223, 0.158, 0.112. Minimum detectable difference in log Q (80 percent power, one-sided alpha 0.05, 2.49 times the standard error): against CLR about 0.16 to 0.46 on a dataset with 114 to 198 regulators (0.31 to 0.70 at N = 50); against A4 or A5 about 0.12 to 0.24 at N near 100 to 200. The number of regulator blocks N will be entered at freeze. Verified public numbers: Nicolas compendium 269 arrays over 104 conditions, which is fewer expression profiles than every spent dataset; the sealed truth's regulator count could not be verified.

## 9. What the test can and cannot resolve

It can detect an advantage over CLR of roughly 0.2 to 0.5 in log Q, if N is near 100 or more, and a comparator that is ahead of a primary by more than about 0.1 to 0.3 in log Q. It cannot resolve "within 5 percent", differences between A1, A5 and A4 below the minimum detectable difference, or equivalence. The bootstrap does not include the sampling noise of the expression profiles, which is larger here than in the spent datasets because the compendium is smaller. If N is below 50 the result is reported as an estimate with its interval and no pass or fail is declared.

## 10. Disclosures (to be printed with the result)

- The choice of A1 and A5 as co-primaries was informed by spent truths. A1 is the simpler primary. A5 was added because, over six spent datasets, it has the lowest worst-case regret (A5 maximum 10.1 percent, mean 3.0; A1 maximum 25.8 percent on Kemmeren, mean 5.0).
- The best temperature differed by organism: E. coli about log2 temperature -0.5 to 0, human 0 to +0.5, yeast about +1. A fixed unit temperature is therefore not expected to be optimal everywhere.
- Kemmeren is a known weak case for A1 (regret 25.8 percent; co-membership with CYC2008 complexes).
- A dependence on the popularity of target genes was found on E. coli (stationary-probability correction hurts complexes and unit temperature); no such correction is part of any arm.
- Success is not defined as "within 5 percent", because one dataset with about 100 regulators resolves only about plus or minus 9 to 16 percent.
- The method's 2007 ancestor: the 2007 CLR software had both a Euclidean and a Stouffer combination; the paper used Euclidean only (statement from the PI; archived copies in the project show only Euclidean).

## 11. Outcomes

- Pass (per primary): test (a) significant after Holm, and no comparator significantly better after Holm. Report both primaries; the project claim stands for those that pass.
- Partial pass: (a) holds but a comparator is significantly better than a primary (for example A5 ahead of A1), or one primary passes and the other does not. Report all as they are; the surviving primary is named as such, and the other is reported as failed.
- Inconclusive: the point estimate of log(Q_primary / Q_CLR) is positive but test (a) is not significant. Report the interval and the minimum detectable difference; no claim.
- Fail: the point estimate of log(Q_primary / Q_CLR) is zero or negative, or a comparator is better by more than its minimum detectable difference. The failure is the headline held-out result. No substitute arms, no removal of top regulators, no new read-outs, no changed truth rules after unsealing. Cause analysis may be reported as clearly labelled post-hoc description.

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
