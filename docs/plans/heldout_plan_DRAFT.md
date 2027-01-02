# Held-out test on four organisms: pre-registration

**Status.** First freeze, 1 January 2027 (`heldout_freeze_1.md`). The file keeps its draft name because the scoring code refers to it. It replaces `bsub_preregistration_DRAFT.md` and `heldout_battery_DRAFT.md`, which are kept as history. The principal investigator decided on 1 January 2027 to treat the two held-out tests as one. The decisions in section 12 were made on 1 January 2027. **B. subtilis stays sealed until the principal investigator releases it.** No method has been scored on any dataset below, and no *B. subtilis* expression, regulon or operon file has been opened. The truth files of the other three organisms were opened for counting only. Independently reviewed 1 January 2027; the reviewer's fixes are included.

## 1. Question and claim

Do two fixed attention methods rank genes more accurately than the 2007 context likelihood of relatedness (CLR) on organisms that played no part in building them?

- **The test** rests on four organisms pooled: *M. tuberculosis*, *P. aeruginosa*, *Arabidopsis thaliana* and *B. subtilis*. No single organism is given its own pass or fail.
- **Every organism's own result is reported** as an estimate with its interval, whatever it shows.
- **Human and mouse datasets** are a separate replication group, reported as estimates only (section 8).

## 2. Methods (fixed; no constant changes for any dataset)

| Method | Attention | Read-out | Role |
|---|---|---|---|
| Unit width | attention width 1 for every gene; every other gene a partner; no clipping | row z of log P^9, combined by Stouffer | primary |
| Local width | 10 effective partners per gene; every other gene a partner; no clipping | symmetrised logarithm of P^9 | primary |
| CLR 2007 | none | Euclidean, negative z set to zero, as published | main comparison |
| Unit width, legacy | attention width 1; top 50 partners; clipped | clipped | reported beside the result |
| Local width, legacy (registered local attention) | 10 effective partners; top 50 partners; clipped | clipped | reported beside the result |
| Stouffer CLR, signed | none | Stouffer, sign kept | reported beside the result |

P is the matrix of step probabilities of a lazy walk (half the time it stays put, half the time it moves by attention); P^9 is that walk after 9 steps. Neither primary is named as first: local against unit width is unresolved on the six earlier datasets (log ratio +0.036, 95% interval -0.036 to +0.147).

**Score.** For one dataset,

$$Q = \frac{A_{\mathrm{TF}}}{b_{\mathrm{TF}}} \times \frac{A_{\mathrm{co}}}{b_{\mathrm{co}}}$$

where A_TF is the average precision for regulator-to-gene pairs, A_co the average precision for pairs of genes sharing a regulator (co-membership), and b_TF and b_co the average precision of a random ranking on the same pairs. Both factors are always reported separately too. The effect of a method is log(Q of the method / Q of CLR 2007).

## 3. The four organisms

| Organism | Expression | Profiles | Truth | Regulators | Status |
|---|---|---|---|---|---|
| *M. tuberculosis* | All public H37Rv RNA-seq (Yoo et al. 2022), log2(TPM + 1) | 647 | Two truths, counted once: binding (Minch et al. 2015) and overexpression response (Rustad et al. 2014) | 137 and 179; 194 in either; 178 clusters | Passes the inclusion rule |
| *P. aeruginosa* PAO1 | eADAGE Affymetrix compendium, RMA log2 | 1,051 | Binding (Huang et al. 2026; GSE241603, GSE271817), peak summit -150 to +70 from the start codon | 170; 95 clusters | Passes the inclusion rule; regulators overlap heavily |
| *Arabidopsis* | AtGenExpress ATH1, 31 series, RMA | 915 | In vitro binding (O'Malley et al. 2016): top 1,000 peaks per factor, gene start 0 to 1,000 base pairs downstream | 345; 132 clusters | Passes the inclusion rule under this truth rule |
| *B. subtilis* | Nicolas et al. 2012 tiling arrays, GSE27219 | 269 arrays, 104 conditions | SubtiWiki regulons, release to be fixed | Unknown until release; about 100 assumed | **Sealed** |

Sources, file locations and per-dataset notes are in section 2 of `heldout_battery_DRAFT.md` and in `arabidopsis_truth_rule.md`.

## 4. Data and truth rules (the same for all four)

1. **Expression.** The published log-scale matrix as distributed, run through the same code as the six earlier datasets. Arabidopsis is the exception: RMA over all 915 raw files, already done. Genes with zero variance are removed; probe sets are collapsed to genes by the existing rule.
2. **Replicates.** Profiles as published, not averaged. Averaging per condition is reported as a sensitivity analysis for *M. tuberculosis* and *B. subtilis*; the other two tables carry no condition record.
3. **Genes and pairs scored.** Known regulators by genes with at least one known edge. Genes with no known edge are dropped.
4. **Co-membership.** Genes sharing a regulon of 5 to 500 genes, with same-operon pairs removed where an operon table exists. Same-operon regulator-to-target pairs stay in the main score, as in 2007; dropping them is a sensitivity analysis.
5. **Regulators.** Transcription factors only. For *B. subtilis*, sigma factors and regulatory RNAs are left out of the main analysis and added in a sensitivity analysis.
6. **Inclusion.** Checked on labels and counts only, never on a score:
   - at least 100 profiles;
   - at least 50 regulator clusters (section 5);
   - at least 20 co-membership groups;
   - regulator-to-gene base rate at most 0.10;
   - no expression sample comes from the experiments that produced the truth;
   - the truth was not inferred from co-variation of expression.

   Checked on 1 January 2027: the *M. tuberculosis* profiles are all RNA sequencing and its truths come from ChIP sequencing and microarrays; the *P. aeruginosa* profiles are all microarrays and its truth is ChIP sequencing. A condition that has not been verified counts as failed.

   A dataset that fails is excluded and reported as excluded, with the reason. For *B. subtilis*, item 7 replaces the last two conditions.
7. ***B. subtilis* truth and the Nicolas arrays.** SubtiWiki is curated from many papers, and some regulator-to-gene links may rest on the same arrays used here as expression data. *B. subtilis* is kept and this is disclosed (decision of the principal investigator, 1 January 2027).
   - A link is counted once, with the sources of all its rows united. A link with any source that cannot be traced is not called Nicolas-only.
   - After release, the counts-only script reports the share of links whose only cited source is the Nicolas study, and the share whose source cannot be traced.
   - The pooled result without the Nicolas-only links is always reported too.
   - *B. subtilis* leaves the pooled test only if Nicolas-only links are the vast majority, set here at more than 80%.

   What is known from published text, with no regulon file opened: the Nicolas study assigned promoters to **sigma factors** (2,935 promoters; doi:10.1126/science.1206848), and sigma factors are outside the main analysis (item 5). A database from 2008, before the arrays, already listed 120 binding factors and 1,475 regulatory relations from 947 papers (DBTBS, PMC2247474). SubtiWiki calls its links experimentally validated, and no passage read credits them to the arrays; the papers were not all readable in full, and none gives the evidence behind each link. A vast majority is therefore very unlikely, but the share is not known.

8. ***B. subtilis* files, rules written before any of them was opened.**
   - **Gene values.** The depositors' gene-level table on the log scale, if there is one. Otherwise a gene's value in an array is the median of the published normalised log2 signals of the probes lying wholly inside its coding sequence on the coding strand; genes with fewer than 3 such probes are dropped. No further normalisation.
   - **Names.** Genes are matched by locus tag where both tables give one; otherwise by gene name, first exactly and then ignoring upper and lower case, because regulators are often written as proteins (AbrB for *abrB*). A name that matches no gene or more than one is dropped and counted.
   - **Several rows for one gene** in the expression table: the mean, as for Arabidopsis.
   - **Regulator type.** As SubtiWiki labels it. A regulator with no label counts as a transcription factor only if SubtiWiki describes it as a DNA-binding or transcriptional regulator; the number of such cases is reported.
   - **Converting files.** If the released files do not fit the loader, a separate script rewrites them under these rules only. It is committed and logged before the counts are made, and it reads truth and expression in separate runs.

## 5. Noise in each organism's estimate

Two sources are measured and their variances added:
- **Which regulators are labelled.** Paired bootstrap, 1,000 replicates, the same resample for every method. Clusters of regulators with similar target sets are resampled together (average linkage, Jaccard index at least 0.25, computed from the truth alone). The plain regulator bootstrap is reported beside it. One draw of regulators drives both factors of Q.
- **Which profiles were measured.** 20 random halves of the profiles, drawn by whole study or condition where the records allow, with every method recomputed. *M. tuberculosis* (53 studies) and Arabidopsis (31 series) are halved by whole study and *B. subtilis* by condition. *P. aeruginosa* has no study record, so its halves are random profiles. The variance across halves estimates the variance of the full set. It may recover only about 80% of it, so the check on single organisms (section 6) has a false-alarm rate of about 6 to 7%, not 5%. The pooled test is hardly affected.

*M. tuberculosis* enters as the mean of its two truths' log ratios. Its bootstrap draws from the 194 regulators once per replicate and applies the draw to both truths; its clusters are computed on each regulator's targets from the two truths combined.

## 6. Pooled test

Random-effects average of the organisms' log ratios: restricted maximum likelihood for the spread between organisms, and the Hartung-Knapp-Sidik-Jonkman interval and test (t distribution with one degree of freedom fewer than the number of organisms), with the unmodified variance factor (no floor at 1).

**The test, for each primary:** its pooled log(Q / Q of CLR 2007) is above 0. One-sided, 0.05, Holm correction over the two primaries.

Printed beside the result, with no effect on the outcome:
- each primary against the two legacy versions, pooled, with intervals;
- any organism in which CLR 2007 is significantly better (combined variance, Holm over the organisms);
- unit against local width, and each primary against signed Stouffer CLR;
- a scree plot of the methods: pooled log ratio to CLR 2007 with its 95% interval, in rank order, with the test statistic t under each method and one dot per organism (`analysis/heldout_power/scree_plot.R`, fixed now; the version for the development datasets is `docs/figures/scree_methods_development.png`);
- each factor of Q, the spread between organisms, the prediction interval for a new organism, the equal-weight average, and the pooled result with each organism left out in turn.

## 7. Outcomes, per primary method

| Outcome | Definition |
|---|---|
| **Pass** | Significantly better than CLR 2007 in the pooled test |
| **Fail** | Significantly worse than CLR 2007 (pooled, one-sided, 0.05, Holm over the two primaries) |
| **Inconclusive** | Everything else. The estimate and interval are reported; no claim is made |

- **Both outcomes are always named together.** If one primary passes and the other does not, the same sentence says so.
- **Number of organisms.** With four or three included, the rules above apply. With two, estimates only. With one or none, the feasibility result only.
- **After scoring**, no method, dataset, truth rule or read-out is added, dropped or changed, and no regulator is removed.

## 8. Human and mouse replication group

CD4 T-cell Perturb-seq, GEUVADIS lymphoblastoid cells and mouse embryonic stem cells, under the same methods and noise rules. Estimates and intervals only: no pass or fail, and never pooled with the four organisms. Power for a test there was about 0.1 to 0.2. Several counts are still unverified, so this group may be frozen and scored later without holding up the four organisms.

## 9. Order of work

1. **Finish the software.** Both primaries and the final read-outs move into the package with shared tests. Loaders for all four organisms are written; the *B. subtilis* loader is written from public format descriptions only.
2. **First freeze, before B. subtilis is opened.** One commit records this plan, the code versions, accessions, file hashes, truth rules, random seed and the counts for the three organisms already counted.
3. **Release.** The principal investigator releases *B. subtilis* in writing.
4. **Counts only.** A script applies the frozen rules to *B. subtilis* and writes the number of regulators, clusters, groups and the inclusion verdict. It computes no score.
5. **Second freeze.** The counts and the verdict are committed. Between the freezes, only loader faults that stop a file being read may be fixed, and each is logged. After the second freeze no included organism may be withdrawn.
6. **Score all included organisms once.** Scores are written to files that nobody opens until every organism has finished. All are then read together, so no organism's result can affect another's handling. Completion is checked by file presence, row counts and the absence of missing values only. No result is printed while an included organism is unfinished. If a run cannot finish, that is first committed with its reason in `heldout_run_log.md`; the organism is then reported as not completed and the rules for the remaining number apply. Scoring stops if any data file, script or installed package differs from the committed list of file hashes (`heldout_manifest.tsv`), and a finished organism cannot be scored again.

7. **Update the truth inventory.** `docs/truth_inventory.md` is brought up to date and summarised with the result: which truths are now used, which are still unused, and what each is kept for.

A data problem or software bug found after the first freeze is logged, with time and reason, before the affected result is seen. A fix that changes any score is applied to every method and every organism.

## 10. Power (from the six earlier datasets only)

Code `analysis/heldout_power/hp_run.R`; tables `results/heldout_power/`. Each organism gets both noise sources at its own number of profiles and regulators. *B. subtilis* is set at 104 profiles and 100 regulators, and the other three at their counted regulator clusters: 178 for *M. tuberculosis*, 95 for *P. aeruginosa* and 132 for Arabidopsis. 20,000 simulated studies per row.

| If the new organisms behave like | Unit width beats CLR 2007 | Local width beats CLR 2007 | At least one does | At least one, without *B. subtilis* |
|---|---|---|---|---|
| a random mix of our yeast and *E. coli* data | 0.37 | 0.60 | **0.63** | 0.46 |
| *E. coli* | 0.70 | 0.59 | 0.75 | 0.55 |
| yeast | 0.15 | 0.64 | 0.64 | 0.43 |
| human perturbation data | 0.12 | 0.22 | 0.25 | 0.27 |
| the average of yeast and *E. coli*, spread between organisms 0.06 and 0.09 | 0.45 | 0.59 | 0.65 | 0.50 |
| the same, with twice that spread | 0.33 | 0.38 | 0.45 | 0.35 |
| no true difference | 0.03 | 0.03 | 0.05 | 0.05 |

Spread is the standard deviation between organisms of the log ratio, for unit and local width.

A method passes exactly when it beats CLR 2007, so the two middle columns are also the pass probabilities.

- **The *E. coli* row is the closest match to the plan,** because its truth is built the same way. Yeast co-membership used protein complexes, not regulons.
- **Otherwise the likeliest result for a method is inconclusive.** A fail is rare: 3% with no true difference, and 1% or less in the other rows.
- **All four organisms matter.** In the first row, losing any one of them lowers "at least one" from 0.63 to between 0.42 and 0.46. Only on human-like data does *B. subtilis* add nothing.
- **Limits.** Effects are borrowed from three organisms used in development. The number of *B. subtilis* regulators is assumed. At a looser overlap cut (Jaccard 0.10) *P. aeruginosa* would have only 35 clusters, so its regulator noise may be larger than assumed here; the bootstrap will measure it.

These figures replace every earlier power figure for the held-out tests. An earlier quick estimate for four organisms gave 0.88, 0.78 and 0.56 as the assumed spread grew. At the middle spread the figure here is 0.65, mainly because overlap between regulators is now counted.

## 11. Disclosures (printed with the result)

- Both primaries were chosen with knowledge of six datasets from three organisms (*E. coli*, yeast, human).
- Clipping and the partner limit were dropped on principle, before this plan, knowing that this cost about 10%. On those six datasets unit width scores about 10% below its legacy version (log ratio -0.107, 95% interval -0.213 to -0.047), almost all of it on yeast. Local width is not clearly different from its legacy version (-0.064, -0.208 to +0.072).
- On those datasets unit width averaged 20% above CLR 2007 and local width 24% above. On yeast DREAM5, unit width was below CLR 2007 on the full data (-0.06) and at every smaller size (-0.09 to -0.20); on HepG2 it was level or slightly below at smaller sizes.
- Comparisons with the legacy versions were taken out of the outcome on 1 January 2027 by the principal investigator, who wanted a simpler rule and had not been following the intermediate scores. This was before any held-out score, but after legacy unit width was known to score higher on yeast. If the new organisms behave like yeast, it changes unit width's chance of a fail from 0.54 to 0.01. The comparisons are printed beside the main result.
- *B. subtilis* is kept although some of its truth may rest on its own expression arrays (section 4, item 7). *C. glutamicum* was excluded earlier under a stricter reading of the same concern.
- The best attention width differed between the organisms used in development, so width 1 is not expected to be best everywhere.
- A width derived from each gene's own scores was tested once and lost; width 1 stayed.
- *B. subtilis* was first planned as a separate test that would never be pooled. It was moved into the group, before any of its data were opened, because power calculations on earlier data showed the separate test would most likely be inconclusive.
- *P. aeruginosa* is a close relative of *E. coli*. *M. tuberculosis*, *B. subtilis* and Arabidopsis are more distant.
- The *P. aeruginosa* table does not say which study each profile came from. Its noise from profiles is therefore probably understated, and its own interval too narrow. In simulation the pooled test was barely affected (false-alarm rate 0.050 to 0.055).
- Three of the truths are or include binding, which is not the same as regulation. Those for *M. tuberculosis* and *P. aeruginosa* come from strains that overexpress the factor. Some *M. tuberculosis* expression studies come from the laboratories that made its truth.

**What a pass would support:** the method ranks genes better than CLR 2007 on average across organisms like these four. **What it would not support:** that it is better in every organism, that it is within some percentage of the best method, or that the two primaries are equal.

## 12. Decisions for the principal investigator

**Decided on 1 January 2027**
- The two held-out tests are one.
- Comparisons with the legacy versions are reported and do not affect the outcome.
- *B. subtilis* stays in with a note unless the vast majority of its links rest on its own arrays.

**Accepted as recommended by the principal investigator on 1 January 2027**

1. **Overlap limit for *B. subtilis*:** 80% of links, counted as links and not as arrays.
2. **Expression set for *B. subtilis*:** GSE27219; the PY79 arrays and the RNA-seq compendium kept for later replication.
3. **SubtiWiki release:** the latest at the first freeze, downloaded by script after release, with its file hash recorded.
4. **Sigma factors and regulatory RNAs:** left out of the main analysis. This also removes the main route for overlap with the arrays.
5. **Operon table:** SubtiWiki operons, sealed with the truth.
6. **Array-to-gene mapping:** the depositors' gene-level table if there is one; otherwise a rule written before release.
7. **Replicates:** as published for all four, averaging as a sensitivity analysis. Power is about the same either way.
8. **Inclusion thresholds** in section 4, with the floor of 50 read on clusters.
9. ***P. aeruginosa* truth:** union of the two series, window -150 to +70; a target in both series as a sensitivity analysis.
10. **Arabidopsis truth rule** as in section 3, one native-DNA experiment per factor where available; top 500 peaks with the nearest gene as a sensitivity analysis.
11. **Half-samples:** 20 per organism, not 100. Power is the same with 20 as with 100, and 100 would be very slow for Arabidopsis.
12. **Human and mouse group:** estimates only, on its own timetable.

## 13. Where the two drafts differed

| Topic | *B. subtilis* draft | Group draft | Here |
|---|---|---|---|
| *B. subtilis* | separate test | never pooled | fourth organism |
| Legacy versions | part of the outcome | reported only | reported only |
| Two primaries | Holm | Holm, or unit width first | Holm |
| Failure | significantly worse, or beaten by a comparator with no significant gain over CLR 2007 | estimate at or below zero (replacement proposed) | significantly worse than CLR 2007 |
| CLR 2007 better in one organism | not applicable | blocks a pass | reported only; it never changed an outcome in the power simulations |
| Regret against the best method, and complex scores | reported | reported | dropped for the four organisms |
| Replicates | averaging preferred | as published | as published |
| Same-operon regulator-to-target pairs | removed | kept | kept |
| Half-samples | 100 | same procedure | 20 |
| Order of scoring | not applicable | one after another | all read together |
| Scores at other attention widths | reported | none | dropped; the width question is closed |

## 14. Checks made before the first freeze

- Not settled: whether GSE27219 has a gene-level table, and how SubtiWiki records the source of each link. Section 4, item 8 gives the rule for either case. If no source is recorded, the Nicolas-only share cannot be counted; *B. subtilis* then stays in and this is disclosed.
- Not settled: which rule gives the 81,009 peaks in the *P. aeruginosa* paper. It does not affect the truth used here, which takes all 117,553 deposited peaks.
- Done 1 January 2027: regulator clusters for *M. tuberculosis* and *P. aeruginosa* (`heldout_cluster_counts.md`). *P. aeruginosa* gives 39,347 regulator-to-gene pairs against 39,818 in the earlier count (1.2% fewer, probably retired gene identifiers); the annotation now on file is the one to freeze. The earlier figure of 140 regulators with targets in both series was wrong; it is 116.
- Done 1 January 2027: memory and time for Arabidopsis, from a test run with no truth loaded. One full run takes 57 minutes and 35 GB; 20 half-samples take about 18 hours in sequence.
- Done 1 January 2027: independent review of the scoring code. The statistics were confirmed; the faults found in the procedure were fixed, rechecked by the same reviewer in a full rehearsal on made-up data, and covered by 11 test files, all passing.
- Left for later, with the human and mouse group: the unverified counts listed in `heldout_battery_DRAFT.md`, section 9.
