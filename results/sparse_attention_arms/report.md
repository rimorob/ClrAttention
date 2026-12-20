# Sparse attention, empirical Bayes and Berk-Jones arms: results

Exploratory and descriptive; spent truths; nothing here changes the registered tcaCLR. Plan: docs/plans/sparse_attention_eb_bj_plan.md (not edited). All numbers are read from the CSV files in this directory.

## Gates before any scoring

| dataset | checks | all_passed | max_abs_diff |
|---|---|---|---|
| M3D | 15 | TRUE | 7.8e-14 |
| EcoMAC | 15 | TRUE | 3.6e-14 |
| K562 | 19 | TRUE | 7.1e-14 |
| HepG2 | 19 | TRUE | 6.4e-14 |

Unit tests of the sort-based sparsemax and 1.5-entmax against bisection solvers: see unit_tests.csv (all within 1e-9).

## Stage 1 (truth-free, M3D and EcoMAC): support and effective partners, observed against 10 held-out permutations

Support = number of partners with a positive weight (an abstaining gene has support 0 and attends to itself); effective partners = exp(entropy) of the partner weights; permuted values are the median over permutations 1 to 10 of the per-permutation median. Gate: median effective partners in [1.5, 40], share of genes with support 1 at most 0.5, share abstaining at most 0.25, on both datasets (observed rows). Separation (ratio outside [0.8, 1.25]) is reported, not gated.

| arm | M3D support obs / perm | M3D eff. partners obs | M3D share support 1 | M3D share abstain | M3D ratio | M3D separated | EcoMAC support obs / perm | EcoMAC eff. partners obs | EcoMAC share support 1 | EcoMAC share abstain | EcoMAC ratio | EcoMAC separated | passes gate |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| UT (capped) | 50 / 50 | 23.48 | 0.00 | 0.00 | 1.00 | FALSE | 50 / 50 | 17.39 | 0.00 | 0.00 | 1.00 | FALSE | TRUE |
| SPARSEMAX (capped) | 2 / 2 | 1.64 | 0.37 | 0.00 | 1.00 | FALSE | 2 / 2 | 1.41 | 0.43 | 0.00 | 1.00 | FALSE | FALSE |
| SPARSEMAX (uncapped) | 2 / 2 | 1.64 | 0.37 | 0.00 | 1.00 | FALSE | 2 / 2 | 1.41 | 0.43 | 0.00 | 1.00 | FALSE | FALSE |
| ENTMAX15 (capped) | 4 / 4 | 2.40 | 0.19 | 0.00 | 1.00 | FALSE | 3 / 6 | 2.00 | 0.25 | 0.00 | 0.50 | TRUE | TRUE |
| ENTMAX15 (uncapped) | 4 / 4 | 2.40 | 0.19 | 0.00 | 1.00 | FALSE | 3 / 6 | 2.00 | 0.25 | 0.00 | 0.50 | TRUE | TRUE |
| EB-ASH (capped) | 50 / 50 | 46.40 | 0.00 | 0.09 | 1.00 | FALSE | 50 / 50 | 45.44 | 0.00 | 0.07 | 1.00 | FALSE | FALSE |
| EB-ASH (uncapped) | 2054 / 2009.5 | 367.98 | 0.00 | 0.08 | 1.02 | FALSE | 2024 / 2202 | 346.83 | 0.00 | 0.06 | 0.92 | FALSE | FALSE |
| EB-LFDR (capped) | 50 / 50 | 50.00 | 0.01 | 0.19 | 1.00 | FALSE | 50 / 50 | 50.00 | 0.02 | 0.17 | 1.00 | FALSE | FALSE |
| EB-LFDR (uncapped) | 1233 / 1301 | 881.51 | 0.01 | 0.19 | 0.95 | FALSE | 1201 / 1289 | 845.69 | 0.02 | 0.17 | 0.93 | FALSE | FALSE |
| BERKJONES (capped) | 39 / 50 | 40.00 | 0.07 | 0.01 | 0.78 | TRUE | 32 / 50 | 32.00 | 0.08 | 0.01 | 0.64 | TRUE | TRUE |
| BERKJONES (uncapped) | 39 / 62.5 | 40.00 | 0.07 | 0.01 | 0.62 | TRUE | 32 / 55 | 32.00 | 0.08 | 0.01 | 0.58 | TRUE | TRUE |
| HCU (capped (as stored)) | 36 / 46 | 36.00 | 0.01 | 0.00 | 0.78 | TRUE | 33 / 25 | 33.00 | 0.01 | 0.00 | 1.32 | TRUE | TRUE |
| SPARSEMAX (capped, logits s/2) | 3 / 3 | 2.34 | 0.19 | 0.00 | 1.00 | FALSE | 3 / 4 | 2.00 | 0.25 | 0.00 | 0.75 | TRUE | TRUE |
| SPARSEMAX (capped, logits s/4) | 5 / 5 | 3.84 | 0.08 | 0.00 | 1.00 | FALSE | 5 / 6 | 3.32 | 0.11 | 0.00 | 0.83 | FALSE | TRUE |
| ENTMAX15 (capped, logits s/2) | 13 / 11 | 5.34 | 0.08 | 0.00 | 1.18 | FALSE | 9 / 17 | 4.19 | 0.11 | 0.00 | 0.53 | TRUE | TRUE |
| ENTMAX15 (capped, logits s/4) | 43 / 32 | 15.72 | 0.02 | 0.00 | 1.34 | TRUE | 35 / 50 | 12.18 | 0.04 | 0.00 | 0.70 | TRUE | TRUE |

Higher-criticism reference sizes (uncapped k*, Gaussian p): 
| arm | M3D support obs / perm | EcoMAC support obs / perm |
|---|---|---|
| Higher-criticism k* (uncapped) | 36 / 46 | 33 / 25 |

Arms and versions failing the gate (not scored in Stage 2): SPARSEMAX (capped); SPARSEMAX (uncapped); EB-ASH (capped); EB-ASH (uncapped); EB-LFDR (capped); EB-LFDR (uncapped).

## Stage 2 (scoring): TF-to-gene and co-membership AUPR / base, complexes (human only), Q and regret

| dataset | method | TF-to-gene | co-membership | complexes | Q | regret |
|---|---|---|---|---|---|---|
| M3D | CLR (2007 reference) | 4.704 | 1.441 | NA | 6.779 | 15.1% |
| M3D | tcaCLR local (registered) | 4.165 | 1.721 | NA | 7.167 | 10.2% |
| M3D | UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) | 4.947 | 1.614 | NA | 7.985 | 0.0% |
| M3D | One global temperature, 10 mean partners | 5.078 | 1.561 | NA | 7.929 | 0.7% |
| M3D | tcaCLR symmetrised-log | 4.509 | 1.733 | NA | 7.813 | 2.2% |
| M3D | Flat-50 attention | 2.719 | 1.596 | NA | 4.339 | 45.7% |
| M3D | tcaCLR2 (walk depth from spectral edge) | 3.254 | 1.783 | NA | 5.804 | 27.3% |
| M3D | ENTMAX15 (capped) | 1.173 | 1.009 | NA | 1.184 | 85.2% |
| M3D | ENTMAX15 (uncapped) | 1.173 | 1.009 | NA | 1.184 | 85.2% |
| M3D | BERKJONES (capped) | 2.384 | 1.573 | NA | 3.750 | 53.0% |
| M3D | BERKJONES (uncapped) | 2.307 | 1.586 | NA | 3.659 | 54.2% |
| M3D | HCU (capped (as stored)) | 3.263 | 1.661 | NA | 5.420 | 32.1% |
| M3D | SPARSEMAX (capped, logits s/1; arm failed the gate) | 1.147 | 1.008 | NA | 1.156 | 85.5% |
| M3D | SPARSEMAX (capped, logits s/2) | 1.173 | 1.007 | NA | 1.181 | 85.2% |
| M3D | SPARSEMAX (capped, logits s/4) | 1.297 | 1.021 | NA | 1.324 | 83.4% |
| M3D | ENTMAX15 (capped, logits s/2) | 1.366 | 1.084 | NA | 1.481 | 81.5% |
| M3D | ENTMAX15 (capped, logits s/4) | 3.046 | 1.375 | NA | 4.188 | 47.6% |
| EcoMAC | CLR (2007 reference) | 3.714 | 1.387 | NA | 5.151 | 31.3% |
| EcoMAC | tcaCLR local (registered) | 4.064 | 1.718 | NA | 6.983 | 6.9% |
| EcoMAC | UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) | 4.461 | 1.587 | NA | 7.082 | 5.6% |
| EcoMAC | One global temperature, 10 mean partners | 4.404 | 1.550 | NA | 6.827 | 9.0% |
| EcoMAC | tcaCLR symmetrised-log | 4.303 | 1.742 | NA | 7.499 | 0.0% |
| EcoMAC | Flat-50 attention | 2.458 | 1.550 | NA | 3.810 | 49.2% |
| EcoMAC | tcaCLR2 (walk depth from spectral edge) | 3.584 | 1.767 | NA | 6.333 | 15.5% |
| EcoMAC | ENTMAX15 (capped) | 1.186 | 1.003 | NA | 1.190 | 84.1% |
| EcoMAC | ENTMAX15 (uncapped) | 1.186 | 1.003 | NA | 1.190 | 84.1% |
| EcoMAC | BERKJONES (capped) | 2.881 | 1.534 | NA | 4.418 | 41.1% |
| EcoMAC | BERKJONES (uncapped) | 2.913 | 1.529 | NA | 4.454 | 40.6% |
| EcoMAC | HCU (capped (as stored)) | 2.848 | 1.679 | NA | 4.783 | 36.2% |
| EcoMAC | SPARSEMAX (capped, logits s/1; arm failed the gate) | 1.161 | 1.007 | NA | 1.169 | 84.4% |
| EcoMAC | SPARSEMAX (capped, logits s/2) | 1.142 | 1.005 | NA | 1.148 | 84.7% |
| EcoMAC | SPARSEMAX (capped, logits s/4) | 1.344 | 1.033 | NA | 1.388 | 81.5% |
| EcoMAC | ENTMAX15 (capped, logits s/2) | 1.399 | 1.108 | NA | 1.551 | 79.3% |
| EcoMAC | ENTMAX15 (capped, logits s/4) | 2.080 | 1.350 | NA | 2.809 | 62.5% |
| K562 | CLR (2007 reference) | 1.200 | 1.060 | 6.39 | 1.272 | 21.2% |
| K562 | tcaCLR local (registered) | 1.413 | 1.112 | 7.95 | 1.572 | 2.6% |
| K562 | UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) | 1.436 | 1.104 | 8.12 | 1.586 | 1.7% |
| K562 | One global temperature, 10 mean partners | 1.362 | 1.098 | 7.62 | 1.495 | 7.3% |
| K562 | tcaCLR symmetrised-log | 1.411 | 1.144 | 7.38 | 1.613 | 0.0% |
| K562 | Flat-50 attention | 1.233 | 1.090 | 9.17 | 1.345 | 16.7% |
| K562 | tcaCLR2 (walk depth from spectral edge) | 1.383 | 1.082 | 7.83 | 1.497 | 7.2% |
| K562 | ENTMAX15 (capped) | 1.153 | 1.040 | 1.41 | 1.200 | 25.7% |
| K562 | ENTMAX15 (uncapped) | 1.153 | 1.040 | 1.41 | 1.200 | 25.7% |
| K562 | BERKJONES (capped) | 1.307 | 1.097 | 8.68 | 1.434 | 11.1% |
| K562 | BERKJONES (uncapped) | 1.350 | 1.089 | 5.86 | 1.470 | 8.9% |
| K562 | HCU (capped (as stored)) | 1.255 | 1.099 | 9.05 | 1.380 | 14.5% |
| K562 | SPARSEMAX (capped, logits s/1; arm failed the gate) | 1.001 | 1.003 | 1.06 | 1.004 | 37.8% |
| K562 | SPARSEMAX (capped, logits s/2) | 1.045 | 1.017 | 1.10 | 1.062 | 34.2% |
| K562 | SPARSEMAX (capped, logits s/4) | 1.241 | 1.072 | 1.58 | 1.330 | 17.6% |
| K562 | ENTMAX15 (capped, logits s/2) | 1.349 | 1.102 | 5.15 | 1.488 | 7.8% |
| K562 | ENTMAX15 (capped, logits s/4) | 1.363 | 1.107 | 8.05 | 1.510 | 6.4% |
| HepG2 | CLR (2007 reference) | 1.267 | 1.142 | 6.95 | 1.447 | 8.1% |
| HepG2 | tcaCLR local (registered) | 1.311 | 1.142 | 7.99 | 1.497 | 5.0% |
| HepG2 | UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) | 1.395 | 1.129 | 8.41 | 1.576 | 0.0% |
| HepG2 | One global temperature, 10 mean partners | 1.294 | 1.121 | 8.38 | 1.450 | 7.9% |
| HepG2 | tcaCLR symmetrised-log | 1.302 | 1.173 | 7.39 | 1.527 | 3.1% |
| HepG2 | Flat-50 attention | 1.307 | 1.136 | 6.60 | 1.485 | 5.8% |
| HepG2 | tcaCLR2 (walk depth from spectral edge) | 1.261 | 1.091 | 7.34 | 1.376 | 12.7% |
| HepG2 | ENTMAX15 (capped) | 0.918 | 1.036 | 2.07 | 0.950 | 39.7% |
| HepG2 | ENTMAX15 (uncapped) | 0.918 | 1.036 | 2.07 | 0.950 | 39.7% |
| HepG2 | BERKJONES (capped) | 1.382 | 1.136 | 6.60 | 1.570 | 0.3% |
| HepG2 | BERKJONES (uncapped) | 1.327 | 1.136 | 6.84 | 1.508 | 4.3% |
| HepG2 | HCU (capped (as stored)) | 1.315 | 1.140 | 6.59 | 1.500 | 4.8% |
| HepG2 | SPARSEMAX (capped, logits s/1; arm failed the gate) | 1.001 | 1.003 | 1.10 | 1.004 | 36.3% |
| HepG2 | SPARSEMAX (capped, logits s/2) | 0.963 | 1.018 | 1.22 | 0.980 | 37.8% |
| HepG2 | SPARSEMAX (capped, logits s/4) | 0.937 | 1.042 | 2.74 | 0.977 | 38.0% |
| HepG2 | ENTMAX15 (capped, logits s/2) | 1.158 | 1.093 | 7.53 | 1.265 | 19.7% |
| HepG2 | ENTMAX15 (capped, logits s/4) | 1.280 | 1.127 | 8.46 | 1.442 | 8.5% |

## Regret table next to the references

Regret = 1 - Q / Q_best, Q_best the best Q among the seven fixed references and all scored arms on that dataset. Negative regret means the method beats every reference and arm. Ladder rungs and the higher-criticism comparator are shown but are not in Q_best.

| method | role | constants | M3D | EcoMAC | K562 | HepG2 | max regret | mean regret |
|---|---|---|---|---|---|---|---|---|
| CLR (2007 reference) | reference | 0 | 15.1% | 31.3% | 21.2% | 8.1% | 31.3% | 18.9% |
| Flat-50 attention | reference | 1 | 45.7% | 49.2% | 16.7% | 5.8% | 49.2% | 29.3% |
| UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) | reference | 1 | 0.0% | 5.6% | 1.7% | 0.0% | 5.6% | 1.8% |
| tcaCLR local (registered) | reference | 2 | 10.2% | 6.9% | 2.6% | 5.0% | 10.2% | 6.2% |
| tcaCLR symmetrised-log | reference | NA | 2.2% | 0.0% | 0.0% | 3.1% | 3.1% | 1.3% |
| tcaCLR2 (walk depth from spectral edge) | reference | NA | 27.3% | 15.5% | 7.2% | 12.7% | 27.3% | 15.7% |
| One global temperature, 10 mean partners | reference | 2 | 0.7% | 9.0% | 7.3% | 7.9% | 9.0% | 6.2% |
| BERKJONES (capped) | arm | 2 | 53.0% | 41.1% | 11.1% | 0.3% | 53.0% | 26.4% |
| BERKJONES (uncapped) | arm | 1 | 54.2% | 40.6% | 8.9% | 4.3% | 54.2% | 27.0% |
| ENTMAX15 (capped) | arm | 2 | 85.2% | 84.1% | 25.7% | 39.7% | 85.2% | 58.7% |
| ENTMAX15 (uncapped) | arm | 1 | 85.2% | 84.1% | 25.7% | 39.7% | 85.2% | 58.7% |
| HCU (capped (as stored)) | comparator | 2 | 32.1% | 36.2% | 14.5% | 4.8% | 36.2% | 21.9% |
| ENTMAX15 (capped, logits s/2) | ladder | 3 | 81.5% | 79.3% | 7.8% | 19.7% | 81.5% | 47.1% |
| ENTMAX15 (capped, logits s/4) | ladder | 3 | 47.6% | 62.5% | 6.4% | 8.5% | 62.5% | 31.2% |
| SPARSEMAX (capped, logits s/1; arm failed the gate) | ladder | 1 | 85.5% | 84.4% | 37.8% | 36.3% | 85.5% | 61.0% |
| SPARSEMAX (capped, logits s/2) | ladder | 2 | 85.2% | 84.7% | 34.2% | 37.8% | 85.2% | 60.5% |
| SPARSEMAX (capped, logits s/4) | ladder | 2 | 83.4% | 81.5% | 17.6% | 38.0% | 83.4% | 55.1% |

## Why the sparse arms fail: share of gene pairs with P^9 exactly 0 (unreachable; the read-out sets them to 0)

| method | M3D | EcoMAC | K562 | HepG2 |
|---|---|---|---|---|
| UT (capped) | 0.0007 | 0.0010 | 0.0028 | 0.0082 |
| local | 0.0007 | 0.0010 | 0.0028 | 0.0082 |
| FLAT50 | 0.0007 | 0.0010 | 0.0028 | 0.0082 |
| SPARSEMAX (capped) | 0.9919 | 0.9952 | 0.9672 | 0.9840 |
| ENTMAX15 (capped) | 0.6265 | 0.6926 | 0.2761 | 0.4191 |
| ENTMAX15 (uncapped) | 0.6265 | 0.6926 | 0.2761 | 0.4191 |
| BERKJONES (capped) | 0.1078 | 0.0963 | 0.1157 | 0.0820 |
| BERKJONES (uncapped) | 0.1030 | 0.0912 | 0.0842 | 0.0531 |
| HCU (capped (as stored)) | 0.0063 | 0.0060 | 0.0358 | 0.0370 |
| SPARSEMAX (capped, logits s/2) | 0.9171 | 0.9493 | 0.7434 | 0.8005 |
| SPARSEMAX (capped, logits s/4) | 0.5452 | 0.5795 | 0.2969 | 0.3964 |
| ENTMAX15 (capped, logits s/2) | 0.2405 | 0.2720 | 0.0401 | 0.0458 |
| ENTMAX15 (capped, logits s/4) | 0.0944 | 0.1010 | 0.0055 | 0.0108 |

## Reading of section 5, applied literally

An arm is parameter-light and competitive if its maximum regret is at most UT's (5.6%) plus 1 percentage point AND it has fewer fixed constants than UT (1).

| arm | max_regret | UT_max_regret_plus_1pp | within_1pp_of_UT | constants | fewer_than_UT | parameter_light_and_competitive |
|---|---|---|---|---|---|---|
| BERKJONES (capped) | 53.0% | 6.6% | FALSE | 2 | FALSE | FALSE |
| BERKJONES (uncapped) | 54.2% | 6.6% | FALSE | 1 | FALSE | FALSE |
| ENTMAX15 (capped) | 85.2% | 6.6% | FALSE | 2 | FALSE | FALSE |
| ENTMAX15 (uncapped) | 85.2% | 6.6% | FALSE | 1 | FALSE | FALSE |

Conclusion: no arm meets both conditions, so the cap (or a temperature) cannot be removed within epsilon by these rules and UT stays the reference.

Sensitivity (reported, not a second test): regret against the best rung of the stored global-temperature and local-width ladders.

| arm | max_regret | UT_max_regret_plus_1pp | within_1pp_of_UT | constants | fewer_than_UT | parameter_light_and_competitive |
|---|---|---|---|---|---|---|
| BERKJONES (capped) | 53.2% | 2.0% | FALSE | 2 | FALSE | FALSE |
| BERKJONES (uncapped) | 54.3% | 2.0% | FALSE | 1 | FALSE | FALSE |
| ENTMAX15 (capped) | 85.2% | 2.0% | FALSE | 2 | FALSE | FALSE |
| ENTMAX15 (uncapped) | 85.2% | 2.0% | FALSE | 1 | FALSE | FALSE |

## Predictions

1. **HELD (2 of 10 clauses not evaluable)**
2. **FAILED**
3. **FAILED (2 of 4 clauses not evaluable)**
4. **FAILED**
5. **HELD**

Clause by clause (rule: a prediction is FAILED if any evaluable clause failed, HELD if all evaluable clauses held; clauses on arms that failed Stage 1 and so were not scored are not evaluable; for sparsemax (capped) the regret clause uses the descriptive tau 1 rung of the scale ladder, which is the same operator). Interpretations fixed before reading results: 'within X percent' is two-sided on Q / Q_reference except prediction 2, where 'reaching within 5 percent' is Q >= 0.95 Q_UT; sparsemax and 1.5-entmax both must reach it for prediction 2; the ordering clause of prediction 1 uses mean regret over the four datasets.

| prediction | clause | result | detail |
|---|---|---|---|
| 1 | sparsemax (capped): median support 1 to 3 on both E. coli sets | held | M3D 2, EcoMAC 2 |
| 1 | sparsemax (capped): sharper than local (median effective partners below 10) | held | M3D 1.64, EcoMAC 1.41 |
| 1 | sparsemax (capped): regret above 10 percent on at least two datasets | held | M3D 85.5%, EcoMAC 84.4%, K562 37.8%, HepG2 36.3% (from the descriptive tau 1 rung; the arm failed the gate) |
| 1 | sparsemax (uncapped): median support 1 to 3 on both E. coli sets | held | M3D 2, EcoMAC 2 |
| 1 | sparsemax (uncapped): sharper than local (median effective partners below 10) | held | M3D 1.64, EcoMAC 1.41 |
| 1 | sparsemax (uncapped): regret above 10 percent on at least two datasets | not evaluable | not scored (failed the Stage 1 gate) |
| 1 | 1.5-entmax (capped): median support 3 to 10 on both E. coli sets | held | M3D 4, EcoMAC 3 |
| 1 | 1.5-entmax (capped): mean regret between UT and sparsemax (capped) | held | mean regret: UT 1.8%, entmax 58.7%, sparsemax 61.0% |
| 1 | 1.5-entmax (uncapped): median support 3 to 10 on both E. coli sets | held | M3D 4, EcoMAC 3 |
| 1 | 1.5-entmax (uncapped): mean regret between UT and sparsemax (uncapped) | not evaluable | mean regret: UT 1.8%, entmax 58.7%, sparsemax not scored |
| 2 | sparsemax ladder: tau 2 or 4 within 5 percent of UT (Q >= 0.95 Q_UT) on at least two datasets | failed | M3D 0.166 of UT (tau 4); EcoMAC 0.196 of UT (tau 4); K562 0.839 of UT (tau 4); HepG2 0.622 of UT (tau 2) |
| 2 | 1.5-entmax ladder: tau 2 or 4 within 5 percent of UT (Q >= 0.95 Q_UT) on at least two datasets | failed | M3D 0.524 of UT (tau 4); EcoMAC 0.397 of UT (tau 4); K562 0.952 of UT (tau 4); HepG2 0.915 of UT (tau 4) |
| 3 | adaptive shrinkage (capped): observed support separates from permuted (ratio outside 0.8 to 1.25) on both E. coli sets | failed | ratio M3D 1.00, EcoMAC 1.00 |
| 3 | adaptive shrinkage (capped): Q within 10 percent of UT on all four datasets | not evaluable | not scored (failed the Stage 1 gate) |
| 3 | adaptive shrinkage (uncapped): observed support separates from permuted (ratio outside 0.8 to 1.25) on both E. coli sets | failed | ratio M3D 1.02, EcoMAC 0.92 |
| 3 | adaptive shrinkage (uncapped): Q within 10 percent of UT on all four datasets | not evaluable | not scored (failed the Stage 1 gate) |
| 4 | Berk-Jones (capped): median set size within 30 percent of the higher-criticism sizes on both E. coli sets | held | ratio M3D 1.08, EcoMAC 0.97 (sizes 39 and 32 against 36 and 33) |
| 4 | Berk-Jones (capped): observed not separated from permuted (ratio inside 0.8 to 1.25) on at least one E. coli set | failed | ratio M3D 0.78, EcoMAC 0.64 |
| 4 | Berk-Jones (capped): Q within 5 percent of higher-criticism uniform on all four datasets | failed | M3D 0.692, EcoMAC 0.924, K562 1.040, HepG2 1.047 |
| 4 | Berk-Jones (uncapped): median set size within 30 percent of the higher-criticism sizes on both E. coli sets | held | ratio M3D 1.08, EcoMAC 0.97 (sizes 39 and 32 against 36 and 33) |
| 4 | Berk-Jones (uncapped): observed not separated from permuted (ratio inside 0.8 to 1.25) on at least one E. coli set | failed | ratio M3D 0.62, EcoMAC 0.58 |
| 4 | Berk-Jones (uncapped): Q within 5 percent of higher-criticism uniform on all four datasets | failed | M3D 0.675, EcoMAC 0.931, K562 1.065, HepG2 1.005 |
| 5 | no scored arm has a lower maximum regret than UT | held | UT max regret 5.6%; lowest arm max regret 53.0% (BERKJONES (capped)) |

## Parameter-count table (fixed constants counted as in section 1)

| method | version | fixed constants beyond depth 9 and laziness 0.5 | count |
|---|---|---|---|
| UT | capped | cap 50 | 1 |
| SPARSEMAX | capped (also the tau 1 rung) | cap 50 | 1 |
| SPARSEMAX | uncapped | none | 0 |
| ENTMAX15 | capped (also the tau 1 rung) | cap 50, order 1.5 | 2 |
| ENTMAX15 | uncapped | order 1.5 | 1 |
| EB-ASH | capped | cap 50 | 1 |
| EB-ASH | uncapped | none (package defaults) | 0 |
| EB-LFDR | capped | cap 50 | 1 |
| EB-LFDR | uncapped | none (package defaults) | 0 |
| BERKJONES | capped | cap 50, row fraction 0.1 | 2 |
| BERKJONES | uncapped | row fraction 0.1 | 1 |
| HCU | capped (as stored) | cap 50, row fraction 0.1 | 2 |
| SPARSEMAX | capped, logits s/2 | cap 50, temperature | 2 |
| SPARSEMAX | capped, logits s/4 | cap 50, temperature | 2 |
| ENTMAX15 | capped, logits s/2 | cap 50, order 1.5, temperature | 3 |
| ENTMAX15 | capped, logits s/4 | cap 50, order 1.5, temperature | 3 |
| CLR (2007 reference) |  | none | 0 |
| tcaCLR local (registered) |  | effective partners 10, cap 50 | 2 |
| UT: softmax at unit temperature over top 50 (global ladder log2 tau 0) |  | cap 50 (temperature 1 is the unit) | 1 |
| One global temperature, 10 mean partners |  | temperature (from 10 mean partners), cap 50 | 2 |
| tcaCLR symmetrised-log |  | not counted | NA |
| Flat-50 attention |  | cap 50 | 1 |
| tcaCLR2 (walk depth from spectral edge) |  | not counted | NA |

## Choices where the plan was silent or ambiguous (fixed before any number)

- Empirical Bayes, adaptive shrinkage: ashr with mixcompdist = "normal" (the plan says normal mixture prior; the package default mixture is uniform), standard error 1, all other defaults; input = the correlation-corrected unclipped Stouffer t of part 4 (null N(0,1)); weights 1 - lfdr of the candidates; a row whose raw weights sum below 1, or whose fit failed, abstains.
- Empirical Bayes, Efron local false discovery rate: package locfdr with nulltype = 2 (central matching, as the plan states; the package default is nulltype 1, maximum likelihood), plot = 0, other defaults; a row where the package stops ("CM estimation failed") abstains and is counted as abstaining; no fallback fit.
- Berk-Jones: one-sided statistic n KL(k/n || p_(k)) over k up to 10 percent of n with k/n > p_(k), on the Gaussian upper-tail p of part 4's arm H-G; no further restriction (the higher-criticism filter p_(k) >= 1/n is not applied, as the plan names only the 10 percent restriction); k* = 0 abstains; sets ranked by p.
- Capped versions: the registered top-50 positive candidates by score (equal to gt_topmat, checked); uncapped: all positive candidates. Berk-Jones and higher-criticism sets are ranked by p, not by score, as in part 4.
- Held-out permutations: all ten (seeds ED seed + 7000 + p, p = 1..10), the observed rho_hat applied to each; the separation ratio uses the median over permutations of the per-permutation median support (permutation 10 alone is in stage1_support.csv). The Stage 1 gate needs both datasets to pass.
- The scale-ladder rungs (tau 2 and 4) and the higher-criticism comparator are scored whatever their gate status (descriptive); tau 1 is the unit-scale arm itself.

