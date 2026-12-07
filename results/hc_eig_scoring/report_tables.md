# hc_eig_scoring: report tables (descriptive; EXPLORATORY; E. coli M3D and EcoMAC, spent truths)

Units: AUPR/base = average precision divided by the positive rate (1 = chance). Pooled co-membership: same-operon pairs dropped. TF-to-gene edge: undirected, known regulator x every other gene. Arms: LOCAL registered per-gene softmax (10 effective partners); V2 one global temperature; FLAT50 uniform over top-50 positive candidates; HCU uniform over top min(k*,50) higher-criticism partners; HCL same sets weighted 1 - lfdr; EIG LOCAL rule plus eigengene nodes.

## Pooled co-membership AUPR/base, SC truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 1.718 | 1.550 | 1.550 | 1.679 | 1.701 | 1.714 |
| m3d | 1.721 | 1.561 | 1.596 | 1.661 | 1.673 | 1.722 |

## Pooled co-membership AUPR/base, all-evidence truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 1.581 | 1.428 | 1.504 | 1.566 | 1.569 | 1.578 |
| m3d | 1.555 | 1.440 | 1.508 | 1.540 | 1.544 | 1.557 |

## Pooled co-membership AUPR/base, complexes truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 26.286 | 23.431 | 26.520 | 26.803 | 25.563 | 26.752 |
| m3d | 26.102 | 21.164 | 26.039 | 27.567 | 26.534 | 26.183 |

## TF-to-gene edge AUPR/base, SC truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 5.558 | 6.657 | 3.006 | 3.548 | 3.836 | 5.562 |
| m3d | 5.840 | 7.818 | 3.467 | 4.348 | 4.649 | 5.837 |

## TF-to-gene edge AUPR/base, all-evidence truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 3.847 | 4.345 | 2.272 | 2.596 | 2.860 | 3.858 |
| m3d | 4.394 | 5.564 | 2.668 | 3.268 | 3.511 | 4.391 |

## Per-TF median AUROC, SC truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 0.599 | 0.573 | 0.568 | 0.568 | 0.570 | 0.589 |
| m3d | 0.627 | 0.605 | 0.579 | 0.614 | 0.613 | 0.625 |

## Per-TF median AUROC, all-evidence truth
| dataset | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | 0.593 | 0.549 | 0.575 | 0.562 | 0.565 | 0.589 |
| m3d | 0.621 | 0.597 | 0.569 | 0.579 | 0.582 | 0.610 |

## Effective partners per gene (exp of the entropy of the partner weights of the gene's attention row, self weight excluded; genes with no partner (abstaining or self-attending) excluded and counted)
| dataset | arm | n_genes_with_partners | n_self_only | mean | median | q10 | q90 |
|---|---|---|---|---|---|---|---|
| m3d | LOCAL | 4297 | 0 | 10.00 | 10.00 | 10.00 | 10.00 |
| m3d | V2 | 4297 | 0 | 10.00 | 5.44 | 1.03 | 26.84 |
| m3d | FLAT50 | 4297 | 0 | 50.00 | 50.00 | 50.00 | 50.00 |
| m3d | HCU | 4297 | 0 | 32.82 | 36.00 | 8.00 | 50.00 |
| m3d | HCL | 4271 | 26 | 32.60 | 35.00 | 8.00 | 50.00 |
| m3d | EIG | 4297 | 0 | 10.00 | 10.00 | 10.00 | 10.00 |
| ecomac | LOCAL | 4189 | 0 | 10.00 | 10.00 | 10.00 | 10.00 |
| ecomac | V2 | 4189 | 0 | 10.00 | 4.95 | 1.02 | 27.37 |
| ecomac | FLAT50 | 4189 | 0 | 50.00 | 50.00 | 50.00 | 50.00 |
| ecomac | HCU | 4189 | 0 | 32.03 | 33.00 | 9.00 | 50.00 |
| ecomac | HCL | 4165 | 24 | 31.52 | 32.00 | 8.91 | 50.00 |
| ecomac | EIG | 4189 | 0 | 10.00 | 10.00 | 10.00 | 10.00 |

## Eigengene screen (40 eigengenes; drop if single-gene R2 >= 0.8 or 3-gene R2 >= 0.9 on the recomputed matched eigengene)
- m3d: 1 of 40 dropped; eigengene 1 (best gene b3255, R2 1/3 genes recomputed 0.887/0.958); max recomputed R2 among kept: single 0.682, three 0.853; min match correlation 0.704
- ecomac: 0 of 40 dropped; none; max recomputed R2 among kept: single 0.656, three 0.891; min match correlation 0.718
(full 40-row tables: eig_screen_<ds>.csv)

## Per-regulon AP (SC regulons, size = member genes; paired ratio = AP of the arm / AP of LOCAL on the same regulon; wins = ratio above 1)
### evidence level SC
m3d: median paired ratio vs LOCAL (wins/losses)
| size_bin | n_regulons | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| 5-9 | 71 | 0.995 (34/36) | 0.752 (14/57) | 0.853 (24/47) | 0.861 (23/48) | 0.999 (27/41) |
| 10-29 | 43 | 0.955 (20/23) | 0.771 (9/34) | 0.843 (11/32) | 0.859 (12/31) | 1.001 (25/18) |
| 30-99 | 20 | 0.921 (6/14) | 0.875 (3/17) | 0.918 (4/16) | 0.918 (6/14) | 1.001 (12/8) |
| 100+ | 10 | 0.896 (2/8) | 0.898 (3/7) | 0.949 (2/8) | 0.967 (3/7) | 1.001 (6/4) |
| 30 or more | 30 | 0.916 (8/22) | 0.898 (6/24) | 0.939 (6/24) | 0.956 (9/21) | 1.001 (18/12) |
| all | 144 | 0.956 (62/81) | 0.807 (29/115) | 0.877 (41/103) | 0.882 (44/100) | 1.000 (70/71) |

ecomac: median paired ratio vs LOCAL (wins/losses)
| size_bin | n_regulons | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| 5-9 | 66 | 1.002 (33/30) | 0.845 (20/46) | 0.909 (23/43) | 0.927 (21/43) | 0.998 (25/37) |
| 10-29 | 42 | 1.011 (23/19) | 0.585 (6/36) | 0.784 (11/31) | 0.847 (13/29) | 1.004 (25/17) |
| 30-99 | 20 | 0.945 (4/16) | 0.767 (0/20) | 0.891 (4/16) | 0.887 (3/17) | 0.999 (8/12) |
| 100+ | 10 | 0.911 (3/7) | 0.885 (1/9) | 0.963 (3/7) | 0.971 (4/6) | 0.998 (3/7) |
| 30 or more | 30 | 0.916 (7/23) | 0.800 (1/29) | 0.935 (7/23) | 0.955 (7/23) | 0.998 (11/19) |
| all | 138 | 0.989 (63/72) | 0.781 (27/111) | 0.890 (41/97) | 0.916 (41/95) | 0.999 (61/73) |

### evidence level all
m3d: median paired ratio vs LOCAL (wins/losses)
| size_bin | n_regulons | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| 5-9 | 71 | 0.963 (32/39) | 0.757 (13/58) | 0.873 (24/47) | 0.881 (27/44) | 1.001 (40/30) |
| 10-29 | 65 | 0.997 (32/33) | 0.751 (10/55) | 0.823 (14/51) | 0.871 (15/50) | 0.999 (30/35) |
| 30-99 | 28 | 0.975 (10/18) | 0.804 (2/26) | 0.901 (4/24) | 0.892 (5/23) | 1.001 (16/12) |
| 100+ | 17 | 0.930 (2/15) | 0.941 (5/12) | 0.966 (5/12) | 0.968 (5/12) | 1.002 (11/6) |
| 30 or more | 45 | 0.954 (12/33) | 0.887 (7/38) | 0.927 (9/36) | 0.933 (10/35) | 1.001 (27/18) |
| all | 181 | 0.983 (76/105) | 0.830 (30/151) | 0.894 (47/134) | 0.898 (52/129) | 1.000 (97/83) |

ecomac: median paired ratio vs LOCAL (wins/losses)
| size_bin | n_regulons | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| 5-9 | 67 | 0.994 (32/34) | 0.832 (20/47) | 0.927 (28/39) | 0.961 (26/40) | 0.999 (26/39) |
| 10-29 | 65 | 1.010 (37/28) | 0.658 (15/50) | 0.796 (18/47) | 0.872 (22/43) | 0.998 (28/37) |
| 30-99 | 28 | 0.965 (9/19) | 0.742 (0/28) | 0.890 (2/26) | 0.901 (3/25) | 1.000 (15/13) |
| 100+ | 16 | 0.906 (3/13) | 0.916 (2/14) | 0.968 (4/12) | 0.978 (5/11) | 0.999 (6/10) |
| 30 or more | 44 | 0.955 (12/32) | 0.831 (2/42) | 0.933 (6/38) | 0.924 (8/36) | 1.000 (21/23) |
| all | 176 | 0.984 (81/94) | 0.756 (37/139) | 0.911 (52/124) | 0.925 (56/119) | 0.999 (75/99) |

## FliZ (b1921) share of the top 100 TF-edge pairs, and number of distinct TFs in the top 100
| dataset | truth | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|
| ecomac | SC | 0.54 | 0.20 | 0.55 | 0.53 | 0.52 | 0.54 |
| ecomac | all | 0.54 | 0.16 | 0.55 | 0.53 | 0.52 | 0.54 |
| m3d | SC | 0.53 | 0.32 | 0.52 | 0.49 | 0.49 | 0.53 |
| m3d | all | 0.53 | 0.20 | 0.52 | 0.49 | 0.49 | 0.53 |

| dataset | truth | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|
| ecomac | SC | 3 | 33 | 3 | 3 | 3 | 3 |
| ecomac | all | 3 | 36 | 3 | 3 | 3 | 3 |
| m3d | SC | 3 | 33 | 3 | 3 | 3 | 3 |
| m3d | all | 3 | 39 | 3 | 3 | 3 | 3 |

FliZ regulon AP/base (own regulon rows):
| dataset | level | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|
| ecomac | SC | 13.763 | 74.359 | 8.486 | 9.203 | 9.873 | 14.226 |
| ecomac | all | 11.113 | 43.797 | 8.370 | 8.841 | 9.416 | 11.296 |
| m3d | SC | 12.928 | 57.450 | 8.079 | 8.764 | 9.587 | 13.164 |
| m3d | all | 11.103 | 35.359 | 7.856 | 8.135 | 8.502 | 11.415 |

## TF influence (all TFs treated alike). Leave-one-TF-out distribution of TF-to-gene AUPR/base (min / median / max over TFs removed)
| dataset | truth | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|
| ecomac | SC | 4.51 / 5.55 / 7.13 | 5.65 / 6.64 / 8.36 | 2.11 / 3.00 / 4.43 | 2.54 / 3.54 / 5.25 | 2.78 / 3.83 / 5.66 | 4.51 / 5.55 / 7.15 |
| ecomac | all | 3.28 / 3.84 / 4.68 | 3.84 / 4.34 / 4.95 | 1.77 / 2.27 / 3.03 | 2.05 / 2.59 / 3.49 | 2.28 / 2.86 / 3.86 | 3.29 / 3.85 / 4.70 |
| m3d | SC | 4.75 / 5.83 / 7.91 | 6.60 / 7.80 / 10.00 | 2.44 / 3.46 / 5.22 | 3.13 / 4.34 / 6.56 | 3.41 / 4.64 / 6.95 | 4.75 / 5.83 / 7.90 |
| m3d | all | 3.81 / 4.39 / 5.61 | 4.93 / 5.55 / 6.43 | 2.10 / 2.66 / 3.57 | 2.61 / 3.26 / 4.43 | 2.84 / 3.51 / 4.73 | 3.81 / 4.38 / 5.60 |

Arm / LOCAL ratio: full data, and leave-one-TF-out range (min..max); TF-block bootstrap (1000 resamples, seed 1) median and share of resamples with ratio above 1
| dataset | truth | arm | ratio_full | loto_range | ratio_boot_median | share_ratio_gt_1 |
|---|---|---|---|---|---|---|
| m3d | SC | V2 | 1.339 | 1.16..1.40 | 1.285 | 0.994 |
| m3d | SC | FLAT50 | 0.594 | 0.51..0.66 | 0.628 | 0.000 |
| m3d | SC | HCU | 0.745 | 0.66..0.83 | 0.778 | 0.030 |
| m3d | SC | HCL | 0.796 | 0.72..0.88 | 0.826 | 0.070 |
| m3d | SC | EIG | 1.000 | 1.00..1.00 | 0.999 | 0.353 |
| m3d | all | V2 | 1.266 | 1.12..1.30 | 1.228 | 0.990 |
| m3d | all | FLAT50 | 0.607 | 0.55..0.64 | 0.629 | 0.000 |
| m3d | all | HCU | 0.744 | 0.68..0.79 | 0.766 | 0.009 |
| m3d | all | HCL | 0.799 | 0.74..0.84 | 0.819 | 0.024 |
| m3d | all | EIG | 0.999 | 1.00..1.00 | 0.999 | 0.300 |
| ecomac | SC | V2 | 1.198 | 1.05..1.26 | 1.170 | 0.906 |
| ecomac | SC | FLAT50 | 0.541 | 0.47..0.62 | 0.574 | 0.000 |
| ecomac | SC | HCU | 0.638 | 0.56..0.74 | 0.677 | 0.013 |
| ecomac | SC | HCL | 0.690 | 0.61..0.79 | 0.726 | 0.031 |
| ecomac | SC | EIG | 1.001 | 1.00..1.00 | 1.003 | 0.694 |
| ecomac | all | V2 | 1.130 | 1.02..1.17 | 1.114 | 0.878 |
| ecomac | all | FLAT50 | 0.590 | 0.54..0.65 | 0.618 | 0.000 |
| ecomac | all | HCU | 0.675 | 0.62..0.74 | 0.705 | 0.003 |
| ecomac | all | HCL | 0.743 | 0.69..0.82 | 0.767 | 0.017 |
| ecomac | all | EIG | 1.003 | 1.00..1.00 | 1.004 | 0.820 |

Per-TF paired AP against LOCAL (TFs with at least 5 targets): median AP ratio, wins/losses
| dataset | truth | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|
| ecomac | SC | 0.97 (46/70) | 0.82 (32/86) | 0.92 (45/72) | 0.92 (43/74) | 1.00 (59/53) |
| ecomac | all | 0.97 (59/88) | 0.82 (40/110) | 0.91 (49/100) | 0.92 (47/102) | 1.00 (68/73) |
| m3d | SC | 0.98 (52/67) | 0.87 (39/82) | 0.94 (44/75) | 0.94 (45/75) | 1.00 (59/57) |
| m3d | all | 1.00 (75/77) | 0.86 (47/108) | 0.93 (54/100) | 0.94 (53/101) | 1.00 (75/71) |

## TF-to-gene AUPR/base by tertile of the TF row's V2 effective partners (tertile 1 = fewest)
truth SC
| dataset | tertile | V2_eff_range | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|---|
| ecomac | 1 | 1.0-3.5 | 10.074 | 12.486 | 6.369 | 7.302 | 7.455 | 10.110 |
| ecomac | 2 | 3.5-16.2 | 4.201 | 5.552 | 1.482 | 2.048 | 2.518 | 4.157 |
| ecomac | 3 | 16.2-40.5 | 1.245 | 1.105 | 1.098 | 1.098 | 1.100 | 1.247 |
| m3d | 1 | 1.0-2.3 | 10.349 | 14.893 | 6.611 | 8.662 | 9.040 | 10.340 |
| m3d | 2 | 2.3-12.2 | 5.443 | 5.617 | 1.780 | 2.077 | 2.334 | 5.491 |
| m3d | 3 | 12.2-42.2 | 1.370 | 1.328 | 1.171 | 1.174 | 1.191 | 1.362 |

truth all
| dataset | tertile | V2_eff_range | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|---|
| ecomac | 1 | 1.0-3.7 | 7.153 | 7.919 | 4.498 | 5.109 | 5.414 | 7.162 |
| ecomac | 2 | 3.7-16.2 | 1.617 | 1.683 | 1.148 | 1.382 | 1.524 | 1.616 |
| ecomac | 3 | 16.2-42.2 | 1.312 | 1.193 | 1.165 | 1.173 | 1.183 | 1.317 |
| m3d | 1 | 1.0-2.9 | 8.300 | 11.251 | 5.228 | 6.637 | 6.952 | 8.289 |
| m3d | 2 | 2.9-12.2 | 3.414 | 4.326 | 1.579 | 1.732 | 1.895 | 3.431 |
| m3d | 3 | 12.2-42.2 | 1.386 | 1.286 | 1.178 | 1.447 | 1.453 | 1.380 |

## Pooled co-membership AUPR/base split by whether the pair involves a TF (any known regulator)
| dataset | truth | group | LOCAL | V2 | FLAT50 | HCU | HCL | EIG |
|---|---|---|---|---|---|---|---|---|
| ecomac | SC | all pairs | 1.718 | 1.550 | 1.550 | 1.679 | 1.701 | 1.714 |
| ecomac | SC | pair involves a TF | 1.391 | 1.280 | 1.381 | 1.402 | 1.404 | 1.387 |
| ecomac | SC | pair involves no TF | 1.777 | 1.600 | 1.580 | 1.729 | 1.755 | 1.773 |
| ecomac | all | all pairs | 1.581 | 1.428 | 1.504 | 1.566 | 1.569 | 1.578 |
| ecomac | all | pair involves a TF | 1.280 | 1.206 | 1.263 | 1.262 | 1.258 | 1.277 |
| ecomac | all | pair involves no TF | 1.628 | 1.463 | 1.542 | 1.613 | 1.619 | 1.626 |
| ecomac | complexes | all pairs | 26.286 | 23.431 | 26.520 | 26.803 | 25.563 | 26.752 |
| ecomac | complexes | pair involves a TF | 3.097 | 2.482 | 1.638 | 1.845 | 1.865 | 3.253 |
| ecomac | complexes | pair involves no TF | 26.599 | 23.723 | 26.935 | 27.198 | 25.926 | 27.070 |
| m3d | SC | all pairs | 1.721 | 1.561 | 1.596 | 1.661 | 1.673 | 1.722 |
| m3d | SC | pair involves a TF | 1.382 | 1.288 | 1.361 | 1.364 | 1.378 | 1.374 |
| m3d | SC | pair involves no TF | 1.780 | 1.610 | 1.637 | 1.713 | 1.725 | 1.783 |
| m3d | all | all pairs | 1.555 | 1.440 | 1.508 | 1.540 | 1.544 | 1.557 |
| m3d | all | pair involves a TF | 1.232 | 1.177 | 1.236 | 1.234 | 1.244 | 1.236 |
| m3d | all | pair involves no TF | 1.605 | 1.481 | 1.549 | 1.586 | 1.589 | 1.606 |
| m3d | complexes | all pairs | 26.102 | 21.164 | 26.039 | 27.567 | 26.534 | 26.183 |
| m3d | complexes | pair involves a TF | 10.697 | 4.784 | 2.014 | 2.023 | 2.031 | 10.647 |
| m3d | complexes | pair involves no TF | 26.398 | 21.406 | 26.417 | 27.958 | 26.900 | 26.483 |

## Predictions (stated in the plan before any number)
1. FAILED: max |HCU/FLAT50 - 1| = 0.254 over pooled (SC, all, complexes) and TF-edge (SC, all) on both datasets; TF-edge m3d SC +0.254, ecomac SC +0.180, m3d all +0.225, ecomac all +0.143
2. FAILED: max |HCL/HCU - 1| = 0.101; TF-edge m3d SC +0.069, ecomac SC +0.081, m3d all +0.074, ecomac all +0.101
3. FAILED: FliZ share top-100 on M3D (SC truth): LOCAL 0.53, FLAT50 0.52, HCU 0.49, HCL 0.49; TF-edge SC AUPR/base vs LOCAL: M3D 5.84 -> FLAT50 3.47, HCU 4.35, HCL 4.65; EcoMAC 5.56 -> 3.01, 3.55, 3.84. Share cut below 0.30: False; TF AUPR raised over LOCAL on both compendia (SC and all truths): False
4. HELD: FLAT50/LOCAL pooled: m3d SC 0.927, ecomac SC 0.902, m3d all 0.970, ecomac all 0.951, m3d complexes 0.998, ecomac complexes 1.009
5. FAILED: FLAT50 vs LOCAL median paired ratio; m3d SC: 5-9 genes 0.752 (n=71), 30+ genes 0.898 (n=30); ecomac SC: 5-9 genes 0.845 (n=66), 30+ genes 0.800 (n=30); m3d all: 5-9 genes 0.757 (n=71), 30+ genes 0.887 (n=45); ecomac all: 5-9 genes 0.832 (n=67), 30+ genes 0.831 (n=44)
6. HELD: eigengenes dropped M3D 1, EcoMAC 0; EIG/LOCAL pooled: m3d SC 1.001, ecomac SC 0.997, m3d all 1.001, ecomac all 0.998, m3d complexes 1.003, ecomac complexes 1.018

## Carry rule (section 6, read not tuned): arm >= 0.95 x better of LOCAL and V2 on pooled and on TF-to-gene AUPR/base on both compendia, and beats FLAT50 on at least one of the two on both
- truth SC, HCU: does not pass (m3d pooled 0.97x / TF 0.56x of best(LOCAL, V2); ecomac pooled 0.98x / TF 0.53x of best(LOCAL, V2))
- truth SC, HCL: does not pass (m3d pooled 0.97x / TF 0.59x of best(LOCAL, V2); ecomac pooled 0.99x / TF 0.58x of best(LOCAL, V2))
- truth SC, EIG: does not pass (m3d pooled 1.00x / TF 0.75x of best(LOCAL, V2); ecomac pooled 1.00x / TF 0.84x of best(LOCAL, V2))
- truth all, HCU: does not pass (m3d pooled 0.99x / TF 0.59x of best(LOCAL, V2); ecomac pooled 0.99x / TF 0.60x of best(LOCAL, V2))
- truth all, HCL: does not pass (m3d pooled 0.99x / TF 0.63x of best(LOCAL, V2); ecomac pooled 0.99x / TF 0.66x of best(LOCAL, V2))
- truth all, EIG: does not pass (m3d pooled 1.00x / TF 0.79x of best(LOCAL, V2); ecomac pooled 1.00x / TF 0.89x of best(LOCAL, V2))
