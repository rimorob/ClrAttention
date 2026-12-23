# Signed first score and empirical-distribution z: results

Plan: `signed_z_and_ecdf_plan.md`, with amendment 1 (implementation points, committed before any score). Code `analysis/signed_z/`; tables, gates and figure `results/signed_z/`. Exploratory: six datasets that have all been used before. B. subtilis was not touched and no held-out battery truth was scored.

## Summary
- **Adoption rule: normal z stays.** Neither kind of empirical z passes, under the plain or the clustered bootstrap. Empirical z at matched width: mean log Q ratio +0.046 over six datasets (97.5% lower bound -0.018); it is below the 0.05 margin and the bound is below 0. Smoothed empirical z: +0.053 (bound -0.016 plain, -0.013 clustered); it clears the margin but not the bound. No dataset is significantly worse. Both means come almost entirely from Kemmeren (+0.33, +0.32); the other five lie between -0.07 and +0.06.
- **Keeping negative z at the first step** changes log Q of the two co-primaries by at most 0.012 on any dataset (mean -0.001 unit width, +0.003 local + symmetrised-log). Partner sets change for 3 to 11 percent of genes.
- **Comparators:** CLR signed Stouffer is above CLR 2007 Euclidean on all six (mean +0.028, interval +0.020 to +0.041). Against signed Stouffer CLR, unit width signed is +0.268 (+0.173 to +0.383) and local + symmetrised-log signed +0.298 (+0.171 to +0.435).
- **Unit-width empirical z is worse on M3D (-0.385) and EcoMAC (-0.296):** the rank-based z has no heavy tail, so attention at width 1 spreads over 44 to 47 effective partners.
- **Descriptive only:** the leave-one-out adaptive smoothed z is within 8.3 percent of the best on every dataset (mean log Q ratio against unit width signed +0.085, +0.017 to +0.147). It was not one of the two kinds the rule tries, so this is an observation made after scoring and cannot be used to adopt it.
- All five predictions held.

![log Q per dataset and arm](../../results/signed_z/signed_z_logQ.png)

Caption: `results/signed_z/signed_z_logQ_caption.md`.

Contrasts are log(Q of the first arm / Q of the second); Q is TF-to-gene average precision over base rate times co-membership average precision over base rate. Intervals are 95% percentile intervals of 1,000 paired block bootstrap replicates; datasets that share a truth use the same replicate. Regret is against the best of the eight non-continuity arms and three comparators (the descriptive arm included).

## Gates
| Gate | Compared | Largest difference | Tolerance | Passed |
|---|---|---|---|---|
| continuity arms vs stored bridging check (relative difference) |     42 | 3.6e-15 | 1e-06 | yes |
| synthetic: kernel-density CLR vs transcription of clr.m |  44850 | 8e-15 | 1e-08 | yes |
| synthetic: smoothed and adaptive z against direct evaluation |  27239 | 6.1e-07 | 1e-02 | yes |
| real data: smoothed z, entries with z > 2, 200 genes per dataset | 155323 | 2.1e-07 | 1e-02 | yes |
| real data: leave-one-out adaptive z, entries with z > 2, 200 genes per dataset | 158781 | 5.7e-07 | 1e-02 | yes |
| bootstrap: all-ones weights reproduce point scores |    174 | 0 | 1e-09 | yes |

## Adoption rule
| Kind of z | Bootstrap | Mean log Q ratio | 97.5% lower bound | Datasets significantly worse (p < 0.05) | Passes |
|---|---|---|---|---|---|
| Empirical z, matched width | plain | +0.046 | -0.018 | none | no |
| Empirical z, matched width | cluster | +0.046 | -0.018 | none | no |
| Smoothed empirical z, matched width | plain | +0.053 | -0.016 | none | no |
| Smoothed empirical z, matched width | cluster | +0.053 | -0.013 | none | no |

Outcome: normal z stays.

## Predictions
| Prediction | Observed | Outcome |
|---|---|---|
| P1 signed and clipped first scores within 0.05 in log Q, every dataset, both co-primaries | largest absolute log ratio 0.012; 12 of 12 within 0.05 | held |
| P2 empirical z at unit width worse than normal z on M3D and EcoMAC | M3D -0.385, EcoMAC -0.296 | held |
| P3 empirical z at matched width within 0.10 in log Q on at least four datasets, and does not meet rule 2 | 5 of 6 within 0.10; rule 2 not met | held |
| P4 signed Stouffer CLR at least as good as Euclidean CLR on at least four datasets | 6 of 6 | held |
| P5 smoothed and unsmoothed empirical z within 0.05 in log Q at matched width, every dataset | largest absolute log ratio 0.034; 6 of 6 within 0.05 | held |

## Q per dataset and arm
| Arm (Q; * = best on the dataset) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 |
|---|---|---|---|---|---|---|
| Unit width, signed | 31.212 | 27.161 | 8.050 | 7.220 | 1.644 * | 1.571 |
| Local + symmetrised-log, signed | 28.641 | 36.846 | 7.814 | 7.496 | 1.613 | 1.527 |
| Empirical z, unit width | 33.124 | 37.114 | 5.477 | 5.369 | 1.474 | 1.536 |
| Empirical z, matched width | 32.328 | 37.679 * | 7.727 | 7.471 | 1.530 | 1.562 |
| Empirical z, local + symmetrised-log | 24.814 | 35.796 | 8.119 | 7.239 | 1.511 | 1.536 |
| Smoothed empirical z, unit width | 33.654 * | 37.415 | 5.722 | 5.580 | 1.458 | 1.540 |
| Smoothed empirical z, matched width | 31.947 | 37.435 | 7.995 | 7.651 | 1.527 | 1.566 |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | 30.874 | 37.423 | 8.614 * | 8.428 * | 1.578 | 1.604 * |
| CLR signed Stouffer | 22.927 | 15.834 | 6.950 | 5.270 | 1.292 | 1.487 |
| CLR 2007 Euclidean | 22.322 | 15.173 | 6.815 | 5.222 | 1.254 | 1.425 |
| Original kernel-density CLR (archival) | 19.629 | 14.297 | 5.593 | 4.428 | 1.298 | 1.441 |
| Unit width, clipped first score (continuity) | 31.583 | 27.103 | 8.047 | 7.220 | 1.643 | 1.568 |
| Local + symmetrised-log, clipped first score (continuity) | 28.394 | 36.510 | 7.813 | 7.499 | 1.613 | 1.527 |
| CLR Stouffer, clipped (continuity) | 22.609 | 15.427 | 6.779 | 5.151 | 1.272 | 1.447 |

## Regret
| Arm (regret, percent below the best; 95% plain-bootstrap interval) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 | Largest of the six |
|---|---|---|---|---|---|---|---|
| Unit width, signed | 7.3 (0.3, 19.7) | 27.9 (12.9, 44.8) | 6.6 (0.0, 14.9) | 14.3 (3.0, 24.0) | 0.0 (0.0, 10.9) | 2.1 (0.0, 18.0) | 27.9 |
| Local + symmetrised-log, signed | 14.9 (6.1, 34.9) | 2.2 (0.0, 24.1) | 9.3 (0.0, 19.7) | 11.1 (0.0, 22.4) | 1.9 (0.0, 11.9) | 4.8 (0.0, 17.2) | 14.9 |
| Empirical z, unit width | 1.6 (0.0, 8.6) | 1.5 (0.0, 17.3) | 36.4 (16.2, 53.2) | 36.3 (17.8, 51.6) | 10.3 (0.4, 24.3) | 4.2 (0.0, 16.3) | 36.4 |
| Empirical z, matched width | 3.9 (0.0, 16.8) | 0.0 (0.0, 13.5) | 10.3 (1.6, 19.7) | 11.4 (1.7, 20.3) | 6.9 (1.7, 16.8) | 2.6 (0.4, 12.5) | 11.4 |
| Empirical z, local + symmetrised-log | 26.3 (10.8, 51.4) | 5.0 (0.9, 28.5) | 5.7 (0.0, 16.2) | 14.1 (3.4, 23.7) | 8.1 (2.4, 18.1) | 4.2 (0.0, 18.5) | 26.3 |
| Smoothed empirical z, unit width | 0.0 (0.0, 11.2) | 0.7 (0.0, 16.9) | 33.6 (13.9, 49.8) | 33.8 (14.8, 48.9) | 11.3 (3.1, 24.1) | 4.0 (0.0, 15.9) | 33.8 |
| Smoothed empirical z, matched width | 5.1 (0.7, 19.9) | 0.6 (0.4, 14.4) | 7.2 (0.0, 17.0) | 9.2 (0.5, 17.7) | 7.1 (2.6, 16.2) | 2.4 (0.3, 12.3) | 9.2 |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | 8.3 (0.0, 28.1) | 0.7 (0.0, 15.4) | 0.0 (0.0, 7.7) | 0.0 (0.0, 6.8) | 4.0 (0.0, 13.0) | 0.0 (0.0, 12.2) | 8.3 |
| CLR signed Stouffer | 31.9 (17.7, 51.4) | 58.0 (32.1, 76.9) | 19.3 (5.0, 30.5) | 37.5 (22.8, 48.3) | 21.4 (5.5, 35.4) | 7.3 (0.0, 24.7) | 58.0 |
| CLR 2007 Euclidean | 33.7 (19.4, 53.3) | 59.7 (36.7, 77.5) | 20.9 (7.5, 31.4) | 38.0 (24.0, 48.6) | 23.7 (7.7, 37.5) | 11.2 (3.9, 28.8) | 59.7 |
| Original kernel-density CLR (archival) | 41.7 (25.1, 62.8) | 62.1 (40.3, 79.3) | 35.1 (9.3, 56.1) | 47.5 (28.8, 62.0) | 21.0 (5.3, 35.9) | 10.2 (0.0, 33.2) | 62.1 |
| Unit width, clipped first score (continuity) | 6.2 (-2.0, 19.4) | 28.1 (13.0, 45.1) | 6.6 (0.0, 14.9) | 14.3 (3.0, 24.0) | 0.0 (0.0, 10.9) | 2.3 (0.2, 18.4) | 28.1 |
| Local + symmetrised-log, clipped first score (continuity) | 15.6 (6.5, 35.4) | 3.1 (0.3, 24.5) | 9.3 (0.0, 19.6) | 11.0 (-0.1, 22.4) | 1.8 (-0.5, 11.8) | 4.8 (0.0, 17.2) | 15.6 |
| CLR Stouffer, clipped (continuity) | 32.8 (19.0, 52.1) | 59.1 (34.2, 77.5) | 21.3 (7.6, 32.0) | 38.9 (24.5, 49.5) | 22.6 (7.0, 36.3) | 9.8 (2.8, 26.8) | 59.1 |

## Components
| Component (AUPR over base: TF-to-gene / co-membership) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 |
|---|---|---|---|---|---|---|
| Unit width, signed | 1.400 / 22.293 | 1.696 / 16.013 | 4.937 / 1.631 | 4.478 / 1.613 | 1.463 / 1.123 | 1.388 / 1.132 |
| Local + symmetrised-log, signed | 1.409 / 20.321 | 1.832 / 20.110 | 4.511 / 1.732 | 4.303 / 1.742 | 1.410 / 1.144 | 1.302 / 1.173 |
| Empirical z, unit width | 1.423 / 23.274 | 1.802 / 20.597 | 3.233 / 1.694 | 3.192 / 1.682 | 1.322 / 1.115 | 1.309 / 1.174 |
| Empirical z, matched width | 1.441 / 22.429 | 1.823 / 20.672 | 4.466 / 1.730 | 4.291 / 1.741 | 1.363 / 1.123 | 1.324 / 1.179 |
| Empirical z, local + symmetrised-log | 1.393 / 17.809 | 1.814 / 19.730 | 4.773 / 1.701 | 4.239 / 1.708 | 1.337 / 1.130 | 1.293 / 1.188 |
| Smoothed empirical z, unit width | 1.479 / 22.757 | 1.815 / 20.618 | 3.359 / 1.703 | 3.299 / 1.692 | 1.307 / 1.115 | 1.311 / 1.175 |
| Smoothed empirical z, matched width | 1.453 / 21.989 | 1.825 / 20.509 | 4.615 / 1.733 | 4.396 / 1.741 | 1.359 / 1.123 | 1.328 / 1.180 |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | 1.435 / 21.522 | 1.834 / 20.407 | 4.919 / 1.751 | 4.828 / 1.746 | 1.397 / 1.130 | 1.376 / 1.166 |
| CLR signed Stouffer | 1.267 / 18.095 | 1.536 / 10.309 | 4.762 / 1.459 | 3.760 / 1.401 | 1.210 / 1.067 | 1.293 / 1.151 |
| CLR 2007 Euclidean | 1.255 / 17.782 | 1.477 / 10.275 | 4.730 / 1.441 | 3.755 / 1.390 | 1.188 / 1.056 | 1.249 / 1.141 |
| Original kernel-density CLR (archival) | 1.250 / 15.704 | 1.518 / 9.416 | 3.920 / 1.427 | 3.217 / 1.377 | 1.213 / 1.070 | 1.272 / 1.132 |
| Unit width, clipped first score (continuity) | 1.410 / 22.402 | 1.695 / 15.993 | 4.937 / 1.630 | 4.477 / 1.613 | 1.463 / 1.123 | 1.385 / 1.132 |
| Local + symmetrised-log, clipped first score (continuity) | 1.405 / 20.211 | 1.827 / 19.978 | 4.509 / 1.733 | 4.303 / 1.742 | 1.411 / 1.144 | 1.302 / 1.173 |
| CLR Stouffer, clipped (continuity) | 1.252 / 18.063 | 1.500 / 10.286 | 4.704 / 1.441 | 3.714 / 1.387 | 1.200 / 1.060 | 1.267 / 1.142 |

## Contrasts, plain bootstrap
| Contrast set | log Q ratio (plain bootstrap, 95% interval) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 | Mean of six |
|---|---|---|---|---|---|---|---|---|
| 1 signed minus clipped | Unit width, signed vs Unit width, clipped first score (continuity) | -0.012 (-0.061, +0.012) | +0.002 (-0.001, +0.006) | +0.000 (-0.001, +0.001) | +0.000 (-0.000, +0.000) | +0.000 (+0.000, +0.001) | +0.002 (-0.000, +0.008) | -0.001 (-0.009, +0.003) |
| 1 signed minus clipped | Local + symmetrised-log, signed vs Local + symmetrised-log, clipped first score (continuity) | +0.009 (-0.009, +0.033) | +0.009 (+0.001, +0.028) | +0.000 (-0.003, +0.003) | -0.000 (-0.002, +0.003) | -0.000 (-0.007, +0.001) | +0.000 (-0.001, +0.002) | +0.003 (-0.000, +0.008) |
| 2 adoption rule | Empirical z, matched width vs Unit width, signed | +0.035 (-0.103, +0.153) | +0.327 (+0.069, +0.560) | -0.041 (-0.186, +0.092) | +0.034 (-0.140, +0.204) | -0.071 (-0.163, +0.036) | -0.006 (-0.070, +0.120) | +0.046 (-0.018, +0.122) |
| 2 adoption rule | Smoothed empirical z, matched width vs Unit width, signed | +0.023 (-0.136, +0.134) | +0.321 (+0.067, +0.542) | -0.007 (-0.151, +0.111) | +0.058 (-0.113, +0.213) | -0.074 (-0.160, +0.026) | -0.003 (-0.064, +0.111) | +0.053 (-0.016, +0.119) |
| 3 comparators | CLR signed Stouffer vs CLR 2007 Euclidean | +0.027 (+0.008, +0.055) | +0.043 (+0.016, +0.077) | +0.020 (-0.001, +0.046) | +0.009 (-0.012, +0.031) | +0.030 (+0.013, +0.051) | +0.043 (+0.022, +0.067) | +0.028 (+0.020, +0.041) |
| 4 co-primary vs comparator | Unit width, signed vs CLR signed Stouffer | +0.309 (+0.097, +0.624) | +0.540 (+0.209, +0.918) | +0.147 (+0.009, +0.266) | +0.315 (+0.176, +0.436) | +0.241 (+0.010, +0.428) | +0.055 (-0.160, +0.232) | +0.268 (+0.173, +0.383) |
| 4 co-primary vs comparator | Unit width, signed vs CLR 2007 Euclidean | +0.335 (+0.117, +0.659) | +0.582 (+0.273, +0.954) | +0.166 (+0.047, +0.283) | +0.324 (+0.192, +0.449) | +0.270 (+0.039, +0.461) | +0.098 (-0.111, +0.284) | +0.296 (+0.203, +0.415) |
| 4 co-primary vs comparator | Unit width, signed vs Original kernel-density CLR (archival) | +0.464 (+0.180, +0.893) | +0.642 (+0.321, +1.032) | +0.364 (+0.040, +0.745) | +0.489 (+0.222, +0.811) | +0.236 (-0.002, +0.445) | +0.087 (-0.153, +0.311) | +0.380 (+0.254, +0.552) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs CLR signed Stouffer | +0.223 (-0.008, +0.480) | +0.845 (+0.271, +1.379) | +0.117 (-0.098, +0.302) | +0.352 (+0.122, +0.590) | +0.222 (+0.047, +0.406) | +0.027 (-0.126, +0.212) | +0.298 (+0.171, +0.435) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs CLR 2007 Euclidean | +0.249 (+0.025, +0.519) | +0.887 (+0.338, +1.407) | +0.137 (-0.066, +0.323) | +0.362 (+0.130, +0.606) | +0.252 (+0.074, +0.431) | +0.070 (-0.077, +0.256) | +0.326 (+0.204, +0.461) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs Original kernel-density CLR (archival) | +0.378 (+0.128, +0.728) | +0.947 (+0.403, +1.456) | +0.334 (-0.060, +0.736) | +0.526 (+0.173, +0.953) | +0.217 (+0.054, +0.398) | +0.059 (-0.112, +0.279) | +0.410 (+0.265, +0.611) |
| descriptive | Empirical z, unit width vs Unit width, signed | +0.059 (-0.020, +0.209) | +0.312 (+0.090, +0.558) | -0.385 (-0.674, -0.120) | -0.296 (-0.588, -0.043) | -0.109 (-0.264, +0.041) | -0.022 (-0.129, +0.164) | -0.073 (-0.179, +0.047) |
| descriptive | Smoothed empirical z, unit width vs Unit width, signed | +0.075 (-0.046, +0.193) | +0.320 (+0.096, +0.574) | -0.341 (-0.610, -0.089) | -0.258 (-0.528, -0.009) | -0.120 (-0.263, +0.028) | -0.020 (-0.123, +0.159) | -0.057 (-0.157, +0.054) |
| descriptive | Leave-one-out adaptive smoothed z, matched width (descriptive) vs Unit width, signed | -0.011 (-0.221, +0.151) | +0.321 (+0.099, +0.570) | +0.068 (-0.038, +0.155) | +0.155 (+0.022, +0.265) | -0.041 (-0.123, +0.053) | +0.021 (-0.036, +0.124) | +0.085 (+0.017, +0.147) |
| descriptive | Smoothed empirical z, matched width vs Empirical z, matched width | -0.012 (-0.068, +0.008) | -0.006 (-0.026, +0.010) | +0.034 (+0.003, +0.052) | +0.024 (+0.001, +0.039) | -0.002 (-0.028, +0.018) | +0.003 (-0.028, +0.015) | +0.007 (-0.009, +0.012) |
| descriptive | Empirical z, local + symmetrised-log vs Local + symmetrised-log, signed | -0.143 (-0.430, -0.005) | -0.029 (-0.116, +0.054) | +0.038 (-0.078, +0.117) | -0.035 (-0.136, +0.035) | -0.065 (-0.111, -0.017) | +0.006 (-0.078, +0.076) | -0.038 (-0.102, -0.004) |
| descriptive | CLR signed Stouffer vs CLR Stouffer, clipped (continuity) | +0.014 (+0.004, +0.023) | +0.026 (+0.017, +0.036) | +0.025 (+0.013, +0.038) | +0.023 (+0.013, +0.033) | +0.015 (+0.004, +0.028) | +0.027 (+0.014, +0.042) | +0.022 (+0.017, +0.027) |

## Contrasts, clustered bootstrap
| Contrast set | log Q ratio (cluster bootstrap, 95% interval) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 | Mean of six |
|---|---|---|---|---|---|---|---|---|
| 1 signed minus clipped | Unit width, signed vs Unit width, clipped first score (continuity) | -0.012 (-0.056, +0.010) | +0.002 (-0.001, +0.006) | +0.000 (-0.001, +0.001) | +0.000 (-0.000, +0.000) | +0.000 (+0.000, +0.001) | +0.002 (-0.001, +0.007) | -0.001 (-0.009, +0.003) |
| 1 signed minus clipped | Local + symmetrised-log, signed vs Local + symmetrised-log, clipped first score (continuity) | +0.009 (-0.008, +0.032) | +0.009 (+0.001, +0.029) | +0.000 (-0.003, +0.005) | -0.000 (-0.002, +0.007) | -0.000 (-0.008, +0.001) | +0.000 (-0.001, +0.002) | +0.003 (-0.000, +0.008) |
| 2 adoption rule | Empirical z, matched width vs Unit width, signed | +0.035 (-0.097, +0.192) | +0.327 (+0.085, +0.567) | -0.041 (-0.211, +0.099) | +0.034 (-0.140, +0.201) | -0.071 (-0.164, +0.045) | -0.006 (-0.077, +0.115) | +0.046 (-0.018, +0.118) |
| 2 adoption rule | Smoothed empirical z, matched width vs Unit width, signed | +0.023 (-0.131, +0.160) | +0.321 (+0.082, +0.545) | -0.007 (-0.183, +0.119) | +0.058 (-0.115, +0.210) | -0.074 (-0.154, +0.031) | -0.003 (-0.073, +0.104) | +0.053 (-0.013, +0.121) |
| 3 comparators | CLR signed Stouffer vs CLR 2007 Euclidean | +0.027 (+0.009, +0.052) | +0.043 (+0.014, +0.074) | +0.020 (-0.003, +0.048) | +0.009 (-0.012, +0.033) | +0.030 (+0.012, +0.051) | +0.043 (+0.023, +0.066) | +0.028 (+0.019, +0.041) |
| 4 co-primary vs comparator | Unit width, signed vs CLR signed Stouffer | +0.309 (+0.095, +0.622) | +0.540 (+0.180, +0.910) | +0.147 (-0.020, +0.255) | +0.315 (+0.138, +0.426) | +0.241 (-0.007, +0.438) | +0.055 (-0.147, +0.211) | +0.268 (+0.165, +0.373) |
| 4 co-primary vs comparator | Unit width, signed vs CLR 2007 Euclidean | +0.335 (+0.121, +0.661) | +0.582 (+0.244, +0.944) | +0.166 (+0.009, +0.267) | +0.324 (+0.156, +0.435) | +0.270 (+0.024, +0.472) | +0.098 (-0.102, +0.259) | +0.296 (+0.196, +0.399) |
| 4 co-primary vs comparator | Unit width, signed vs Original kernel-density CLR (archival) | +0.464 (+0.180, +0.900) | +0.642 (+0.305, +1.019) | +0.364 (-0.029, +0.729) | +0.489 (+0.155, +0.795) | +0.236 (-0.017, +0.442) | +0.087 (-0.136, +0.340) | +0.380 (+0.237, +0.554) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs CLR signed Stouffer | +0.223 (+0.002, +0.473) | +0.845 (+0.259, +1.316) | +0.117 (-0.123, +0.286) | +0.352 (+0.076, +0.572) | +0.222 (+0.040, +0.387) | +0.027 (-0.127, +0.197) | +0.298 (+0.163, +0.420) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs CLR 2007 Euclidean | +0.249 (+0.031, +0.509) | +0.887 (+0.323, +1.358) | +0.137 (-0.092, +0.300) | +0.362 (+0.096, +0.575) | +0.252 (+0.062, +0.414) | +0.070 (-0.084, +0.242) | +0.326 (+0.194, +0.446) |
| 4 co-primary vs comparator | Local + symmetrised-log, signed vs Original kernel-density CLR (archival) | +0.378 (+0.106, +0.723) | +0.947 (+0.409, +1.431) | +0.334 (-0.134, +0.726) | +0.526 (+0.096, +0.923) | +0.217 (+0.035, +0.378) | +0.059 (-0.115, +0.290) | +0.410 (+0.239, +0.601) |
| descriptive | Empirical z, unit width vs Unit width, signed | +0.059 (-0.004, +0.242) | +0.312 (+0.099, +0.569) | -0.385 (-0.745, -0.100) | -0.296 (-0.644, -0.031) | -0.109 (-0.258, +0.045) | -0.022 (-0.127, +0.155) | -0.073 (-0.187, +0.048) |
| descriptive | Smoothed empirical z, unit width vs Unit width, signed | +0.075 (-0.028, +0.217) | +0.320 (+0.110, +0.579) | -0.341 (-0.680, -0.070) | -0.258 (-0.575, +0.005) | -0.120 (-0.256, +0.028) | -0.020 (-0.120, +0.154) | -0.057 (-0.168, +0.054) |
| descriptive | Leave-one-out adaptive smoothed z, matched width (descriptive) vs Unit width, signed | -0.011 (-0.223, +0.171) | +0.321 (+0.100, +0.574) | +0.068 (-0.066, +0.164) | +0.155 (-0.004, +0.274) | -0.041 (-0.114, +0.059) | +0.021 (-0.048, +0.115) | +0.085 (+0.022, +0.149) |
| descriptive | Smoothed empirical z, matched width vs Empirical z, matched width | -0.012 (-0.068, +0.006) | -0.006 (-0.024, +0.011) | +0.034 (+0.003, +0.055) | +0.024 (+0.004, +0.041) | -0.002 (-0.031, +0.017) | +0.003 (-0.028, +0.014) | +0.007 (-0.010, +0.013) |
| descriptive | Empirical z, local + symmetrised-log vs Local + symmetrised-log, signed | -0.143 (-0.419, +0.001) | -0.029 (-0.122, +0.055) | +0.038 (-0.086, +0.118) | -0.035 (-0.139, +0.040) | -0.065 (-0.110, -0.018) | +0.006 (-0.080, +0.082) | -0.038 (-0.100, +0.000) |
| descriptive | CLR signed Stouffer vs CLR Stouffer, clipped (continuity) | +0.014 (+0.005, +0.024) | +0.026 (+0.017, +0.037) | +0.025 (+0.012, +0.039) | +0.023 (+0.012, +0.036) | +0.015 (+0.003, +0.029) | +0.027 (+0.014, +0.042) | +0.022 (+0.017, +0.028) |

## Effective partners
| Arm (mean effective partners [10th, 50th, 90th percentile]; genes with fewer than 50 candidates; partner sets differing from clipped) | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 |
|---|---|---|---|---|---|---|
| Unit width, signed | 32.98 [8.2, 38.6, 46.4]; 0; 11% | 23.57 [2.1, 24.6, 43.8]; 0; 8% | 22.27 [1.6, 23.5, 42.7]; 0; 5% | 19.14 [1.2, 17.4, 40.8]; 0; 3% | 35.63 [17.1, 39.8, 46.1]; 0; 7% | 33.76 [15.1, 37.5, 45.0]; 0; 3% |
| Local + symmetrised-log, signed | 10.00 [10.0, 10.0, 10.0]; 0; 11% | 10.00 [10.0, 10.0, 10.0]; 0; 8% | 10.00 [10.0, 10.0, 10.0]; 0; 5% | 10.00 [10.0, 10.0, 10.0]; 0; 3% | 10.00 [10.0, 10.0, 10.0]; 0; 7% | 10.00 [10.0, 10.0, 10.0]; 0; 3% |
| Empirical z, unit width | 45.57 [42.0, 46.5, 48.2]; 0; 100% | 45.29 [41.5, 46.1, 48.2]; 3; 100% | 44.45 [40.0, 45.3, 47.7]; 0; 99% | 44.57 [40.8, 45.3, 47.5]; 0; 99% | 47.14 [44.9, 47.6, 48.7]; 0; 99% | 47.28 [45.2, 47.7, 48.8]; 0; 100% |
| Empirical z, matched width | 32.98 [20.3, 35.0, 42.3]; 0; 100% | 23.57 [10.3, 24.2, 36.1]; 3; 100% | 22.27 [9.0, 22.6, 35.0]; 0; 99% | 19.14 [7.4, 19.1, 31.1]; 0; 99% | 35.63 [25.1, 37.5, 43.2]; 0; 99% | 33.76 [22.4, 35.6, 42.3]; 0; 100% |
| Empirical z, local + symmetrised-log | 10.00 [10.0, 10.0, 10.0]; 0; 100% | 10.00 [10.0, 10.0, 10.0]; 3; 100% | 10.00 [10.0, 10.0, 10.0]; 0; 99% | 10.00 [10.0, 10.0, 10.0]; 0; 99% | 10.00 [10.0, 10.0, 10.0]; 0; 99% | 10.00 [10.0, 10.0, 10.0]; 0; 100% |
| Smoothed empirical z, unit width | 45.33 [41.0, 46.5, 48.4]; 0; 100% | 44.85 [40.3, 45.8, 48.2]; 2; 99% | 43.88 [38.3, 45.0, 47.7]; 0; 99% | 43.87 [39.1, 44.7, 47.5]; 0; 99% | 47.02 [44.7, 47.6, 48.7]; 0; 99% | 47.11 [44.9, 47.6, 48.7]; 0; 100% |
| Smoothed empirical z, matched width | 32.98 [18.5, 35.3, 43.3]; 0; 100% | 23.57 [9.0, 24.1, 37.2]; 2; 99% | 22.27 [7.5, 22.7, 36.5]; 0; 99% | 19.14 [6.3, 18.8, 32.5]; 0; 99% | 35.63 [24.6, 37.6, 43.6]; 0; 99% | 33.76 [22.1, 35.7, 42.4]; 0; 100% |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | 32.98 [16.3, 35.6, 44.6]; 0; 100% | 23.57 [7.6, 24.0, 39.1]; 2; 100% | 22.27 [5.1, 23.0, 38.2]; 0; 99% | 19.14 [4.1, 19.0, 34.6]; 0; 99% | 35.63 [24.0, 37.3, 44.8]; 0; 100% | 33.76 [21.8, 35.2, 43.8]; 0; 100% |
| Unit width, clipped first score (continuity) | 33.12 [8.5, 38.7, 46.5]; 0; 0% | 23.60 [2.1, 24.6, 43.8]; 0; 0% | 22.28 [1.6, 23.5, 42.7]; 0; 0% | 19.14 [1.2, 17.4, 40.8]; 0; 0% | 35.65 [17.1, 39.8, 46.1]; 0; 0% | 33.77 [15.1, 37.5, 45.0]; 0; 0% |
| Local + symmetrised-log, clipped first score (continuity) | 10.00 [10.0, 10.0, 10.0]; 0; 0% | 10.00 [10.0, 10.0, 10.0]; 0; 0% | 10.00 [10.0, 10.0, 10.0]; 0; 0% | 10.00 [10.0, 10.0, 10.0]; 0; 0% | 10.00 [10.0, 10.0, 10.0]; 0; 0% | 10.00 [10.0, 10.0, 10.0]; 0; 0% |

## Matched widths
| Matched attention width | Yeast | Kemmeren | M3D | EcoMAC | K562 | HepG2 |
|---|---|---|---|---|---|---|
| Empirical z, matched width | 0.4959 | 0.3744 | 0.4012 | 0.3639 | 0.4531 | 0.4175 |
| Smoothed empirical z, matched width | 0.5096 | 0.3912 | 0.4209 | 0.3881 | 0.4642 | 0.4319 |
| Leave-one-out adaptive smoothed z, matched width (descriptive) | 0.3753 | 0.2859 | 0.3043 | 0.2826 | 0.3484 | 0.3117 |


## Limits
- Nothing here is held out; all six datasets have been used many times.
- Six datasets are about three independent truth units. The interval on a six-dataset mean reflects resampling of regulators and groups, not variation between organisms or truths.
- Matched width equalises only the mean effective partners. The spread across genes differs (10th percentile on M3D: 1.6 with normal z, 9.0 with empirical z), so the effect of the kind of z is not separated from the effect of how width is spread over genes.
- "Partner sets differ" counts a gene if any one of its up to 50 candidates differs. It is 99 to 100 percent for the empirical kinds because the column gene's z enters the first score.
- The kernel-density CLR is an archival comparator: untruncated Gaussian kernel, the package's mutual information and not the 2007 estimator, and a bandwidth rule verified for current MATLAB only. On each dataset 27 to 270 pairs had a positive log sum (rounding at the top of the grid), were set to 0 and tie at the top; no pair was at minus infinity.
- The bars in the figure are not paired and do not test differences between arms.
- The package's `calibrate()` still clips by default. Every signed arm here computes the unclipped z in analysis code (`sz_normal_z`, checked against the package score by clipping it: difference below 1e-9).
- Spread and power figures in the two preregistration drafts must be recomputed for whichever version is frozen.

## Run record
Jobs `9940` to `9966` in the resource-aware scheduler; peak memory 11.2 GB (HepG2 run) and 10.7 GB (HepG2 bootstrap). The smoke run on yeast gave the same point scores as the full run. The K562 loader replaces the logging function, so `run_k562.log` was copied from the job's standard output.
