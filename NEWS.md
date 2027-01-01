# clr 0.3.0

- New: `attention_unit_width()` and `attention_local_width()`, the two final
  methods, so that scoring needs only package code. Both take the signed
  Stouffer CLR scores (no clipping), let each gene attend to every other gene
  (no partner limit), walk 9 lazy steps (P = 0.5 I + 0.5 A, then P to the 9th power), and
  return a symmetric gene-by-gene score matrix with zero diagonal.
  - Unit width: attention weights proportional to exp(S); read out as row
    z-scores of the log of the 9-step walk matrix, combined across the two directions.
  - Local width: each gene's attention width is set so that the gene has 10
    effective partners (`partners = 10`); read out with the symmetrised-log
    read-out.
  Both reproduce the analysis code (`analysis/method_refresh/mr_lib.R`) to
  rounding error (checked by `analysis/final_methods/fm_gate.R`). Memory: the
  walk holds at most three gene-by-gene matrices besides the input scores
  (P, P^2, P^4, then P^8, P^9 by repeated squaring); the read-out
  works in blocks of columns.
- CLR 2007 and the original aCLR are unchanged (the frozen-results test still
  passes without regenerating `legacy_reference.rds`). Both new methods are in
  the shared checks of `tests/testthat/test-methods.R`, and
  `tests/testthat/test-final-methods.R` compares them with a plain-R
  reference.
- `RhpcBLASctl` is a suggested package: when installed, the `threads` argument
  sets the thread count of the matrix products.

# clr 0.2.1

- `build_operator(softmax_cap = NULL)` and `softmax_operator(cap = NULL)`: every
  gene can be a partner (frontier methods). The default stays 50 (original aCLR).
- `calibrate(clip = TRUE)`: clipped Stouffer, the first score of the original
  aCLR, which 0.2.0 could no longer produce; its softmax again skips partners
  with score 0. Default is unchanged (signed).
- `tests/testthat/test-methods.R`: checks shared by all methods, and frozen
  results for CLR 2007 and the original aCLR (made at commit `119ea8f`).

# clr 0.2.0

- Stouffer combination keeps the sign of the row z-scores (no clipping). Scores
  can be negative. Commit `119ea8f` is the last one with the clipped behaviour.
- Softmax partner selection no longer requires a positive score.
- Euclidean combination (compatibility mode, `clr.m`) is unchanged.
