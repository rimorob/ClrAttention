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
