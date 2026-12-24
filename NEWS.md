# clr 0.2.0

- Stouffer combination keeps the sign of the row z-scores (no clipping). Scores
  can be negative. Commit `119ea8f` is the last one with the clipped behaviour.
- Softmax partner selection no longer requires a positive score.
- Euclidean combination (compatibility mode, `clr.m`) is unchanged.
