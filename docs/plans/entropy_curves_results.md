# Walk entropy against number of steps: results

Label-free (no truth used), M3D and yeast, signed Stouffer first score. Code `analysis/entropy_curves/` (export, curves, pause analysis); scripts for the curves and the stated expectation were committed before running. Tables `results/entropy_curves/pause_summary.json`.

N(k) = exp(entropy of row i of P^k): the number of genes the walk from gene i effectively occupies after k steps, computed exactly. Rewired control: the same row weights sent to random targets.

![genes occupied against steps](../../results/entropy_curves/entropy_vs_steps.png)

![pause while still growing](../../results/entropy_curves/pause_depth_growing.png)

## Median genes occupied

| Data, operator | k = 1 | 3 | 9 | 27 | 64 | rewired at k = 9 |
|---|---|---|---|---|---|---|
| M3D, top-50 unit width (current) | 10 | 60 | 227 | 374 | 437 | 3,243 |
| Yeast, top-50 unit width (current) | 12 | 119 | 546 | 690 | 553 | 5,299 |
| M3D, every gene, unit width | 35 | 477 | 1,789 | 1,390 | 773 | 3,801 |
| Yeast, every gene, unit width | 75 | 1,433 | 3,760 | 2,180 | 869 | 5,754 |
| M3D, every gene, matched width | 10 | 57 | 198 | 303 | 313 | 2,952 |
| Yeast, every gene, matched width | 12 | 86 | 248 | 280 | 257 | 4,548 |

## Share of genes with a pause while still growing, depth at least 0.1 (real / rewired)

| Operator | M3D | Yeast |
|---|---|---|
| top-50 unit width | 12.2% / 0.05% | 8.9% / 0% |
| every gene, unit width | 4.4% / 0.2% | 1.0% / 0.02% |
| every gene, matched width | 6.3% / 0.7% | 8.0% / 0.07% |

## Reading
- The real walk spreads far more slowly than the rewired one and levels off far below it.
- The median curve bends smoothly; there is no knee in it. A minority of genes (table above) show a pause followed by faster growth, which the rewired control essentially lacks.
- Removing the top-50 limit did not make pauses more common.
- The stated expectation (every gene a partner at unit width saturates within a few steps) was wrong for the real network: the median peaks at about 13 steps (M3D) and 8 (yeast), then falls.
- Entropy need not keep rising: at long times the walk drains into fewer genes.

## Limits
- "Pause while still growing" was defined after seeing the first curves. The definition stated beforehand also counts walks that overshoot and then settle; it is in `pause_summary.json` and `pause_depth_stated.png`.
- No clipped-score curves were run alongside, so this does not measure what clipping does to the curves.
- The plateau size per gene has not been compared with operons, complexes or any other truth.
