# Extended global-temperature ladder: how far do the two scores move at high temperature (descriptive)

Written before any new point exists. Descriptive only: nothing is selected, registered, tested or killed, and no rule here can stop or change the reading. Every truth set is spent.

## Question

The stored global-temperature ladder (`docs/plans/global_temperature_ladder_plan.md`, points `G_T-4.00` to `G_T+2.00` in `results/pareto/pareto_points.csv`) runs 13 absolute temperatures, log2 tau from -4 to +2. On E. coli and HepG2 the co-membership score rises with temperature and the TF-to-gene score falls at the top of that range. This extension shows how far each goes.

## Design

- New points: log2 tau = +3, +4, +5, +6, +8 (tau = 8, 16, 32, 64, 256), on M3D, EcoMAC, K562 and HepG2, chosen here before any run.
- Same code path as the stored ladder: `gt_topmat` (each gene's top 50 positive clipped-CLR partners), `gt_make_P` (softmax(score / tau) weights, lazy weight 0.5), walk depth fixed at 9 (`gl_walk`), second CLR and Stouffer read-out (`wl_tca_vec`). No scorer is rewritten. Scoring and truth sets follow `analysis/pareto/pa_ecoli.R` (M3D, EcoMAC: RegulonDB strong/confirmed) and `analysis/pareto/pa_human_ext.R` (K562, HepG2: DoRothEA A-B), including the restricted TF-to-gene evaluation universe (genes with at least one known edge). Both scores are the area under the precision-recall curve divided by the positive rate (relative to random).
- Infinity anchor: as tau goes to infinity the weights become uniform over the top 50, which is the stored flat-50 method (`FLAT50` in `pareto_points.csv`); it is read from that file, not recomputed. Local (registered) and CLR are also read from the stored file.
- The stored points (log2 tau -4 to +2) are read from `pareto_points.csv` for the figure; they are not rescored.
- Also recorded for every new point: mean effective partners per gene (mean of exp(entropy) of the attention row, `gt_effv`), to show how close to uniform over 50 the weights are.

## Reuse gate (stops the run on failure)

Recomputing log2 tau = +2 on each dataset must reproduce the stored `G_T+2.00` point (TF-to-gene and co-membership) to 1e-9, and CLR from the same fit must reproduce the stored CLR point to 1e-9. If either fails, no new point is written.

## Outputs (`results/pareto_extended_ladder/`)

`extended_ladder_points.csv` (dataset, log2 tau, TF-to-gene and co-membership area under the precision-recall curve over random, mean effective partners; the gate row +2 is included and marked), gate table, `extended_ladder.png` and `.pdf`, `extended_ladder_caption.md`. Figure: per dataset, left the two scores against log2 tau from -4 to +8 (stored and new points, dashed lines for flat-50 and CLR); right the path in the plane TF-to-gene (x) by co-membership (y) with local, CLR, flat-50 and unit temperature (log2 tau 0) marked.

## What is not done

No selection of a temperature, no interval, no test, no registration, no kill rule. The ladder points were fixed here in advance; the scores are on spent truth sets, so any temperature that looks good is not an accuracy result and would need a fresh test.
