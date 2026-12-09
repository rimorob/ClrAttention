# Can a small labelled subset set the number of neighbours? Nested cross-validation simulation (E. coli, exploratory)

Written before any number of this study exists. PI idea (8 Dec): set the width (effective partners per gene, keff) by nested cross-validation on a small labelled subset (5-10%), on the argument that the best width is roughly log-linear, so choosing it on a geometric grid needs few labels. Purpose: decide whether to put CV-chosen width into the B. subtilis preregistration. Exploratory, spent truths, cached scores only (no new operators). Code `analysis/nested_cv_width/`, outputs `results/nested_cv_width/`.

## Grids (cached)
- Local operator: width ladder (keff 2 to 128, half-octave; t = 9 fixed-depth rows; `results/width_ladder`).
- Global temperature: global-temperature ladder (13 temperatures, log2 tau -4 to +2, R9 rows; `results/global_temp_ladder`).

## Metrics (restricted universe: genes with at least one known edge in the truth)
- TF-to-gene AUPR/base, RegulonDB strong/confirmed; tuning units = TFs (a TF's whole target block moves together).
- Pooled regulon co-membership AUPR/base, RegulonDB strong/confirmed; tuning units = regulons (pairs of a regulon go with it; pairs shared by a tuning and a test regulon are dropped from the test side).

## Procedure
For each compendium (M3D, EcoMAC), metric, grid, and tuning fraction f in {5%, 10%, 20%}: 200 repeats (seed 1). Draw f of the units at random as the tuning set; pick the grid value with the highest metric on the tuning set; score that value on the remaining units (test set). Compare with (a) the oracle (best value on the test set) and (b) the fixed default (keff 10 for local; V2 tau for global).

## Amendment (8 Dec, before any number was read): gene-based split, PI's intended design
Run in addition to the unit splits above, same grids, metrics, fractions, repeats and reading. Draw f of ALL measured genes at random (f in {5%, 10%, 20%}). Tuning pairs = universe pairs with at least one gene in the draw; test pairs = universe pairs with neither gene in the draw (no pair on both sides). Choose the grid value on the tuning pairs, score it on the test pairs, compare with oracle and fixed default as above. Report the gene split and the unit split side by side; the fixed reading applies to each separately.

## Read-outs
Distribution of the chosen value (share within one octave of the oracle); test-set regret (oracle minus chosen, relative); gain of chosen over the fixed default (median, 10th/90th percentile, share of repeats with a gain); whether the chosen value transfers between the two metrics (TF edges vs co-membership).

## Reading (fixed now)
CV-chosen width earns a place in the B. subtilis preregistration if, at f = 10% on both compendia and for the metric in question, the median gain over the fixed default is at least 5% AND the chosen value is within one octave of the oracle in at least 80% of repeats. Otherwise keep the fixed default.

## Predictions
- TF edges: tuning sets of 5-10% of TFs (10 to 20 TFs) are too noisy; within-one-octave share below 80% at f = 5%.
- Co-membership: chosen widths are larger than 10 (consistent with the depth grid's 56-80) and the gain over keff 10 is under 5%.

## Not done
No new operators, no other datasets, no B. subtilis. Depth is held at t = 9; joint width-depth selection is not simulated.
