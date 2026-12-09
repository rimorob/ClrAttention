# Pareto figure, human extension: symmetrised-log, flat-50 and both ladders on K562 and HepG2 (descriptive)

Written before any number of this extension exists. Descriptive, no test. Adds to `results/pareto/` the points missing on K562 and HepG2: tcaCLR symmetrised-log, flat attention over the top 50 candidates, the global-temperature ladder (13 temperatures, log2 -4 to +2, t = 9) and the local width ladder (same keff grid as E. coli, t = 9), built with the existing code (`analysis/symlog_arm/`, `analysis/hc_eig_scoring/`, `analysis/global_temp_ladder/`, width-ladder code). Same axes and universes as the existing figure (TF-to-gene restricted universe, DoRothEA A-B; regulon co-membership, DoRothEA A-B). Complexes (K562 CORUM, HepG2 the complex truth used in the ladder) are reported in the points table as a third read-out, not plotted.

Reading (fixed now): symmetrised-log "dominates local" on a dataset if it is at least local on both plotted axes; this is reported as descriptive, with complexes alongside. It changes nothing about the registered method by itself.
Prediction: symmetrised-log does not dominate local on either human dataset.
