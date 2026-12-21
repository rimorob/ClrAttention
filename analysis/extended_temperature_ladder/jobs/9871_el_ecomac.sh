. jobs_pc/common.sh
# mem: 5
# cpus: 8
# Extended global-temperature ladder (docs/plans/extended_temperature_ladder_plan.md) on ecomac: gate first (log2 tau +2 and CLR reproduce the stored Pareto points to 1e-9; stops on failure), then log2 tau +3, +4, +5, +6, +8 (TF-to-gene and co-membership scores, mean effective partners). Existing operator code only. Descriptive; spent truths; nothing selected. Declared memory from a smoke run (gate point only): ecomac 2.4 GB, k562 3.8 GB, hepg2 7.8 GB, m3d as ecomac.
set -e
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/extended_temperature_ladder/el_run.R --ds ecomac --threads 8
