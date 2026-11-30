. jobs_pc/common.sh
# mem: 20
# cpus: 4
# Null-calibrated softmax probe PART 2 (docs/plans/null_softmax_probe_plan_part2.md): truth-free; row-background quantile (Q) and gamma (X) calibrations, comb/stou, registered and smallest-p candidates, effective partners, equivalence, slopes, abstention check on 3 permuted matrices (recomputed). Exploratory, descriptive. Smoke-measured whole-process peak 0.46 GB at 800 genes and 0.92 GB at 1600 genes, quadratic extrapolation to 4297 genes at most about 6.6 GB; declared memory is at least 2.5 times that.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/null_softmax_probe/nsp2_run.R --ds m3d --perms 3 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp2_run.R --ds ecomac --perms 3 --threads 4
