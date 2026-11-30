. jobs_pc/common.sh
# mem: 22
# cpus: 4
# Null-calibrated softmax probe PART 3 (docs/plans/null_softmax_probe_plan_part3.md): truth-free; fixed-df chi-square (C1), permutation-df chi-square (C2), permutation-null gamma (G0) and quantile (Q0) calibrations, comb/stou, 10 permutations (matrices kept in memory), held-out abstention check. Exploratory, descriptive. Smoke-measured whole-process peak 0.42 GB at 800 genes (M3D) and 1.28 GB at 1600 genes (EcoMAC), fit 0.15 + 4.2e-7 G^2 GB, extrapolated about 8 GB at 4297 genes; declared memory is at least 2.5 times that.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/null_softmax_probe/nsp3_run.R --ds m3d --perms 10 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp3_run.R --ds ecomac --perms 10 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp3_figure.R
