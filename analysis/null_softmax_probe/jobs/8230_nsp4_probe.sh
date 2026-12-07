. jobs_pc/common.sh
# mem: 24
# cpus: 4
# Null-calibrated softmax probe PART 4 (docs/plans/null_softmax_probe_plan_part4.md): truth-free; Rayleigh q-values (R-glob, R-row), Efron empirical null per row (E), higher criticism per row (H-E, H-R, H-G); conversions (a)-(e); held-out permutation 10. Exploratory, descriptive. Smoke-measured whole-process peak 0.43 GB at 800 genes (M3D) and 1.12 GB at 1600 genes (EcoMAC); extrapolated about 8-9 GB at 4297 genes; declared memory at least 2.5 times that.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/null_softmax_probe/nsp4_run.R --ds m3d --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp4_run.R --ds ecomac --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp4_figure.R
