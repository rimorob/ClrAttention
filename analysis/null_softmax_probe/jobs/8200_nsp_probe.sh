. jobs_pc/common.sh
# mem: 20
# cpus: 4
# Null-calibrated softmax probe (docs/plans/null_softmax_probe_plan.md): truth-free; M3D then EcoMAC, 3 permutations (registered seeds p = 1..3), observed + permuted CLR fits, null check, three calibrations x two conversions, effective partners and slopes. Exploratory, descriptive. Smoke-measured whole-process peak extrapolated to the full size is about 7 GB (single process, no forked workers); declared memory is at least 2.5 times that.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/null_softmax_probe/nsp_run.R --ds m3d --perms 3 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp_run.R --ds ecomac --perms 3 --threads 4
