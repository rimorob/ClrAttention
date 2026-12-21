. jobs_pc/common.sh
# mem: 5
# cpus: 8
# Popularity dial (docs/plans/popularity_dial_plan.md) on ecomac: stationary vector by direct sparse solve, gates G1 (stops on failure) and G2, truth-free diagnostics, the 12 dial cells of this dataset. Existing operator and scorer code only. Descriptive; spent truths. Declared memory from a smoke run of the gates on hepg2 (peak 9.8 GB, wall 28 min); other datasets scaled by gene count and the symmetrised-log unit-temperature runs (ecomac 2.3 GB, k562 3.4 GB, hepg2 8.7 GB).
set -e
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/popularity_dial/pd_run.R --ds ecomac --threads 8
