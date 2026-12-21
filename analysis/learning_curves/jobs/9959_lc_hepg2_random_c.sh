. jobs_pc/common.sh
# mem: 11
# cpus: 8
# Learning curves (docs/plans/learning_curves_plan.md): hepg2, random subsets, sizes 150,104 (parallel helper; the first job skips what this one has finished). Descriptive; spent truths; B. subtilis untouched.
set -e
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/learning_curves/lc_run.R --ds hepg2 --kind random --sizes 150,104 --reps 10 --threads 8 --tag c
