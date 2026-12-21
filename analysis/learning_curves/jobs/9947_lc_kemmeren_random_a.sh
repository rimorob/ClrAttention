. jobs_pc/common.sh
# mem: 6
# cpus: 8
# Learning curves (docs/plans/learning_curves_plan.md): kemmeren, random subsets, sizes 50,72,104,150. Descriptive; spent truths; B. subtilis untouched.
set -e
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/learning_curves/lc_run.R --ds kemmeren --kind random --sizes 50,72,104,150 --reps 10 --threads 8 --tag a
