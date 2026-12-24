. jobs_pc/common.sh
# mem: 18
# cpus: 8
# after: 9991_dpd_scores_hepg2
# docs/plans/depth_per_dataset_plan.md. Exploratory; spent truths; B. subtilis and Arabidopsis untouched.
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; nice -n 19 Rscript analysis/depth_per_dataset/dp_boot.R --ds hepg2 --cores 8
