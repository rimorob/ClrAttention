. jobs_pc/common.sh
# mem: 9
# cpus: 8
# after: 9997_dpd_edge_m3d
# docs/plans/depth_per_dataset_plan.md. Exploratory; spent truths; B. subtilis and Arabidopsis untouched.
set -e
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=1; nice -n 19 Rscript analysis/depth_per_dataset/dp_labelfree.R --ds ecomac --part edge --threads 8
