. jobs_pc/common.sh
# mem: 22
# cpus: 4
# docs/plans/depth_per_dataset_plan.md, stage B rules 1 and 2: one lane of (dataset:split) runs, label-free.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=1
for x in hepg2:1 hepg2:2 hepg2:3; do nice -n 19 Rscript analysis/depth_per_dataset/dp_labelfree.R --ds ${x%:*} --part split --splits ${x#*:} --threads 4; done
