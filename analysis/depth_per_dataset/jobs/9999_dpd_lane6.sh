. jobs_pc/common.sh
# mem: 11
# cpus: 4
# docs/plans/depth_per_dataset_plan.md, stage B rules 1 and 2: one lane of (dataset:split) runs, label-free.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=1
for x in yeast:2 yeast:3 yeast:4 yeast:5 yeast:6 yeast:7 yeast:8 m3d:3 m3d:4; do nice -n 19 Rscript analysis/depth_per_dataset/dp_labelfree.R --ds ${x%:*} --part split --splits ${x#*:} --threads 4; done
