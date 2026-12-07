. jobs_pc/common.sh
# mem: 14
# cpus: 4
# Null-calibrated softmax probe PART 5 (docs/plans/null_softmax_probe_plan_part5.md): truth-free; eigengene residualisation K in {0,1,2,3,5,10,20,40}, MI/z/s and 3-permutation null recomputed per K, saturation / retention / breadth read-outs. Exploratory, descriptive. Smoke-measured whole-process peak 0.36 GB (800 genes, M3D) and 1.0 GB (1600 genes, EcoMAC, ComBat loads the full matrix first); at full size estimated about 5 GB; declared memory is at least 2.5 times that.
set -e
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/null_softmax_probe/nsp5_run.R --ds m3d --perms 3 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp5_run.R --ds ecomac --perms 3 --threads 4
nice -n 19 Rscript analysis/null_softmax_probe/nsp5_figure.R
