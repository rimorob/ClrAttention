. jobs_pc/common.sh
# mem: 6
# cpus: 2
# Resolution-dial pilots, pilot 2 smoke run (ecomac, replicate 1, 2 permutations): timing and peak memory; not a result.
set -e
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=1
nice -n 19 Rscript analysis/dial_pilots/dp2_rep.R --ds ecomac --b 1 --perms 2 --threads 2 --tag _smoke
