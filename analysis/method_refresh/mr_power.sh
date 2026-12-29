#!/bin/bash
# Power scripts of 22 Dec, unchanged except for their root folder, on the refreshed inputs. Usage: mr_power.sh unit_all|tail_all ["clr names"] [resume at this script, e.g. battery_power/bpw_extra]
# Arms in their format: A1 = main fixed/tail width, A5 = local width, A3 = the CLR comparison, A2 and A4 = the two legacy comparators.
set -e; cd "$(dirname "$0")/../.."; MAIN=$1; CLRS=${2:-"clr_euclidean clr_stouffer_signed"}; FROM=${3:-}; R=results/method_refresh/power
for CLR in $CLRS; do
  D=$R/$CLR; mkdir -p $D/results/bridging_check $D/results/learning_curves $D/results/bsub_power_recalc $D/results/battery_power $D/code $D/analysis/battery_power
  Rscript - $MAIN $CLR $D <<'R'
a <- commandArgs(TRUE); map <- c(A1 = a[1], A2 = "legacy_unit_clipped", A3 = a[2], A4 = "legacy_local_registered", A5 = "local_all"); o <- "results/method_refresh"; D <- a[3]; dss <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2")
tr <- read.csv("results/bridging_check/truths.csv"); write.csv(tr, file.path(D, "results/bridging_check/truths.csv"), row.names = FALSE)
for (d in dss) { b <- readRDS(file.path(o, sprintf("boot_%s.rds", d))); f <- function(x) { x <- x[map, ]; rownames(x) <- names(map); x }
  saveRDS(list(ds = d, B = b$B, tf = f(b$plain$tf), co = f(b$plain$co), points = stats::setNames(b$points[map], names(map)), truths = tr[tr$dataset == d, ]), file.path(D, sprintf("results/bridging_check/boot_%s.rds", d))) }
old <- read.csv("results/learning_curves/subset_scores.csv"); new <- do.call(rbind, lapply(list.files(file.path(o, "subsets"), full.names = TRUE), read.csv)); cols <- c("dataset", "kind", "n", "rep", "arm", "Q")
full <- do.call(rbind, lapply(dss, function(d) { s <- read.csv(file.path(o, sprintf("scores_%s.csv", d))); data.frame(dataset = d, kind = "full", n = unique(old$n[old$dataset == d & old$kind == "full"]), rep = 0, arm = names(map), Q = s$Q[match(map, s$arm)]) }))
m <- map[c("A1", "A3", "A5")]; nw <- new[new$arm %in% m, cols]; nw$arm <- names(m)[match(nw$arm, m)]; ol <- old[old$arm %in% c("A2", "A4") & old$kind != "full" & old$n != 50, cols]
x <- rbind(nw, ol, full); t <- table(paste(x$dataset, x$kind, x$n, x$rep)); cat(a[2], ": draws", length(t), "arms per draw", unique(t), "\n"); stopifnot(all(t == 5)); write.csv(x, file.path(D, "results/learning_curves/subset_scores.csv"), row.names = FALSE)
R
  for f in bsub_power_recalc/bp_run bsub_power_recalc/bp_tables battery_power/bpw_inputs battery_power/bpw_sim battery_power/bpw_extra; do
    [ "$f" = "$FROM" ] && FROM=""
    sed "s#/home/boris/Projects/ClrAttention#$PWD/$D#g" analysis/$f.R > $D/code/$(basename $f).R
    case $f in battery_power/*) cp $D/code/$(basename $f).R $D/analysis/$f.R;; esac   # bpw_extra reads bpw_sim.R from here
    [ -n "$FROM" ] && continue
    Rscript $D/code/$(basename $f).R > $D/code/$(basename $f).log 2>&1 || { echo "FAILED $f"; tail -n 5 $D/code/$(basename $f).log; exit 1; }; done; done; echo power done
