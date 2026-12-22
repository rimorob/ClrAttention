#!/usr/bin/env Rscript
# Regulator overlap (docs/plans/heldout_battery_overlap_addendum.md). LABEL-FREE structure of one SPENT truth: the TF-to-gene pairs and the groups,
# rebuilt with the SAME truth code as the bridging check (lines 1-42 of analysis/bridging_check/bc_run.R, evaluated unchanged), checked against its cache.
# No arm is scored and no expression value is used (the expression matrix is loaded by the shared loader and then dropped).
#   Rscript analysis/battery_overlap/bo_structure.R --ds m3d|ecomac|k562|hepg2|yeast|kemmeren
src <- readLines("analysis/bridging_check/bc_run.R")
i_end <- grep("^n_reg_pos <- ", src)[1]
args0 <- commandArgs(TRUE)
# route the bridging-check log helper into this directory (the code only writes run_<ds>_smoke.log under O$out)
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c(args0, "--out", "results/battery_overlap", "--mode", "smoke") else base::commandArgs()
eval(parse(text = src[1:i_end]), globalenv())
rm(X, f, C); invisible(gc(verbose = FALSE))
stopifnot(exists("E"), exists("tfs"), exists("grp"), exists("ownpos"))
## gate: the rebuilt structure equals the cache of the bridging check
CA <- readRDS(file.path("results/bridging_check", sprintf("cache_%s.rds", ds)))
g <- c(label_identical = identical(as.integer(CA$tf$label), as.integer(E$label)), ownpos_identical = identical(as.integer(CA$tf$ownpos), as.integer(ownpos)),
       n_tf_equal = CA$tf$n_tf == length(tfs), n_reg_pos_equal = CA$tf$n_reg_pos == n_reg_pos, K_equal = CA$co$K == length(grp),
       membership_count_equal = sum(CA$co$Mg <= CA$co$K) == sum(lengths(lapply(grp, unique))))
print(g); if (!all(g)) { say("STRUCTURE GATE FAILED"); quit(status = 1) }
pos <- E$label == 1L
out <- list(ds = ds, G = G, genes = genes, tf_ids = tfs, n_tf = length(tfs), tf_pair_i = E$i, tf_pair_j = E$j, label = as.integer(E$label), ownpos = as.integer(ownpos),
            groups = lapply(grp, function(m) sort(unique(as.integer(m)))), tf_truth = tfname, group_truth = cmname, gate = g)
saveRDS(out, file.path("results/battery_overlap", sprintf("structure_%s.rds", ds)))
say(sprintf("structure saved: %d regulator blocks, %d positive pairs, %d groups", length(tfs), sum(pos), length(grp)))
