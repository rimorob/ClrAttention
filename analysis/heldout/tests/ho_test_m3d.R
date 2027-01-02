#!/usr/bin/env Rscript
# Test (a): the full chain on the development dataset M3D; point scores of all six methods against the stored scores (relative difference at most 1e-6).
#   OPENBLAS_NUM_THREADS=8 nice -n 19 Rscript analysis/heldout/tests/ho_test_m3d.R [--threads 8] [--boot 50] [--halves 2] [--out results/heldout/tests/m3d]
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/tests/ho_dev_m3d.R")
O <- ho_args(commandArgs(TRUE), list(threads = 8L, boot = 50L, halves = 2L, cores = 8L, out = "results/heldout/tests/m3d")); unlink(O$out, recursive = TRUE); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)   # a finished organism cannot be scored again: start from an empty directory
say <- ho_say(file.path(O$out, "test.log")); H <- ho_dev_common("m3d"); T <- H$truths$sc
say(sprintf("structure: %d genes, %d profiles; TF-to-gene %d pairs, %d positive, %d regulators; co-membership %d pairs, %d positive, %d groups", length(H$genes), ncol(H$X), T$tf$n_pairs, T$tf$n_pos, length(T$regs), T$co$n_pairs, T$co$n_pos, T$co$n_groups))
say("stored structure (results/method_refresh log): 391035 TF pairs, 3971 positive, 199 regulators; 1762067 co-membership pairs, 166112 positive, 155 groups")
ho_score_org(H, O$out, threads = O$threads, boot = O$boot, halves = O$halves, cores = O$cores, say = say)
chk <- ho_check_complete(O$out); say(paste("completion check:", chk$complete, chk$why))
pt <- utils::read.csv(file.path(O$out, "point.csv")); st <- utils::read.csv("results/method_refresh/scores_m3d.csv"); rows <- lapply(HO_METHODS, function(m) { s <- st[st$arm == HO_DEV_ID[[m]], ]; p <- pt[pt$method == m, ]
  data.frame(method = m, axis = c("TF-to-gene", "co-membership"), heldout_code = c(p$tf_ratio, p$co_ratio), stored = c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base)) })
g <- do.call(rbind, rows); g$rel_diff <- abs(g$heldout_code / g$stored - 1); g$pass <- g$rel_diff <= 1e-6; print(g, digits = 12); utils::write.csv(g, file.path(O$out, "gate_m3d.csv"), row.names = FALSE)
say(sprintf("TEST (a) %s: max relative difference %.3g over %d scores", if (all(g$pass)) "PASSED" else "FAILED", max(g$rel_diff), nrow(g))); if (!all(g$pass) || !chk$complete) quit(status = 1)
