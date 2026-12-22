#!/usr/bin/env Rscript
# Regulator overlap (docs/plans/heldout_battery_overlap_addendum.md). On ONE spent dataset: the paired block bootstrap of the bridging check (bc_boot.R, same weights, same
# weighted-AP code) for the three arms of the planned co-primary contrasts (unit temperature sign kept = A1, CLR 2007 = A3, local attention + symmetrised-log = A5), run with
#   (plain)   regulators (TF-to-gene axis) and groups (co-membership axis) resampled one by one, as the bridging check did, and
#   (cluster) clusters of overlapping regulators / groups resampled (weight of a pair = number of times its owner's cluster is drawn).
# Cluster rule fixed in analysis/battery_overlap/bo_overlap.R (average Jaccard 0.25; sensitivity 0.10 and 0.50). Independent streams for the two axes.
# The scores of the arms come from the cache of the bridging check; nothing is rescored. DESCRIPTIVE; spent truths; B. subtilis untouched.
#   Rscript analysis/battery_overlap/bo_boot.R --ds m3d|... [--boot 2000] [--boot_sens 1000] [--cores 8]
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", cores = 8L, boot = 2000L, boot_sens = 1000L, out = "results/battery_overlap")); ds <- O$ds; T0 <- Sys.time()
say <- gl_say(file.path(O$out, sprintf("boot_%s.log", ds)))
CA <- readRDS(file.path("results/bridging_check", sprintf("cache_%s.rds", ds))); CL <- readRDS(file.path(O$out, "clusters_spent.rds"))[[ds]]
arms <- c("A1", "A3", "A5"); tf <- CA$tf; co <- CA$co; K <- co$K; G <- CA$G; stopifnot(all(arms %in% CA$ids), tf$n_tf == CL$n_tf, K == CL$K)
rowMaxs <- matrixStats::rowMaxs; Mp <- co$Mp; Mg <- co$Mg; pos_rows <- co$pos_rows; gi <- co$genes_in; ci <- as.integer(co$i); cj <- as.integer(co$j)
w_co <- function(cnt) { ce <- c(cnt, 0L); ms <- rowMaxs(matrix(ce[Mp], nrow(Mp))); m <- numeric(G); m[gi] <- rowMaxs(matrix(ce[Mg], nrow(Mg))); w <- m[ci] * m[cj]; w[pos_rows] <- ms[co$sig_of_pos]; w }
PPt <- lapply(tf$V[arms], wap_prep, y = tf$label); PPc <- lapply(co$V[arms], wap_prep, y = co$label)
gate <- c(vapply(arms, function(a) abs(wap(PPt[[a]], rep(1, length(tf$label))) - CA$points[[a]][1]), 0), vapply(arms, function(a) abs(wap(PPc[[a]], w_co(rep(1L, K))) - CA$points[[a]][2]), 0))
say(sprintf("%s: gate max abs diff %.3g; %d regulator blocks, %d groups; clusters at J >= 0.25: %d regulator clusters, %d group clusters", ds, max(gate), tf$n_tf, K, max(CL$tf$primary), max(CL$co$primary)))
if (max(gate) > 1e-9) { say("GATE FAILED"); quit(status = 1) }
cnt_plain <- function(n, B, seed) { set.seed(seed); vapply(seq_len(B), function(b) tabulate(sample.int(n, replace = TRUE), n), integer(n)) }
cnt_clust <- function(cl, B, seed) { set.seed(seed); nc <- max(cl); vapply(seq_len(B), function(b) tabulate(sample.int(nc, replace = TRUE), nc)[cl], integer(length(cl))) }
run <- function(CNT, axis) { B <- ncol(CNT); ch <- split(seq_len(B), rep(seq_len(O$cores), length.out = B))
  f <- if (axis == "tf") function(b) vapply(PPt, wap, 0, w = as.numeric(CNT[tf$ownpos, b])) else function(b) vapply(PPc, wap, 0, w = w_co(CNT[, b]))
  res <- parallel::mclapply(ch, function(bs) vapply(bs, f, numeric(length(arms))), mc.cores = O$cores, mc.preschedule = TRUE)
  bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), NA); if (any(bad)) stop("worker failed: ", res[bad][[1]])
  R <- matrix(NA_real_, length(arms), B, dimnames = list(arms, NULL)); for (k in seq_along(ch)) R[, ch[[k]]] <- res[[k]]; stopifnot(!anyNA(R), all(R > 0)); R }
nm <- names(CL$tf)   # primary, loose, strict
R <- list(ds = ds, arms = arms, points = CA$points[arms], B = O$boot, B_sens = O$boot_sens)
R$tf_plain <- run(cnt_plain(tf$n_tf, O$boot, 101L), "tf"); R$co_plain <- run(cnt_plain(K, O$boot, 102L), "co"); say("plain done")
R$tf_cluster <- list(); R$co_cluster <- list()
for (k in seq_along(nm)) { B <- if (nm[k] == "primary") O$boot else O$boot_sens
  R$tf_cluster[[nm[k]]] <- run(cnt_clust(CL$tf[[nm[k]]], B, 103L + 10L * k), "tf"); R$co_cluster[[nm[k]]] <- run(cnt_clust(CL$co[[nm[k]]], B, 104L + 10L * k), "co")
  say(sprintf("cluster %s done (%d regulator clusters, %d group clusters)", nm[k], max(CL$tf[[nm[k]]]), max(CL$co[[nm[k]]]))) }
saveRDS(R, file.path(O$out, sprintf("boot_%s.rds", ds))); say(sprintf("done: %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
