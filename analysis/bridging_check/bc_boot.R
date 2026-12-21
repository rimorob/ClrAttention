#!/usr/bin/env Rscript
# Bridging check (docs/plans/bridging_check_plan.md): paired block bootstrap of every arm on one dataset, from the cache of bc_run.R. DESCRIPTIVE; spent truths.
# TF-to-gene axis: blocks = regulators (weight of a pair = count of its owner). Co-membership axis: blocks = truth groups, block-weighted (positive pair: max count of the groups containing both
# genes; negative pair: m_a x m_b with m = max count of the groups containing the gene; never copying rows). B = 1000, set.seed(1) for each axis stream; the same replicate for every arm.
#   Rscript analysis/bridging_check/bc_boot.R --ds m3d|ecomac|k562|hepg2|yeast|kemmeren [--cores 8] [--boot 1000] [--out results/bridging_check]
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R"))   # wap_prep / wap (weighted AP over base rate), gl_options
O <- gl_options(commandArgs(TRUE), list(ds = "", cores = 8L, boot = 1000L, out = "results/bridging_check")); ds <- O$ds; B <- O$boot; T0 <- Sys.time()
say <- gl_say(file.path(O$out, sprintf("boot_%s.log", ds)))
CA <- readRDS(file.path(O$out, sprintf("cache_%s.rds", ds))); ids <- CA$ids; tf <- CA$tf; co <- CA$co; K <- co$K; G <- CA$G
say(sprintf("%s: %d arms, %d regulator blocks (%d with a known target), %d groups, %d TF-to-gene pairs, %d co-membership pairs, B = %d, cores %d", ds, length(ids), tf$n_tf, tf$n_reg_pos, K, length(tf$label), length(co$label), B, O$cores))
set.seed(1); CNT_tf <- vapply(seq_len(B), function(b) tabulate(sample.int(tf$n_tf, replace = TRUE), tf$n_tf), integer(tf$n_tf))
set.seed(1); CNT_co <- vapply(seq_len(B), function(b) tabulate(sample.int(K, replace = TRUE), K), integer(K))
Mp <- co$Mp; Mg <- co$Mg; rowMaxs <- matrixStats::rowMaxs; pos_rows <- co$pos_rows; gi <- co$genes_in; ci <- as.integer(co$i); cj <- as.integer(co$j); isneg <- co$label == 0L
w_co <- function(cnt) { ce <- c(cnt, 0L); ms <- rowMaxs(matrix(ce[Mp], nrow(Mp))); m <- numeric(G); m[gi] <- rowMaxs(matrix(ce[Mg], nrow(Mg))); w <- m[ci] * m[cj]; w[pos_rows] <- ms[co$sig_of_pos]; w }
PPt <- lapply(tf$V, wap_prep, y = tf$label); PPc <- lapply(co$V, wap_prep, y = co$label)
## gate: all-ones weights reproduce the point scores of both axes; the weight function with every count one gives weight one on every co-membership pair
w1 <- w_co(rep(1L, K)); chk <- list()
chk[[1]] <- data.frame(check = "co-membership weights with every group count 1 are all 1 (max abs deviation)", recomputed = max(abs(w1 - 1)), expected = 0, stringsAsFactors = FALSE)
for (a in ids) { chk[[length(chk) + 1L]] <- data.frame(check = paste(a, "all-ones weighted AP vs point - TF-to-gene"), recomputed = wap(PPt[[a]], rep(1, length(tf$label))), expected = CA$points[[a]][1], stringsAsFactors = FALSE)
  chk[[length(chk) + 1L]] <- data.frame(check = paste(a, "all-ones weighted AP vs point - co-membership"), recomputed = wap(PPc[[a]], w1), expected = CA$points[[a]][2], stringsAsFactors = FALSE) }
g <- do.call(rbind, chk); g$tol <- 1e-9; g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- g$abs_diff <= g$tol; g$dataset <- ds; gl_wcsv(g, file.path(O$out, sprintf("gate_boot_%s.csv", ds)))
if (!all(g$pass)) { print(g[!g$pass, ], digits = 12); say("BOOTSTRAP GATE FAILED"); quit(status = 1) }
say(sprintf("BOOTSTRAP GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff))); rm(w1); invisible(gc(verbose = FALSE))
one <- function(b) { wt <- as.numeric(CNT_tf[tf$ownpos, b]); wc <- w_co(CNT_co[, b]); c(vapply(PPt, function(p) wap(p, wt), 0), vapply(PPc, function(p) wap(p, wc), 0)) }
ch <- split(seq_len(B), rep(seq_len(O$cores), length.out = B))
res <- parallel::mclapply(ch, function(bs) { out <- vapply(bs, one, numeric(2L * length(ids))); out }, mc.cores = O$cores, mc.preschedule = TRUE)
bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), NA); if (any(bad)) stop("worker failed: ", res[bad][[1]])
R <- matrix(NA_real_, 2L * length(ids), B); for (k in seq_along(ch)) R[, ch[[k]]] <- res[[k]]
stopifnot(!anyNA(R), all(R > 0))
Rtf <- R[seq_along(ids), , drop = FALSE]; Rco <- R[length(ids) + seq_along(ids), , drop = FALSE]; rownames(Rtf) <- rownames(Rco) <- ids
saveRDS(list(ds = ds, ids = ids, B = B, tf = Rtf, co = Rco, points = CA$points, truths = CA$truths, n_reg_pos = tf$n_reg_pos, n_tf = tf$n_tf, K = K), file.path(O$out, sprintf("boot_%s.rds", ds)))
say(sprintf("done: %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
