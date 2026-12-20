#!/usr/bin/env Rscript
# Weights stage (truth-free): attention rows of every arm and version (plan section 1) from the cached fit; per-gene support and effective partners (Stage 1 inputs).
# Observed (--perm 0): also caches the triplets (gene, partner, weight) of every arm for the scoring stage. Permuted (--perm p): summaries only. Forked workers over genes
# (the empirical Bayes fits dominate); NO clr / OpenMP call in this process (forking after estimate_mi deadlocks), BLAS threads 1.
#   Rscript analysis/sparse_attention_arms/sa_weights.R --ds m3d|ecomac|k562|hepg2 --perm 0..10 [--workers 16] [--genes 0] [--tag ""]
suppressPackageStartupMessages(source("analysis/sparse_attention_arms/sa_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perm = 0L, workers = 16L, genes = 0L, tag = "")); ds <- O$ds; p <- O$perm; smoke <- O$genes > 0L; stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2"))
dir.create(file.path(SA$out, "stage1"), recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(SA$out, sprintf("weights_%s.log", ds))); T0 <- Sys.time()
K <- readRDS(sa_cache("fit", ds, p)); G <- K$G; NN <- G - 1L; C <- K$C; MI <- K$MI
rho_hat <- if (p == 0L) K$rho_hat else readRDS(sa_cache("fit", ds, 0L))$rho_hat   # the observed rho_hat is applied to the permuted matrix (part 4)
Z <- zmat(MI); rm(MI); T <- (Z + t(Z)) / sqrt(2 * (1 + rho_hat)); diag(T) <- NA; rm(Z); invisible(gc(verbose = FALSE))
say(sprintf("%s perm %d: %d genes, rho_hat %.6f, %d workers", ds, p, G, rho_hat, O$workers))
if (smoke) { set.seed(1); rows <- sort(sample(G, O$genes)) } else rows <- seq_len(G)
t0 <- Sys.time(); R <- parallel::mclapply(rows, function(i) sa_row(i, C, T), mc.cores = O$workers, mc.preschedule = TRUE)
bad <- vapply(R, function(x) !is.list(x), NA); if (any(bad)) stop("row task failed: ", R[bad][[1]])
say(sprintf("rows built in %.0f s; peak RSS of the parent %.2f GB", as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))
if (smoke) { G2 <- length(rows); R2 <- R } else { G2 <- G; R2 <- R }
ids <- SA_ARMS$id; TRP <- sa_triplets(R2, ids); if (smoke) for (id in ids) TRP[[id]]$i <- rows[TRP[[id]]$i]
pg <- data.frame(gene = rows, n_cand = vapply(R, function(r) r$dg$n_cand, 0L), kstar_hc = vapply(R, function(r) r$dg$kstar_hc, 0L), kstar_bj = vapply(R, function(r) r$dg$kstar_bj, 0L),
                 ash_fail = vapply(R, function(r) isTRUE(r$dg$ash_fail), NA), lf_fail = vapply(R, function(r) isTRUE(r$dg$lf_fail), NA))
for (id in ids) { s <- sa_gene_stats(list(i = match(TRP[[id]]$i, rows), w = TRP[[id]]$w), length(rows)); pg[[paste0("support_", id)]] <- s$support; pg[[paste0("eff_", id)]] <- s$eff }
tag <- if (smoke) "_smoke" else ""; utils::write.csv(pg, file.path(SA$out, "stage1", sprintf("pergene_%s_p%02d%s.csv", ds, p, tag)), row.names = FALSE)
say(sprintf("empirical Bayes fit failures: adaptive shrinkage %d, local false discovery rate package %d of %d rows", sum(pg$ash_fail), sum(pg$lf_fail), length(rows)))
print(do.call(rbind, lapply(ids, function(id) data.frame(id = id, median_support = stats::median(pg[[paste0("support_", id)]]), median_eff = stats::median(pg[[paste0("eff_", id)]], na.rm = TRUE),
  share_abstain = mean(pg[[paste0("support_", id)]] == 0)))), digits = 4, row.names = FALSE)
if (p == 0L && !smoke) {   # checks against stored objects, then the triplet cache
  Tm <- gt_topmat(C); idm <- matrix(NA_integer_, G, SA$cap); u <- TRP$UT_c; pos <- sequence(tabulate(u$i, G)); idm[cbind(u$i, pos)] <- u$j
  say("capped candidate sets identical to gt_topmat: ", identical(idm, Tm$idx)); stopifnot(identical(idm, Tm$idx))
  if (ds %in% c("m3d", "ecomac")) { ref <- utils::read.csv(sprintf("results/null_softmax_probe/part4/per_gene_%s.csv", ds)); ok <- identical(as.integer(ref[["H.G_kstar"]]), pg$kstar_hc); say("higher-criticism k* identical to part 4 per_gene file: ", ok); stopifnot(ok) }
  saveRDS(list(ds = ds, G = G, rho_hat = rho_hat, TRP = TRP, pg = pg), sa_cache("wts", ds, 0L), compress = FALSE) }
if (p == 10L && ds %in% c("m3d", "ecomac") && !smoke) { ref <- utils::read.csv(sprintf("results/null_softmax_probe/part4/per_gene_%s.csv", ds)); ok <- identical(as.integer(ref[["H.G_kstar_perm"]]), pg$kstar_hc)
  say("permutation 10: higher-criticism k* identical to part 4 per_gene file: ", ok) }
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
