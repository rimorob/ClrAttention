#!/usr/bin/env Rscript
# Signed z / empirical z (docs/plans/signed_z_and_ecdf_plan.md + amendment 1): paired block bootstrap of every arm on one dataset from the cache of sz_run.R, plain and clustered.
# Blocks: regulators (TF-to-gene axis) and truth groups (co-membership axis; same weights as bc_boot.R). Datasets that share a truth draw the SAME replicate, matched by name over the
# pooled name list (yeast/Kemmeren: regulator axis only). Clusters: average linkage on 1 - Jaccard of the pooled target (member) sets, cut at average Jaccard 0.25 (bo_overlap.R rule).
# The count matrices are a function of the stored truth structure and fixed seeds only, so the two datasets of a pair can run as separate jobs.
#   Rscript analysis/signed_z/sz_boot.R --ds m3d|... [--cores 8] [--boot 1000] [--mode full|smoke] [--out results/signed_z]
suppressPackageStartupMessages({ source("analysis/direct_edge_defect/lib.R"); library(Matrix) })
O <- gl_options(commandArgs(TRUE), list(ds = "", cores = 8L, boot = 1000L, mode = "full", out = "results/signed_z")); ds <- O$ds; B <- O$boot; T0 <- Sys.time()
sfx <- if (O$mode == "full") "" else "_smoke"; say <- gl_say(file.path(O$out, sprintf("boot_%s%s.log", ds, sfx)))
CA <- readRDS(file.path(O$out, sprintf("cache_%s%s.rds", ds, sfx))); ids <- CA$ids; tf <- CA$tf; co <- CA$co; K <- co$K; G <- CA$G
## ---- resamples ----------------------------------------------------------------------------------------------------------------------------------------
PAIRS <- list(c("yeast", "kemmeren"), c("m3d", "ecomac"), c("k562", "hepg2")); p <- which(vapply(PAIRS, function(x) ds %in% x, NA)); partners <- PAIRS[[p]]
ST <- lapply(stats::setNames(partners, partners), function(d) readRDS(sprintf("results/battery_overlap/structure_%s.rds", d)))
# the stored structure is the structure of this cache
stopifnot(identical(ST[[ds]]$genes[ST[[ds]]$tf_ids], tf$names), identical(names(ST[[ds]]$groups), co$names), identical(as.integer(ST[[ds]]$ownpos), as.integer(tf$ownpos)),
          !anyDuplicated(tf$names), !anyDuplicated(co$names))
tf_sets <- function(S) { pos <- S$label == 1L; own <- S$tf_ids[S$ownpos]; partner <- ifelse(own == S$tf_pair_i, S$tf_pair_j, S$tf_pair_i)
  tg <- split(S$genes[partner[pos]], factor(S$ownpos[pos], levels = seq_len(S$n_tf))); stats::setNames(tg, S$genes[S$tf_ids]) }
co_sets <- function(S) lapply(S$groups, function(m) S$genes[m])
jac <- function(sets) { n <- length(sets); u <- unique(unlist(sets)); M <- sparseMatrix(i = rep(seq_len(n), lengths(sets)), j = match(unlist(sets), u), x = 1, dims = c(n, length(u))); M@x[] <- 1
  I <- as.matrix(tcrossprod(M)); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 0); diag(J) <- 1; J }
resamples <- function(setlist, own_names, axis) {   # setlist: one named list of sets per dataset drawn together
  U <- sort(unique(unlist(lapply(setlist, names))), method = "radix")
  sets <- lapply(U, function(nm) unique(unlist(lapply(setlist, function(s) s[[nm]])))); names(sets) <- U
  cl <- stats::cutree(stats::hclust(stats::as.dist(1 - jac(sets)), "average"), h = 0.75)
  k <- match(own_names, U); stopifnot(!anyNA(k))
  off <- if (length(setlist) == 1L) 10000L * match(ds, partners) else 0L   # unmatched axes get their own stream per dataset
  seed <- function(type) 1000L + 100L * p + 10L * axis + type + off
  set.seed(seed(1L)); plain <- vapply(seq_len(B), function(b) tabulate(sample.int(length(U), replace = TRUE), length(U))[k], integer(length(k)))
  nc <- max(cl); set.seed(seed(2L)); clus <- vapply(seq_len(B), function(b) tabulate(sample.int(nc, replace = TRUE), nc)[cl[k]], integer(length(k)))
  list(plain = plain, cluster = clus, n_pooled_names = length(U), n_clusters = nc, matched = length(setlist) > 1L) }
tfs_l <- lapply(ST, tf_sets); RTF <- resamples(tfs_l, tf$names, 1L)
cos_l <- if (p == 1L) list(co_sets(ST[[ds]])) else lapply(ST, co_sets); RCO <- resamples(cos_l, co$names, 2L)
say(sprintf("%s: %d arms; regulator axis: %d blocks, %d pooled names, %d clusters; group axis: %d blocks, %d pooled names, %d clusters, matched %s; B = %d, cores %d",
  ds, length(ids), tf$n_tf, RTF$n_pooled_names, RTF$n_clusters, K, RCO$n_pooled_names, RCO$n_clusters, RCO$matched, B, O$cores))
## ---- weighted scores -------------------------------------------------------------------------------------------------------------------------------------
Mp <- co$Mp; Mg <- co$Mg; rowMaxs <- matrixStats::rowMaxs; pos_rows <- co$pos_rows; gi <- co$genes_in; ci <- as.integer(co$i); cj <- as.integer(co$j)
w_co <- function(cnt) { ce <- c(cnt, 0L); ms <- rowMaxs(matrix(ce[Mp], nrow(Mp))); m <- numeric(G); m[gi] <- rowMaxs(matrix(ce[Mg], nrow(Mg))); w <- m[ci] * m[cj]; w[pos_rows] <- ms[co$sig_of_pos]; w }
PPt <- lapply(tf$V[ids], wap_prep, y = tf$label); PPc <- lapply(co$V[ids], wap_prep, y = co$label)
w1 <- w_co(rep(1L, K)); chk <- c(max(abs(w1 - 1)), vapply(ids, function(a) abs(wap(PPt[[a]], rep(1, length(tf$label))) - CA$points[[a]][1]), 0), vapply(ids, function(a) abs(wap(PPc[[a]], w1) - CA$points[[a]][2]), 0))
gl_wcsv(data.frame(dataset = ds, check = c("co-membership weights all one", paste(ids, "all-ones weighted AP vs point - TF-to-gene"), paste(ids, "all-ones weighted AP vs point - co-membership")),
  abs_diff = chk, tol = 1e-9, pass = chk <= 1e-9), file.path(O$out, sprintf("gate_boot_%s%s.csv", ds, sfx)))
if (!all(chk <= 1e-9)) { say("BOOTSTRAP GATE FAILED"); quit(status = 1) }
say(sprintf("BOOTSTRAP GATE PASSED: %d checks, max abs diff %.3g", length(chk), max(chk))); rm(w1); invisible(gc(verbose = FALSE))
run <- function(CNT, axis) { ch <- split(seq_len(B), rep(seq_len(O$cores), length.out = B))
  f <- if (axis == "tf") function(b) vapply(PPt, wap, 0, w = as.numeric(CNT[tf$ownpos, b])) else function(b) vapply(PPc, wap, 0, w = w_co(CNT[, b]))
  res <- parallel::mclapply(ch, function(bs) vapply(bs, f, numeric(length(ids))), mc.cores = O$cores, mc.preschedule = TRUE)
  bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), NA); if (any(bad)) stop("worker failed: ", res[bad][[1]])
  R <- matrix(NA_real_, length(ids), B, dimnames = list(ids, NULL)); for (k in seq_along(ch)) R[, ch[[k]]] <- res[[k]]; stopifnot(!anyNA(R), all(R > 0)); R }
out <- list(ds = ds, ids = ids, B = B, points = CA$points)
for (type in c("plain", "cluster")) { out[[type]] <- list(tf = run(RTF[[type]], "tf"), co = run(RCO[[type]], "co")); say(sprintf("%s done", type)) }
out$info <- data.frame(dataset = ds, axis = c("regulators", "groups"), blocks = c(tf$n_tf, K), pooled_names = c(RTF$n_pooled_names, RCO$n_pooled_names), clusters = c(RTF$n_clusters, RCO$n_clusters), matched_with_partner = c(RTF$matched, RCO$matched))
saveRDS(out, file.path(O$out, sprintf("boot_%s%s.rds", ds, sfx)))
say(sprintf("done: %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
