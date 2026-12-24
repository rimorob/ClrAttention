#!/usr/bin/env Rscript
# Stage A bootstrap and cross-fit of docs/plans/depth_per_dataset_plan.md (amendments 7-9), one dataset, from the cache of dp_scores.R.
# Block resamples are those of analysis/signed_z/sz_boot.R (same seeds; datasets sharing a truth draw the same replicate); plain and clustered.
# Cross-fit: genes split into two halves (by name, shared between datasets of one truth), depth chosen by Q on one half, log Q(t)/Q(9) scored on the other.
#   Rscript analysis/depth_per_dataset/dp_boot.R --ds m3d|... [--cores 8] [--boot 1000] [--out results/depth_per_dataset]
suppressPackageStartupMessages({ source("analysis/direct_edge_defect/lib.R"); library(Matrix); library(Rcpp) })
Rcpp::sourceCpp("analysis/depth_per_dataset/dp_wap.cpp")
O <- gl_options(commandArgs(TRUE), list(ds = "", cores = 8L, boot = 1000L, out = "results/depth_per_dataset")); ds <- O$ds; B <- O$boot; T0 <- Sys.time()
say <- gl_say(file.path(O$out, sprintf("boot_%s.log", ds)))
CA <- readRDS(file.path(O$out, sprintf("cache_%s.rds", ds))); tf <- CA$tf; co <- CA$co; K <- co$K; G <- CA$G; depths <- CA$depths; nd <- length(depths); ops <- names(tf$V)
## ---- resamples (sz_boot.R) -----------------------------------------------------------------------------------------------------------------------------
PAIRS <- list(c("yeast", "kemmeren"), c("m3d", "ecomac"), c("k562", "hepg2")); p <- which(vapply(PAIRS, function(x) ds %in% x, NA)); partners <- PAIRS[[p]]
ST <- lapply(stats::setNames(partners, partners), function(d) readRDS(sprintf("results/battery_overlap/structure_%s.rds", d)))
stopifnot(identical(ST[[ds]]$genes, CA$genes), identical(ST[[ds]]$genes[ST[[ds]]$tf_ids], tf$names), identical(names(ST[[ds]]$groups), co$names), identical(as.integer(ST[[ds]]$ownpos), as.integer(tf$ownpos)),
          !anyDuplicated(tf$names), !anyDuplicated(co$names))
tf_sets <- function(S) { pos <- S$label == 1L; own <- S$tf_ids[S$ownpos]; partner <- ifelse(own == S$tf_pair_i, S$tf_pair_j, S$tf_pair_i)
  tg <- split(S$genes[partner[pos]], factor(S$ownpos[pos], levels = seq_len(S$n_tf))); stats::setNames(tg, S$genes[S$tf_ids]) }
co_sets <- function(S) lapply(S$groups, function(m) S$genes[m])
jac <- function(sets) { n <- length(sets); u <- unique(unlist(sets)); M <- sparseMatrix(i = rep(seq_len(n), lengths(sets)), j = match(unlist(sets), u), x = 1, dims = c(n, length(u))); M@x[] <- 1
  I <- as.matrix(tcrossprod(M)); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 0); diag(J) <- 1; J }
resamples <- function(setlist, own_names, axis) {
  U <- sort(unique(unlist(lapply(setlist, names))), method = "radix")
  sets <- lapply(U, function(nm) unique(unlist(lapply(setlist, function(s) s[[nm]])))); names(sets) <- U
  cl <- stats::cutree(stats::hclust(stats::as.dist(1 - jac(sets)), "average"), h = 0.75)
  k <- match(own_names, U); stopifnot(!anyNA(k))
  off <- if (length(setlist) == 1L) 10000L * match(ds, partners) else 0L
  seed <- function(type) 1000L + 100L * p + 10L * axis + type + off
  set.seed(seed(1L)); plain <- vapply(seq_len(B), function(b) tabulate(sample.int(length(U), replace = TRUE), length(U))[k], integer(length(k)))
  nc <- max(cl); set.seed(seed(2L)); clus <- vapply(seq_len(B), function(b) tabulate(sample.int(nc, replace = TRUE), nc)[cl[k]], integer(length(k)))
  list(plain = plain, cluster = clus) }
RTF <- resamples(lapply(ST, tf_sets), tf$names, 1L)
RCO <- resamples(if (p == 1L) list(co_sets(ST[[ds]])) else lapply(ST, co_sets), co$names, 2L)
## ---- gene halves (amendment 9) ---------------------------------------------------------------------------------------------------------------------------
UG <- sort(unique(unlist(lapply(ST, function(s) s$genes))), method = "radix"); gk <- match(CA$genes, UG); stopifnot(!anyNA(gk))
halves <- function(n, seed) { set.seed(seed); vapply(seq_len(n), function(b) sample.int(2L, length(UG), replace = TRUE), integer(length(UG))) }
HB <- halves(B, 3000L + p)[gk, , drop = FALSE]; NPT <- 200L; HP <- halves(NPT, 4000L + p)[gk, , drop = FALSE]
## ---- pair orders, gate -----------------------------------------------------------------------------------------------------------------------------------
ordmat <- function(V) do.call(cbind, lapply(ops, function(op) apply(V[[op]], 2, function(v) { o <- order(v, decreasing = TRUE, method = "radix"); s <- v[o]; o * ifelse(c(s[-1L] != s[-length(s)], TRUE), -1L, 1L) })))
OT <- ordmat(tf$V); OC <- ordmat(co$V); storage.mode(OT) <- "integer"; storage.mode(OC) <- "integer"
key <- expand.grid(t = depths, op = ops, stringsAsFactors = FALSE)
cur <- CA$curves[match(paste(key$op, key$t), paste(CA$curves$op, CA$curves$t)), ]
Mp <- co$Mp; Mg <- co$Mg; rowMaxs <- matrixStats::rowMaxs; pos_rows <- co$pos_rows; gi <- co$genes_in; ci <- co$i; cj <- co$j
w_co <- function(cnt) { ce <- c(cnt, 0L); ms <- rowMaxs(matrix(ce[Mp], nrow(Mp))); m <- numeric(G); m[gi] <- rowMaxs(matrix(ce[Mg], nrow(Mg))); w <- m[ci] * m[cj]; w[pos_rows] <- ms[co$sig_of_pos]; w }
w1t <- rep(1, length(tf$label)); w1c <- w_co(rep(1L, K))
rw <- { set.seed(7); as.numeric(stats::rpois(length(tf$label), 1)) }
r_wap <- wap(wap_prep(tf$V[[1]][, 3], tf$label), rw)
chk <- c(max(abs(w1c - 1)), max(abs(dp_wap(OT, tf$label, w1t) / cur$tf_gene - 1)), max(abs(dp_wap(OC, co$label, w1c) / cur$comembership - 1)), abs(dp_wap(OT[, 3, drop = FALSE], tf$label, rw) / r_wap - 1))
gl_wcsv(data.frame(dataset = ds, check = c("co-membership weights all one", "kernel vs point TF-to-gene", "kernel vs point co-membership", "kernel vs R weighted AP, random weights"), diff = chk, pass = chk <= 1e-9), file.path(O$out, sprintf("gate_boot_%s.csv", ds)))
if (!all(chk <= 1e-9)) { print(chk); say("BOOTSTRAP GATE FAILED"); quit(status = 1) }
say(sprintf("bootstrap gate passed, max diff %.3g", max(chk))); CA$tf$V <- NULL; CA$co$V <- NULL; tf$V <- NULL; co$V <- NULL; invisible(gc(verbose = FALSE))
## ---- eligibility cap (amendment 7) -----------------------------------------------------------------------------------------------------------------------
sk <- utils::read.csv(file.path(O$out, sprintf("sinks_%s.csv", ds))); su <- sk[sk$op == "unit", ]; cap <- c(unit = su$t[which.max(su$median_perplexity)], local = max(depths))
i9 <- match(9L, depths)
## cross-fit of one gene split h with block weights wt (TF) and wc (co-membership): per operator, chosen depth of each half and log Q ratio on the other half
crossfit <- function(h, wt, wc) {
  Q <- lapply(1:2, function(s) { a <- dp_wap(OT, tf$label, wt * (h[tf$i] == s & h[tf$j] == s)); b <- dp_wap(OC, co$label, wc * (h[ci] == s & h[cj] == s)); matrix(a * b, nd) })
  unlist(lapply(seq_along(ops), function(k) { q1 <- Q[[1]][, k]; q2 <- Q[[2]][, k]; el <- which(depths <= cap[[ops[k]]])
    one <- function(elig) { a <- elig[which.max(q1[elig])]; b <- elig[which.max(q2[elig])]
      if (!length(a) || !length(b)) return(c(gain = NA_real_, ta = NA_real_, tb = NA_real_))
      c(gain = (log(q2[a] / q2[i9]) + log(q1[b] / q1[i9])) / 2, ta = depths[a], tb = depths[b]) }
    c(one(el), uncapped = one(seq_len(nd))[["gain"]]) }))
}
one_rep <- function(b) {
  wt <- as.numeric(RTF$plain[tf$ownpos, b]); wc <- w_co(RCO$plain[, b])
  list(tf = dp_wap(OT, tf$label, wt), co = dp_wap(OC, co$label, wc), tf_cl = dp_wap(OT, tf$label, as.numeric(RTF$cluster[tf$ownpos, b])), co_cl = dp_wap(OC, co$label, w_co(RCO$cluster[, b])),
       cf = crossfit(HB[, b], wt, wc))
}
run <- function(n, f) { res <- parallel::mclapply(seq_len(n), f, mc.cores = O$cores, mc.preschedule = TRUE)
  bad <- vapply(res, function(z) inherits(z, "try-error") || is.null(z), NA); if (any(bad)) stop("worker failed: ", res[bad][[1]]); res }
R <- run(B, one_rep); say("replicates done")
PT <- run(NPT, function(b) crossfit(HP[, b], w1t, w1c)); say("point cross-fit done")
bind <- function(x, nm) do.call(cbind, lapply(x, `[[`, nm))
cfm <- function(M) { rownames(M) <- as.vector(outer(c("gain", "ta", "tb", "uncapped"), ops, function(a, o) paste(o, a, sep = "."))); M }
out <- list(ds = ds, key = key, depths = depths, cap = cap, B = B, plain = list(tf = bind(R, "tf"), co = bind(R, "co")), cluster = list(tf = bind(R, "tf_cl"), co = bind(R, "co_cl")),
            cf_boot = cfm(bind(R, "cf")), cf_point = cfm(do.call(cbind, PT)))
saveRDS(out, file.path(O$out, sprintf("boot_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
