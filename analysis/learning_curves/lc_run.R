#!/usr/bin/env Rscript
# Learning curves (docs/plans/learning_curves_plan.md). DESCRIPTIVE; spent truths; nothing selected; B. subtilis not touched.
# One dataset, one kind of subset (random | blocked | full), a list of sizes: the truth is loaded once (code of analysis/bridging_check/bc_run.R, unchanged), then for every
# (size, replicate) the profiles are drawn, and mutual information, CLR, attention and the five arms A1..A5 are recomputed from those profiles only (same functions as bc_run.R).
#   Rscript analysis/learning_curves/lc_run.R --ds yeast --kind random --sizes 50,72,104 [--reps 10] [--threads 8] [--tag a] [--out results/learning_curves]
# --kind full ignores --sizes and runs all profiles once (reproduction gate against the bridging check).
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R"); source("analysis/human_truths.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", kind = "random", sizes = "", reps = 10L, threads = 8L, tag = "", out = "results/learning_curves")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2", "yeast", "kemmeren"), O$kind %in% c("random", "blocked", "full"))
sub_dir <- file.path(O$out, "subsets"); dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); human <- ds %in% c("k562", "hepg2"); ecoli <- ds %in% c("m3d", "ecomac")
say <- gl_say(file.path(O$out, sprintf("run_%s_%s%s.log", ds, O$kind, if (nzchar(O$tag)) paste0("_", O$tag) else "")))
none <- stats::setNames(character(0), character(0))
## ---- truths: TF-to-gene (restricted universe) and pooled co-membership, exactly as bc_run.R (the truth-group structure used for the bootstrap there is not needed here) ----
if (ecoli) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC; genes <- D$genes
  rs <- pa_restrict(u, G); E <- list(i = u$i[rs], j = u$j[rs], label = u$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- u$tfs
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label))
} else if (human) {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes; TR <- pa_human_truths(ds, D, say); E <- TR$e; pl <- TR$pl
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label))
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes
  un <- v2e_universe("DREAM5_net4", genes); rs <- un$primary; E <- list(i = un$i[rs], j = un$j[rs], label = un$label[rs]); E$pidx <- pa_pidx(E$i, E$j); pl <- D$pooled$complexes_main
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label))
}
rm(D); invisible(gc(verbose = FALSE)); N <- ncol(X)
say(sprintf("%s: %d genes x %d profiles; TF-to-gene %d pairs (%d positive); co-membership %d pairs (%d positive); kind %s", ds, G, N, length(E$label), sum(E$label), length(pl$label), sum(pl$label), O$kind))
## ---- block labels (blocked subsets only) -----------------------------------------------------------------------------------------------------------
lab <- NULL
if (O$kind == "blocked") {
  if (ds == "m3d") { d0 <- "data/E_coli_v4_Build_6"; desc <- utils::read.delim(file.path(d0, "E_coli_v4_Build_6.experiment_descriptions"), stringsAsFactors = FALSE)
    exper <- sub("^.*experimenter:([^,]*).*$", "\\1", desc$description); exper[!grepl("experimenter:", desc$description)] <- NA
    lab <- tapply(exper, desc$experiment_name, function(v) v[!is.na(v)][1]); lab <- lab[colnames(X)]; lab[is.na(lab)] <- paste0("unknown_", which(is.na(lab))); lab <- unname(as.character(lab))
  } else if (ds == "ecomac") { smp <- utils::read.delim("data/ecomac/samples.tsv", check.names = FALSE, stringsAsFactors = FALSE); lab <- smp[["Author"]]; lab[!nzchar(lab)] <- "unknown_author"; stopifnot(length(lab) == N)
  } else if (ds == "yeast") { cf <- utils::read.delim("data/dream5/synapse/net4/net4_chip_features.tsv", check.names = FALSE, comment.char = "", stringsAsFactors = FALSE); lab <- paste0("exp", cf[[1]]); stopifnot(length(lab) == N)
  } else stop("no usable block metadata for ", ds)
  stopifnot(length(lab) == N, !anyNA(lab)); say(sprintf("blocks: %d (sizes %d to %d)", length(unique(lab)), min(table(lab)), max(table(lab))))
}
draw <- function(n, r) {
  seed <- 1000L * r + n; set.seed(seed)
  if (O$kind == "random") return(list(idx = sort(sample.int(N, n)), seed = seed, nb = NA_integer_))
  ul <- sort(unique(lab)); ord <- ul[sample.int(length(ul))]; idx <- integer(0); nb <- 0L
  for (b in ord) { m <- which(lab == b); nb <- nb + 1L
    if (length(idx) + length(m) <= n) idx <- c(idx, m) else idx <- c(idx, m[sample.int(length(m), n - length(idx))])
    if (length(idx) >= n) break }
  list(idx = sort(idx), seed = seed, nb = nb) }
## ---- the five arms on one matrix (same code as bc_run.R, reduced to A1..A5) ------------------------------------------------------------------------
symlog_vec <- function(Pt) {   # symmetrised-log read-out, the lines of su_run.R, unchanged (as bc_run.R)
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx); v }
arms <- function(Xs) {
  PTS <- list(); keep <- function(id, v) { v[!is.finite(v)] <- 0; PTS[[id]] <<- pt(v) }
  f <- gl_fit(Xs, O$threads); C <- f$clr_scores; f$release(); keep("A3", C[U$ut])
  Tm <- gt_topmat(C); diag(C) <- 0; Ploc <- gl_make_P(C, HCE$keff, HCE$cap); rm(C); invisible(gc(verbose = FALSE))
  gl_walk(Ploc, HCE$t, function(t, Pt) { keep("A4", wl_tca_vec(Pt, U)); keep("A5", symlog_vec(Pt)) }); rm(Ploc); invisible(gc(verbose = FALSE))
  Pg <- gt_make_P(Tm, 1); gl_walk(Pg, GTL$t_fixed, function(t, Pt) { Z <- gl_zmat(Pt); V <- pd_vecs(Z, U); rm(Z); keep("A1", V$no); keep("A2", V$yes); rm(V); invisible(gc(verbose = FALSE)) }); rm(Pg, Tm); invisible(gc(verbose = FALSE))
  PTS[c("A1", "A2", "A3", "A4", "A5")] }
## ---- grid -----------------------------------------------------------------------------------------------------------------------------------------
jobs <- if (O$kind == "full") data.frame(n = N, r = 0L) else { sz <- as.integer(strsplit(O$sizes, ",")[[1]]); stopifnot(length(sz) > 0, all(sz < N)); expand.grid(r = seq_len(O$reps), n = sz)[, c("n", "r")] }
for (k in seq_len(nrow(jobs))) { n <- jobs$n[k]; r <- jobs$r[k]; f_out <- file.path(sub_dir, sprintf("%s_%s_n%d_r%d.csv", ds, O$kind, n, r))
  if (file.exists(f_out)) { say(sprintf("skip n=%d r=%d (done)", n, r)); next }
  t1 <- Sys.time(); if (O$kind == "full") { idx <- seq_len(N); seed <- NA_integer_; nb <- NA_integer_ } else { d <- draw(n, r); idx <- d$idx; seed <- d$seed; nb <- d$nb }
  stopifnot(length(idx) == n, !anyDuplicated(idx), !anyDuplicated(colnames(X)[idx]), all(idx >= 1L, idx <= N))
  Xs <- X[, idx, drop = FALSE]; nconst <- sum(apply(Xs, 1, function(x) max(x) == min(x)))
  P <- arms(Xs); rm(Xs); secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
  S <- do.call(rbind, lapply(names(P), function(a) data.frame(dataset = ds, kind = O$kind, n = n, rep = r, seed = seed, n_distinct = length(unique(idx)), n_blocks = nb, n_const_genes = nconst, arm = a,
    tf_gene_aupr_over_base = P[[a]][1], comembership_aupr_over_base = P[[a]][2], Q = P[[a]][1] * P[[a]][2], secs = secs, peak_rss_gb = gl_vmhwm_gb(), stringsAsFactors = FALSE)))
  gl_wcsv(S, f_out); say(sprintf("n=%d r=%d seed=%s: Q %s (%.0f s, peak RSS %.1f GB, const genes %d)", n, r, format(seed), paste(sprintf("%s %.3f", S$arm, S$Q), collapse = ", "), secs, gl_vmhwm_gb(), nconst)) }
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
