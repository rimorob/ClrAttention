# Held-out test, shared code (docs/plans/heldout_plan_DRAFT.md). Source from the repository root:  source("analysis/heldout/ho_lib.R")
# Truth structure, the six methods, the score Q, the bootstrap over regulators and the half-samples of profiles. No organism-specific file is read here.
# The four held-out organisms can be scored only after the second freeze (ho_require_freeze); everything here is also run on the development
# dataset M3D and on made-up data (analysis/heldout/tests/).
suppressPackageStartupMessages({ library(clr); library(Matrix); library(Rcpp) })
HO <- list(seed = 20270101L, boot = 1000L, halves = 20L, jaccard = 0.25, min_group = 5L, max_group = 500L, steps = 9L, partners = 10, cap = 50L,
           freeze_file = "docs/plans/heldout_freeze_2.md")
HO_ORGS <- c("mtb", "paer", "athal", "bsub")        # the four held-out organisms: scoring refuses without the second freeze
HO_METHODS <- c("unit_width", "local_width", "clr_2007", "legacy_unit", "legacy_local", "stouffer_signed")
HO_LABEL <- c(unit_width = "Unit width", local_width = "Local width", clr_2007 = "CLR 2007", legacy_unit = "Unit width, legacy", legacy_local = "Local width, legacy",
              stouffer_signed = "Stouffer CLR, signed")
HO_DEV_ID <- c(unit_width = "unit_all", local_width = "local_all", clr_2007 = "clr_euclidean", legacy_unit = "legacy_unit_clipped",
               legacy_local = "legacy_local_registered", stouffer_signed = "clr_stouffer_signed")   # arm names of results/method_refresh/scores_*.csv
HO_HERE <- local({ a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); d <- if (length(a)) dirname(a[1]) else "analysis/heldout"
  if (!file.exists(file.path(d, "ho_kernels.cpp"))) d <- "analysis/heldout"; d })
Rcpp::sourceCpp(file.path(HO_HERE, "ho_kernels.cpp"))

ho_say <- function(log = NULL) function(...) { m <- paste0(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...); cat(m, "\n", sep = ""); if (!is.null(log)) cat(m, "\n", sep = "", file = log, append = TRUE) }
ho_vmhwm_gb <- function() { l <- grep("^VmHWM", readLines("/proc/self/status"), value = TRUE); as.numeric(gsub("[^0-9]", "", l)) / 1024^2 }
ho_args <- function(args, defaults) { o <- defaults; k <- 1L
  while (k <= length(args)) { nm <- sub("^--", "", args[k]); if (!nm %in% names(defaults)) stop("unknown option --", nm)
    o[[nm]] <- if (is.integer(defaults[[nm]])) as.integer(args[k + 1L]) else if (is.numeric(defaults[[nm]])) as.numeric(args[k + 1L]) else args[k + 1L]; k <- k + 2L }
  o }
ho_sha256 <- function(f) unname(tools::sha256sum(f))

## ---- the guard and the frozen state (second freeze, manifest of hashes, clean code): ho_frozen.R ------------------------------------------------------------------
source(file.path(HO_HERE, "ho_frozen.R"))

## ---- clusters of regulators from the truth alone (rule of analysis/battery_overlap/bo_overlap.R; target sets as in sz_boot.R tf_sets) -------------------------------
ho_jaccard <- function(sets, n) { k <- length(sets); M <- sparseMatrix(i = rep(seq_len(k), lengths(sets)), j = unlist(sets), x = 1, dims = c(k, n)); M@x[] <- 1
  I <- as.matrix(tcrossprod(M)); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 0); diag(J) <- 1; J }
# edges: data.frame(ri, ti) of gene indices (regulator, target), already restricted to the genes and without self edges. Target set of a regulator = its own targets, leaving out targets that are
# regulators of lower gene index (a pair of two regulators belongs to the lower-indexed one): the convention of analysis/heldout_counts/hc_counts.R, which reproduces the counts of
# docs/plans/heldout_cluster_counts.md and arabidopsis_truth_rule.md (178, 95, 132). convention = "owned_pairs" also counts the reverse edge of a regulator pair (analysis/signed_z/sz_boot.R tf_sets);
# it gives 178, 97 and 134 for the same three truths and is reported beside the main count. Returns data.frame(regulator_idx, cluster) and the cluster counts at the three cut levels.
ho_clusters <- function(edges, G, thr = HO$jaccard, convention = c("lower_index_targets", "owned_pairs")) {
  convention <- match.arg(convention); edges <- unique(edges[, c("ri", "ti")]); regs <- sort(unique(edges$ri)); isreg <- logical(G); isreg[regs] <- TRUE
  if (convention == "lower_index_targets") { keep <- !(isreg[edges$ti] & edges$ti < edges$ri); sets <- lapply(split(edges$ti[keep], factor(edges$ri[keep], levels = regs)), sort)
  } else { both <- isreg[edges$ti]; low <- both & edges$ti < edges$ri; own <- ifelse(low, edges$ti, edges$ri); par <- ifelse(low, edges$ri, edges$ti)
    k <- unique(data.frame(own = own, par = par)); sets <- lapply(split(k$par, factor(k$own, levels = regs)), sort) }
  if (length(regs) < 2L) return(list(table = data.frame(regulator_idx = regs, cluster = seq_along(regs)), counts = c(primary = length(regs), loose = length(regs), strict = length(regs))))
  J <- ho_jaccard(sets, G); h <- stats::hclust(stats::as.dist(1 - J), "average"); h$height <- cummax(h$height)   # heights of average linkage can invert by rounding; cutree needs them sorted
  cut <- function(t) stats::cutree(h, h = 1 - t)
  cl <- cut(thr); list(table = data.frame(regulator_idx = regs, cluster = as.integer(cl)), counts = c(primary = max(cl), loose = max(cut(0.10)), strict = max(cut(0.50))))
}

## ---- one truth: regulator-to-gene pairs, co-membership groups, same-operon pairs ---------------------------------------------------------------------
# edges: data.frame(regulator, target) of gene names; genes: the genes of the expression matrix in row order; groups: optional named list of member gene names (when the
# groups are not the target sets of the regulators); operon: optional named character vector gene -> operon id (NA or missing = no operon known).
# Rules (plan section 4): regulators must be measured genes with at least one measured target (self dropped); known genes = regulators and their targets; TF pairs = known
# regulators x known genes, unordered, a pair of two regulators once; co-membership groups = target sets of 5 to 500 genes; co-membership pairs = pairs of genes in at least one
# group, same-operon pairs removed.
ho_truth <- function(name, edges, genes, groups = NULL, operon = NULL, min_group = HO$min_group, max_group = HO$max_group) {
  G <- length(genes); stopifnot(!anyDuplicated(genes), all(c("regulator", "target") %in% names(edges)))
  ri <- match(edges$regulator, genes); ti <- match(edges$target, genes); n_reg_unmeasured <- length(unique(edges$regulator[is.na(ri)]))
  keep <- !is.na(ri) & !is.na(ti) & ri != ti; e <- unique(data.frame(ri = ri[keep], ti = ti[keep]))
  if (!nrow(e)) stop("truth '", name, "': no regulator-to-gene pair among the measured genes")
  regs <- sort(unique(e$ri)); known <- sort(unique(c(regs, e$ti))); isreg <- logical(G); isreg[regs] <- TRUE
  tg <- split(e$ti, factor(e$ri, levels = regs)); names(tg) <- genes[regs]
  op <- if (is.null(operon)) NULL else { o <- unname(operon[genes]); o[!nzchar(o)] <- NA; o }
  ## TF-to-gene pairs
  cand <- lapply(regs, function(r) { g <- known[known != r]; g[!(isreg[g] & g < r)] })
  pi <- rep(regs, lengths(cand)); pj <- unlist(cand, use.names = FALSE); lo <- pmin(pi, pj); hi <- pmax(pi, pj)
  key <- as.numeric(lo) * (G + 1) + hi; pos <- unique(as.numeric(pmin(e$ri, e$ti)) * (G + 1) + pmax(e$ri, e$ti)); lab <- as.integer(key %in% pos); rm(key, lo, hi)
  same_op <- if (is.null(op)) NULL else !is.na(op[pi]) & !is.na(op[pj]) & op[pi] == op[pj]
  tf <- list(i = pi, j = pj, label = lab, y = as.raw(lab), owner = pi, same_operon = same_op, n_pairs = length(pi), n_pos = sum(lab))
  ## groups
  if (is.null(groups)) { sz <- lengths(tg); ok <- sz >= min_group & sz <= max_group; members <- unname(tg[ok]); gname <- names(tg)[ok]; greg <- regs[ok]
  } else { members <- lapply(groups, function(m) sort(unique(match(m, genes[seq_len(G)]))))
    members <- lapply(members, function(m) m[!is.na(m)]); sz <- lengths(members); ok <- sz >= min_group & sz <= max_group
    gname <- names(groups)[ok]; members <- members[ok]; greg <- rep(NA_integer_, length(members)) }
  if (!length(members)) stop("truth '", name, "': no co-membership group of ", min_group, " to ", max_group, " genes")
  gin <- sort(unique(unlist(members))); m <- length(gin); pos_in <- match(unlist(members), gin); gid <- rep(seq_along(members) - 1L, lengths(members)); o <- order(pos_in, gid)
  gstart <- c(0L, cumsum(tabulate(pos_in, m))); gmem <- gid[o]
  npair <- as.numeric(m) * (m - 1) / 2; mask <- as.raw(rep(1L, npair)); n_same <- 0
  if (!is.null(op)) { og <- op[gin]; sp <- split(seq_len(m)[!is.na(og)], og[!is.na(og)]); sp <- sp[lengths(sp) >= 2L]
    idx <- unlist(lapply(sp, function(a) { a <- sort(a); cm <- utils::combn(a, 2); (as.numeric(cm[2, ]) - 1) * (cm[2, ] - 2) / 2 + cm[1, ] }), use.names = FALSE)
    if (length(idx)) { mask[idx] <- as.raw(0L); n_same <- length(idx) } }
  labels <- co_labels(gstart, gmem); n_pos_co <- sum(labels == as.raw(1L) & mask == as.raw(1L))
  co <- list(gin = gin, m = m, gstart = gstart, gmem = gmem, group_names = gname, group_reg = greg, group_size = lengths(members), mask = mask, y = labels,
             n_pairs = npair - n_same, n_pos = n_pos_co, n_same_operon_removed = n_same, n_groups = length(members))
  structure(list(name = name, G = G, regs = regs, reg_names = genes[regs], known = known, n_known = length(known), edges = e, tf = tf, co = co,
                 n_regulators_unmeasured = n_reg_unmeasured, n_same_operon_tf_pairs = if (is.null(same_op)) NA_integer_ else sum(same_op)), class = "ho_truth")
}
# label-only counts of one truth (regulators, groups, base rate, clusters)
ho_counts <- function(T, clusters = NULL) {
  cl <- if (is.null(clusters)) ho_clusters(T$edges, T$G) else clusters
  data.frame(truth = T$name, regulators = length(T$regs), known_genes = T$n_known, positive_pairs = T$tf$n_pos, universe_pairs = T$tf$n_pairs, base_rate = T$tf$n_pos / T$tf$n_pairs,
             regulator_clusters = cl$counts[["primary"]], clusters_J0.10 = cl$counts[["loose"]], clusters_J0.50 = cl$counts[["strict"]],
             groups_5_500 = T$co$n_groups, genes_in_groups = T$co$m, comembership_positive_pairs = T$co$n_pos, comembership_pairs = T$co$n_pairs,
             same_operon_tf_pairs = T$n_same_operon_tf_pairs, same_operon_comembership_pairs_removed = T$co$n_same_operon_removed, regulators_not_in_expression = T$n_regulators_unmeasured)
}

## ---- the common structure of one organism --------------------------------------------------------------------------------------------------------------
# X: genes x profiles; profiles: data.frame(id, group = study, condition); truths: named list of ho_truth; truthsets: named list(name = list(truths = keys, drop_operon_tf = FALSE));
# the first truthset is the main analysis. For every truthset the clusters are computed from the union of the edges of its truths (truth alone).
ho_common <- function(org, X, profiles, truths, truthsets, hashes = NULL, notes = character(0), same_operon_pairs = NULL, inclusion_flags = NULL) {
  stopifnot(identical(rownames(X), NULL) == FALSE, ncol(X) == nrow(profiles), all(vapply(truths, inherits, NA, "ho_truth")))
  for (ts in names(truthsets)) { keys <- truthsets[[ts]]$truths; stopifnot(all(keys %in% names(truths)))
    e <- do.call(rbind, lapply(truths[keys], function(t) t$edges)); cl <- ho_clusters(e, nrow(X)); truthsets[[ts]]$clusters <- cl$table; truthsets[[ts]]$cluster_counts <- cl$counts
    if (is.null(truthsets[[ts]]$drop_operon_tf)) truthsets[[ts]]$drop_operon_tf <- FALSE }
  structure(list(org = org, genes = rownames(X), X = X, profiles = profiles, truths = truths, truthsets = truthsets, hashes = hashes, notes = notes,
                 same_operon_pairs = same_operon_pairs, inclusion_flags = inclusion_flags), class = "ho_common")
}
ho_units <- function(H) { u <- list(); for (ts in names(H$truthsets)) for (k in H$truthsets[[ts]]$truths) u[[length(u) + 1L]] <- list(ts = ts, key = k, id = paste(ts, k, sep = "|")); u }
# inclusion conditions (plan section 4, item 6) on labels and counts only: the main truthset, truths combined by uniting their targets
ho_inclusion <- function(H, ts = names(H$truthsets)[1], n_profiles = ncol(H$X)) {
  keys <- H$truthsets[[ts]]$truths; e <- do.call(rbind, lapply(H$truths[keys], function(t) t$edges))
  genes <- H$genes; T <- ho_truth(paste(ts, "(truths combined)"), data.frame(regulator = genes[e$ri], target = genes[e$ti]), genes)
  ho_inclusion_row(T, ho_clusters(T$edges, T$G), n_profiles, H$inclusion_flags) }
# Inclusion (plan section 4, item 6). The two flags are decided outside the code, from the truth's and the expression's sources (no_overlap: no expression sample comes from the
# experiments that produced the truth; not_inferred: the truth was not inferred from co-variation of expression). NA counts as failed. B. subtilis (flags$item7 = TRUE): plan section 4 item 7
# replaces both conditions; the counts and the Nicolas share decide.
ho_inclusion_row <- function(T, cl, n_profiles, flags = NULL) {
  r <- ho_counts(T, cl); item7 <- isTRUE(flags$item7); f1 <- if (is.null(flags$no_overlap)) NA else flags$no_overlap; f2 <- if (is.null(flags$not_inferred)) NA else flags$not_inferred
  v <- data.frame(profiles = n_profiles, ok_profiles = n_profiles >= 100L, ok_clusters = r$regulator_clusters >= 50L, ok_groups = r$groups_5_500 >= 20L, ok_base_rate = r$base_rate <= 0.10,
    no_expression_from_truth_experiments = f1, truth_not_inferred_from_covariation = f2,
    flag_rule = if (item7) "plan section 4 item 7 replaces both flags (B. subtilis)" else "both flags must be TRUE; unverified (NA) counts as failed")
  v$passes <- all(unlist(v[c("ok_profiles", "ok_clusters", "ok_groups", "ok_base_rate")])) && (item7 || (isTRUE(f1) && isTRUE(f2)))
  cbind(r, v) }

## ---- the six methods ----------------------------------------------------------------------------------------------------------------------------------
ho_mi <- function(X, threads) {   # constant genes (possible in a half-sample) get mutual information 0 with every gene; bspline_mi refuses them
  rng <- apply(X, 1L, function(x) max(x) - min(x)); ok <- rng > 0; G <- nrow(X)
  if (all(ok)) return(list(M = clr::bspline_mi(X, bins = "hg", spline_order = 3, threads = threads, transform = "none"), n_constant = 0L))
  M <- matrix(0, G, G, dimnames = list(rownames(X), rownames(X))); M[ok, ok] <- clr::bspline_mi(X[ok, , drop = FALSE], bins = "hg", spline_order = 3, threads = threads, transform = "none")
  list(M = M, n_constant = sum(!ok)) }
# legacy (2007-era attention) read-outs: clipped first score, top 50 partners with positive score, 9 lazy steps, clipped symmetrised read-out. Attention width 1 (unit) or 10 effective partners.
ho_lazy_walk <- function(A, steps = HO$steps) {
  G <- nrow(A); rs <- rowSums(A); none <- which(!(rs > 0)); nz <- rs > 0; A[nz, ] <- A[nz, ] / rs[nz]; if (length(none)) A[cbind(none, none)] <- 1
  P <- Matrix::Diagonal(G, 0.5) + 0.5 * Matrix::Matrix(A, sparse = TRUE); rm(A); invisible(gc(verbose = FALSE))
  Pt <- as.matrix(P); for (s in seq_len(steps - 1L)) Pt <- as.matrix(Pt %*% P); Pt }
ho_clipped_readout <- function(Pt) {
  box <- new.env(parent = emptyenv()); box$M <- Pt; rm(Pt); clr:::.fm_row_z(box, log_it = TRUE); Z <- box$M; box$M <- NULL; Z[Z < 0] <- 0; box$M <- Z; rm(Z)
  clr:::.fm_symmetrise(box); out <- box$M; box$M <- NULL; out }
ho_legacy_unit <- function(C, cap = HO$cap) {
  G <- nrow(C); A <- matrix(0, G, G)
  for (g in seq_len(G)) { r <- C[g, ]; r[g] <- -Inf; o <- order(r, decreasing = TRUE)[seq_len(min(cap, G - 1L))]; o <- o[r[o] > 0]
    if (length(o)) { w <- exp((r[o] - max(r[o])) / 1); A[g, o] <- w / max(sum(w), 1e-300) } }
  ho_clipped_readout(ho_lazy_walk(A)) }
ho_legacy_local <- function(C) ho_clipped_readout(ho_lazy_walk(clr:::.softmax_rows(C, keff = HO$partners, cap = as.integer(HO$cap), positive = TRUE)))
# fn(id, S) is called with each method's symmetric G x G score matrix, one at a time (the previous one is released first)
ho_methods <- function(X, threads, fn, say = function(...) NULL) {
  mi <- ho_mi(X, threads); M <- mi$M; say(sprintf("mutual information done (%d constant genes), peak RSS %.1f GB", mi$n_constant, ho_vmhwm_gb()))
  S <- clr::clr_calibrate(M, combine = "euclidean"); fn("clr_2007", S); rm(S); invisible(gc(verbose = FALSE))
  S <- clr::clr_calibrate(M, combine = "stouffer"); fn("stouffer_signed", S)
  R <- clr::attention_unit_width(S); fn("unit_width", R); rm(R); invisible(gc(verbose = FALSE)); say(sprintf("unit width done, peak RSS %.1f GB", ho_vmhwm_gb()))
  R <- clr::attention_local_width(S, partners = HO$partners); fn("local_width", R); rm(R, S); invisible(gc(verbose = FALSE)); say(sprintf("local width done, peak RSS %.1f GB", ho_vmhwm_gb()))
  C <- clr::clr_calibrate(M, combine = "stouffer", clip = TRUE); rm(M); invisible(gc(verbose = FALSE))
  R <- ho_legacy_unit(C); fn("legacy_unit", R); rm(R); invisible(gc(verbose = FALSE))
  R <- ho_legacy_local(C); fn("legacy_local", R); rm(R, C); invisible(gc(verbose = FALSE)); say(sprintf("legacy versions done, peak RSS %.1f GB", ho_vmhwm_gb()))
  invisible(mi$n_constant) }

## ---- average precision over the random baseline ------------------------------------------------------------------------------------------------------
ho_prep <- function(v) { if (!all(is.finite(v))) stop("non-finite score among the scored pairs (", sum(!is.finite(v)), " of ", length(v), "); scores are not set to 0 silently", call. = FALSE); o <- order(v, decreasing = TRUE, method = "radix"); s <- v[o]; last <- as.raw(c(s[-1L] != s[-length(s)], TRUE)); list(o = o, last = last) }
# Callback for ho_methods: for every truth and method, the average precision over the random baseline on the TF-to-gene axis (tf), with same-operon pairs dropped (tf_drop, only where
# an operon table exists) and on the co-membership axis (co). keep_prep = TRUE also keeps the rankings, which the bootstrap needs.
ho_collector <- function(H, keep_prep) {
  keys <- unique(unlist(lapply(H$truthsets, `[[`, "truths"))); PR <- new.env(); AP <- new.env()
  fn <- function(id, S) { for (k in keys) { T <- H$truths[[k]]
      ptf <- ho_prep(S[cbind(T$tf$i, T$tf$j)]); pco <- ho_prep(ut_pack(S, T$co$gin))
      a <- c(tf = wap_cpp(ptf$o, ptf$last, T$tf$y, rep(1, T$tf$n_pairs)), co = wap_cpp(pco$o, pco$last, T$co$y, as.numeric(T$co$mask)),
             tf_drop = if (!is.null(T$tf$same_operon)) wap_cpp(ptf$o, ptf$last, T$tf$y, as.numeric(!T$tf$same_operon)) else NA_real_)
      assign(paste(k, id, sep = "/"), a, AP); if (keep_prep) assign(paste(k, id, sep = "/"), list(tf = ptf, co = pco), PR)
      rm(ptf, pco); invisible(gc(verbose = FALSE)) } }
  list(fn = fn, prep = PR, points = AP) }
# point table: one row per truthset, truth and method
ho_point_table <- function(H, AP) { rows <- list()
  for (ts in names(H$truthsets)) for (k in H$truthsets[[ts]]$truths) for (id in HO_METHODS) { a <- get(paste(k, id, sep = "/"), AP); tf <- if (isTRUE(H$truthsets[[ts]]$drop_operon_tf)) a[["tf_drop"]] else a[["tf"]]
    rows[[length(rows) + 1L]] <- data.frame(truthset = ts, truth = k, method = id, tf_ratio = tf, co_ratio = a[["co"]], Q = tf * a[["co"]]) }
  do.call(rbind, rows) }

## ---- bootstrap over regulators: one draw drives both factors; clusters of regulators resampled together (cluster) or regulators one by one (plain) ------------------------------
# cnt: number of times each regulator of the truthset is drawn. TF pairs take the count of their owner; the group of a regulator takes that regulator's count (groups with no regulator
# gene, possible only for the development truth, keep weight 1); other pairs as in sz_boot.R (co_weights).
ho_boot_counts <- function(cl, B, seed, type) {
  set.seed(seed); nr <- nrow(cl)
  if (type == "plain") vapply(seq_len(B), function(b) tabulate(sample.int(nr, replace = TRUE), nr), integer(nr))
  else { nc <- max(cl$cluster); vapply(seq_len(B), function(b) tabulate(sample.int(nc, replace = TRUE), nc)[cl$cluster], integer(nr)) } }
ho_boot_one <- function(H, ts, PR, cnt_gene) {
  out <- list()
  for (k in H$truthsets[[ts]]$truths) { T <- H$truths[[k]]; drop <- isTRUE(H$truthsets[[ts]]$drop_operon_tf)
    wtf <- cnt_gene[T$tf$owner]; if (drop) wtf <- wtf * !T$tf$same_operon
    gc_ <- cnt_gene[T$co$group_reg]; gc_[is.na(T$co$group_reg)] <- 1; wco <- co_weights(T$co$gstart, T$co$gmem, gc_, T$co$mask)
    for (id in HO_METHODS) { p <- get(paste(k, id, sep = "/"), PR)
      out[[length(out) + 1L]] <- c(wap_cpp(p$tf$o, p$tf$last, T$tf$y, wtf), wap_cpp(p$co$o, p$co$last, T$co$y, wco)) } }
  unlist(out) }
ho_bootstrap <- function(H, ts, PR, B, cores, seed, say = function(...) NULL, AP = NULL) {
  cl <- H$truthsets[[ts]]$clusters; G <- length(H$genes); units <- H$truthsets[[ts]]$truths; res <- list()
  if (!is.null(AP)) {   # gate (as sz_boot.R): every regulator drawn once gives back the point scores
    g <- ho_boot_one(H, ts, PR, rep(1, G)); ex <- unlist(lapply(units, function(k) unlist(lapply(HO_METHODS, function(id) { a <- get(paste(k, id, sep = "/"), AP); c(if (isTRUE(H$truthsets[[ts]]$drop_operon_tf)) a[["tf_drop"]] else a[["tf"]], a[["co"]]) }))))
    d <- max(abs(g / ex - 1)); if (!is.finite(d) || d > 1e-9) stop("bootstrap gate failed for truthset ", ts, ": weights of one reproduce the point scores only to ", d); say(sprintf("bootstrap gate passed for truthset %s (max relative difference %.2g)", ts, d)) }
  for (type in c("plain", "cluster")) {
    CNT <- ho_boot_counts(cl, B, seed + if (type == "plain") 1L else 2L, type); chunks <- split(seq_len(B), rep(seq_len(max(1L, min(cores, B))), length.out = B))
    f <- function(bs) vapply(bs, function(b) { cg <- numeric(G); cg[cl$regulator_idx] <- CNT[, b]; ho_boot_one(H, ts, PR, cg) }, numeric(2L * length(units) * length(HO_METHODS)))
    r <- if (cores > 1L) parallel::mclapply(chunks, f, mc.cores = cores, mc.preschedule = TRUE) else lapply(chunks, f)
    bad <- vapply(r, function(z) inherits(z, "try-error") || is.null(z) || !is.matrix(z), NA); if (any(bad)) stop("bootstrap worker failed: ", paste(unlist(r[bad][1]), collapse = " "))
    R <- matrix(NA_real_, 2L * length(units) * length(HO_METHODS), B); for (k in seq_along(chunks)) R[, chunks[[k]]] <- r[[k]]
    nm <- length(HO_METHODS); arr <- array(R, c(2L, nm, length(units), B)); lab <- expand.grid(method = HO_METHODS, truth = units, rep = seq_len(B), stringsAsFactors = FALSE)
    res[[type]] <- data.frame(truthset = ts, truth = lab$truth, type = type, rep = lab$rep, method = lab$method, tf_ratio = as.vector(arr[1L, , , ]), co_ratio = as.vector(arr[2L, , , ]), stringsAsFactors = FALSE)
    say(sprintf("bootstrap %s, truthset %s: %d replicates done, peak RSS %.1f GB", type, ts, B, ho_vmhwm_gb())) }
  out <- do.call(rbind, res); rownames(out) <- NULL; out }

## ---- half-samples of profiles: whole studies (or conditions) where the records give them ---------------------------------------------------------------
ho_half_sets <- function(profiles, n, seed) {
  set.seed(seed); N <- nrow(profiles); g <- if (is.null(profiles$group)) NULL else as.character(profiles$group); by <- !is.null(g) && !all(is.na(g)) && length(unique(g[!is.na(g)])) >= 4L
  hs <- lapply(seq_len(n), function(h) { if (!by) return(sort(sample.int(N, floor(N / 2))))
    gg <- ifelse(is.na(g), paste0("single_", seq_len(N)), g); u <- unique(gg); u <- u[sample.int(length(u))]; sz <- as.integer(table(gg)[u]); cs <- cumsum(sz)
    k <- which.min(abs(cs - N / 2)); sort(which(gg %in% u[seq_len(max(1L, k))])) })
  f <- lengths(hs) / N; if (any(f < 0.35 | f > 0.65)) stop("a half-sample holds ", sprintf("%.0f%%", 100 * f[which.max(abs(f - 0.5))]), " of the profiles (outside 35% to 65%): the studies are too unequal for whole-study halves", call. = FALSE)
  hs }
ho_half_one <- function(H, idx, h, nh, threads, say = function(...) NULL) {
  t0 <- Sys.time(); cl <- ho_collector(H, FALSE); nconst <- ho_methods(H$X[, idx, drop = FALSE], threads, cl$fn); pt <- ho_point_table(H, cl$points); pt$half <- h; pt$n_profiles <- length(idx); pt$n_constant_genes <- nconst
  say(sprintf("half-sample %d of %d: %d profiles, %.0f s, peak RSS %.1f GB", h, nh, length(idx), as.numeric(difftime(Sys.time(), t0, units = "secs")), ho_vmhwm_gb())); pt }
ho_halves <- function(H, idx_sets, threads, say = function(...) NULL) do.call(rbind, lapply(seq_along(idx_sets), function(h) ho_half_one(H, idx_sets[[h]], h, length(idx_sets), threads, say)))

## ---- scoring of one organism: files written per organism, completion checked by presence, row counts and finiteness only -------------------------------------------------
ho_expected_rows <- function(H, B, nh) { nu <- length(ho_units(H)); nts <- length(H$truthsets)
  c(point.csv = nu * length(HO_METHODS), boot.csv.gz = nu * length(HO_METHODS) * B * 2L, halves.csv = nu * length(HO_METHODS) * nh, structure.csv = nts, inputs.csv = nrow(H$profiles)) }
ho_count_lines <- function(f) { con <- if (grepl("\\.gz$", f)) gzfile(f, "r") else file(f, "r"); on.exit(close(con)); n <- 0L
  repeat { x <- readLines(con, n = 100000L); if (!length(x)) break; n <- n + length(x) }; n - 1L }
# every tf_ratio and co_ratio finite and above 0 (yes or no only; no value is ever reported)
ho_ratios_ok <- function(df) is.data.frame(df) && all(c("tf_ratio", "co_ratio") %in% names(df)) && nrow(df) > 0L && all(is.finite(df$tf_ratio)) && all(is.finite(df$co_ratio)) && all(df$tf_ratio > 0) && all(df$co_ratio > 0)
ho_assert_ratios <- function(df, what) if (!ho_ratios_ok(df)) stop(what, ": a tf_ratio or co_ratio is missing, non-finite or not above 0; not finishing", call. = FALSE)
ho_check_complete <- function(dir) {
  e <- file.path(dir, "expected_rows.tsv"); if (!file.exists(e)) return(list(complete = FALSE, why = "expected_rows.tsv missing"))
  ex <- utils::read.delim(e, stringsAsFactors = FALSE); if (!file.exists(file.path(dir, "DONE"))) return(list(complete = FALSE, why = "DONE missing"))
  got <- vapply(ex$file, function(f) if (file.exists(file.path(dir, f))) ho_count_lines(file.path(dir, f)) else NA_integer_, 0L); ok <- !is.na(got) & got == ex$rows
  if (!all(ok)) return(list(complete = FALSE, why = paste0(ex$file[!ok], " (", got[!ok], " of ", ex$rows[!ok], " rows)", collapse = "; "), files = data.frame(ex, found = got)))
  bad <- character(0)
  for (f in c("point.csv", "boot.csv.gz", "halves.csv")) { d <- tryCatch(utils::read.csv(if (grepl("\\.gz$", f)) gzfile(file.path(dir, f)) else file.path(dir, f)), error = function(z) NULL); if (!ho_ratios_ok(d)) bad <- c(bad, f) }
  if (length(bad)) return(list(complete = FALSE, why = paste0("missing, non-finite or non-positive ratio in ", paste(bad, collapse = ", ")), files = data.frame(ex, found = got)))
  list(complete = TRUE, why = "", files = data.frame(ex, found = got)) }

## checkpoints: the point scores with the bootstrap, and each half-sample, are saved under a fingerprint of the run; a resumed run accepts only an identical fingerprint
# Held-out organisms: the scoring hash of the committed manifest stands for code, data and installed package (so an unrelated commit, or a repair of the reading code, does not block a resume);
# development and made-up organisms: the hashes of the code files and of the installed package. No commit enters either.
ho_fingerprint <- function(H, boot, halves, seed, boot_truthsets, scoring_sha = NULL, expr_variant = "none", root = ".") ho_sha256_str(c(H$org, expr_variant, if (is.null(scoring_sha)) ho_code_hash(root) else scoring_sha, if (!is.null(H$hashes)) sort(paste(H$hashes$file, H$hashes$sha256)), seed, boot, halves, HO$steps, HO$partners, HO$cap, HO$jaccard, names(H$truthsets), boot_truthsets, H$config_sha256))
ho_ck_write <- function(obj, file, fp) { tmp <- paste0(file, ".tmp"); saveRDS(list(fp = fp, obj = obj), tmp); if (!file.rename(tmp, file)) stop("could not write checkpoint ", basename(file)) }
ho_ck_read <- function(file, fp) { x <- readRDS(file); if (!identical(x$fp, fp)) stop("checkpoint ", basename(file), " was written under a different fingerprint (organism, code, data, seed, boot or halves differ); not resuming", call. = FALSE); x$obj }
ho_score_org <- function(H, out, threads = 8L, boot = HO$boot, halves = HO$halves, cores = 8L, seed = HO$seed, say = ho_say(), boot_truthsets = names(H$truthsets), expr_variant = "none") {
  held <- H$org %in% HO_ORGS; st <- NULL
  if (held) { st <- ho_require_frozen_state(H$org); ho_check_frozen_settings(boot, halves, seed) }
  if (file.exists(file.path(out, "DONE"))) stop("REFUSED: ", file.path(out, "DONE"), " exists: a finished organism cannot be scored again", call. = FALSE)
  dir.create(out, recursive = TRUE, showWarnings = FALSE); ck <- file.path(out, "checkpoints"); dir.create(ck, showWarnings = FALSE); unlink(list.files(ck, pattern = "\\.tmp$", full.names = TRUE))
  fp <- ho_fingerprint(H, boot, halves, seed, boot_truthsets, if (held) st$scoring_sha256, expr_variant); tag <- substr(fp, 1, 16); have <- list.files(ck)
  if (length(have) && any(!grepl(paste0("_", tag, "\\.rds$"), have))) stop("REFUSED: ", ck, " holds checkpoints of a different run (fingerprint differs: organism, code, data, seed, boot or halves); not resuming and not overwriting", call. = FALSE)
  resumed <- length(have) > 0L; unlink(file.path(out, c("point.csv", "boot.csv.gz", "halves.csv", "structure.csv", "inputs.csv", "run_info.csv", "sources.csv")))
  ex <- ho_expected_rows(H, boot, halves); utils::write.table(data.frame(file = names(ex), rows = as.integer(ex)), file.path(out, "expected_rows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  t0 <- Sys.time(); say(sprintf("%s: %d genes, %d profiles, %d truthsets; threads %d, cores %d%s", H$org, nrow(H$X), ncol(H$X), length(H$truthsets), threads, cores, if (resumed) sprintf("; resuming from %d checkpoint file(s)", length(have)) else ""))
  inc <- do.call(rbind, lapply(names(H$truthsets), function(ts) cbind(truthset = ts, ho_inclusion(H, ts)))); utils::write.csv(inc, file.path(out, "structure.csv"), row.names = FALSE)
  utils::write.csv(data.frame(profile = H$profiles$id, group = H$profiles$group, condition = H$profiles$condition), file.path(out, "inputs.csv"), row.names = FALSE)
  f1 <- file.path(ck, paste0("pointboot_", tag, ".rds"))
  if (file.exists(f1)) { say("point scores and bootstrap: read from checkpoint"); r1 <- ho_ck_read(f1, fp); pt <- r1$pt; bt <- r1$bt; nconst <- r1$nconst; sec_pb <- r1$seconds; sec_boot <- r1$seconds_boot
  } else { col <- ho_collector(H, TRUE); nconst <- ho_methods(H$X, threads, col$fn, say); pt <- ho_point_table(H, col$points)
    say(sprintf("point scores done, %.0f s, peak RSS %.1f GB", as.numeric(difftime(Sys.time(), t0, units = "secs")), ho_vmhwm_gb()))
    tb <- Sys.time(); bt <- do.call(rbind, lapply(boot_truthsets, function(ts) ho_bootstrap(H, ts, col$prep, boot, cores, seed + 1000L * match(ts, names(H$truthsets)), say, col$points))); rm(col); invisible(gc(verbose = FALSE))
    sec_boot <- as.numeric(difftime(Sys.time(), tb, units = "secs")); sec_pb <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    ho_assert_ratios(pt, "point scores"); ho_assert_ratios(bt, "bootstrap"); ho_ck_write(list(pt = pt, bt = bt, nconst = nconst, seconds = sec_pb, seconds_boot = sec_boot), f1, fp) }
  idx_sets <- ho_half_sets(H$profiles, halves, seed + 7L); hl <- vector("list", halves); sec_h <- 0
  for (h in seq_len(halves)) { fh <- file.path(ck, sprintf("half_%03d_%s.rds", h, tag))
    if (file.exists(fh)) { r <- ho_ck_read(fh, fp); hl[[h]] <- r$pt; sec_h <- sec_h + r$seconds; say(sprintf("half-sample %d of %d: read from checkpoint", h, halves))
    } else { t1 <- Sys.time(); pth <- ho_half_one(H, idx_sets[[h]], h, halves, threads, say); ho_assert_ratios(pth, paste("half-sample", h)); sec_h <- sec_h + as.numeric(difftime(Sys.time(), t1, units = "secs")); ho_ck_write(list(pt = pth, seconds = as.numeric(difftime(Sys.time(), t1, units = "secs"))), fh, fp); hl[[h]] <- pth } }
  hs <- do.call(rbind, hl); ho_assert_ratios(hs, "half-samples")
  utils::write.csv(pt, file.path(out, "point.csv"), row.names = FALSE); con <- gzfile(file.path(out, "boot.csv.gz"), "w"); utils::write.csv(bt, con, row.names = FALSE); close(con); utils::write.csv(hs, file.path(out, "halves.csv"), row.names = FALSE)
  ri <- data.frame(org = H$org, genes = nrow(H$X), profiles = ncol(H$X), threads = threads, cores = cores, boot = boot, halves = halves, seed = seed, steps = HO$steps, partners = HO$partners, cap = HO$cap, jaccard = HO$jaccard,
                   n_constant_genes_full = nconst, seconds_bootstrap = sec_boot, seconds_halves = sec_h, seconds_total = sec_pb + sec_h, peak_rss_gb = ho_vmhwm_gb(), resumed = resumed,
                   expr_variant = expr_variant, commit = ho_git_head(), code_hash = ho_code_hash(), manifest_sha256 = if (held) st$manifest_sha256 else NA_character_, scoring_sha256 = if (held) st$scoring_sha256 else NA_character_, config_sha256 = if (is.null(H$config_sha256)) NA_character_ else H$config_sha256,
                   clr_version = as.character(utils::packageVersion("clr")), r_version = R.version.string, finished = format(Sys.time()))
  utils::write.csv(ri, file.path(out, "run_info.csv"), row.names = FALSE)
  if (!is.null(H$hashes)) utils::write.csv(H$hashes, file.path(out, "sources.csv"), row.names = FALSE)
  writeLines(format(Sys.time()), file.path(out, "DONE")); unlink(ck, recursive = TRUE); say(sprintf("%s finished: %.0f s, peak RSS %.1f GB", H$org, ri$seconds_total, ri$peak_rss_gb)); invisible(ri) }
