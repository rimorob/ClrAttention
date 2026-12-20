# Resolution-dial pilots (docs/plans/resolution_dial_pilots_plan.md): shared helpers. Source from the repo root. Exploratory; no truth is read in pilots 2 and 3.
# Nothing here defines an operator or an edge rule: gt_topmat / gt_effv (analysis/global_temp_ladder/gt_lib.R), ad_fit / ad_permute_genes / ad_Psym / ad_eigs / ad_lapply
# (analysis/tcaclr_depth/adaptive/adaptive_lib.R), ad_P_from_fit and ed_t2 / ED (analysis/tcaclr2/edge_depth.R) are the existing ones. New: blocks, resampling, the replicate and control tasks.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))   # -> wl_lib -> edge_depth.R -> adaptive_lib.R -> grid_lib.R
DP <- list(out = "results/dial_pilots", cache = "results/dial_pilots/cache", B = 50L, boot_seed = 1L, perms_p3 = 20L, kvals_null = 40L)
dir.create(DP$cache, recursive = TRUE, showWarnings = FALSE)
dp_wcsv <- function(x, path) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); gl_wcsv(x, path) }

## ---- data and blocks --------------------------------------------------------------------------------------------------------------
# expression matrix (as the width ladder: wl_matrix; EcoMAC after the loader's ComBat on the platform label), cached
dp_matrix <- function(ds) { f <- file.path(DP$cache, sprintf("X_%s.rds", ds)); if (file.exists(f)) return(readRDS(f)); X <- wl_matrix(ds); saveRDS(X, f); X }
# block label of every column. M3D: the laboratory (experimenter) label of results/lab_splits/split_assignments.csv (the project's own resampling unit, adaptive_lib.R ad_units kind "lab");
# EcoMAC: the platform label data/ecomac/array_platform.csv that sb_load_ecoli passes to ComBat as the batch.
dp_blocks <- function(ds, X) {
  if (ds == "m3d") { sa <- utils::read.csv("results/lab_splits/split_assignments.csv", check.names = FALSE, stringsAsFactors = FALSE); stopifnot(all(colnames(X) %in% sa$experiment)); sa$lab[match(colnames(X), sa$experiment)] }
  else if (ds == "ecomac") { plat <- utils::read.csv("data/ecomac/array_platform.csv", stringsAsFactors = FALSE)$platform; stopifnot(length(plat) == ncol(X)); plat }
  else stop("pilot 2 runs on m3d and ecomac only") }
# one block bootstrap: draw blocks with replacement, append their columns in the order drawn, stop at the first draw that reaches n columns, keep the first n columns.
dp_boot_cols <- function(blocks, n = length(blocks)) { lev <- unique(blocks); idx <- split(seq_along(blocks), factor(blocks, levels = lev)); cols <- integer(0)
  while (length(cols) < n) cols <- c(cols, idx[[sample.int(length(idx), 1L)]]); cols[seq_len(n)] }
# columns of replicate b (1..B): one stream, set.seed(1), replicates drawn in order (the stream is replayed up to b)
dp_rep_cols <- function(blocks, b, seed = DP$boot_seed) { set.seed(seed); for (k in seq_len(b)) cols <- dp_boot_cols(blocks); cols }

## ---- the two quantities -------------------------------------------------------------------------------------------------------------
# (a) mean effective partners per gene at tau = 1: exp(entropy of the attention row) over genes with at least one candidate (gt_effv = the recipe-ladder / global-temperature ladder function)
dp_eff1 <- function(C) mean(gt_effv(gt_topmat(C), 1))
# (b) the registered edge rule on matrix X: ED$perms (10) per-gene permutations, seeds ED$seed + 7000 + p, registered operator (keff 10, cap 50, clipped score), largest non-trivial
# eigenvalue of ad_Psym, edge = mean, t2 = ed_t2(edge). Runs the permutation fits in this process, one after the other (the caller parallelises over tasks).
dp_edge <- function(X, threads, perms = ED$perms, say = function(...) invisible(NULL)) {
  m <- t(vapply(seq_len(perms), function(p) { f <- ad_fit(ad_permute_genes(X, ED$seed + 7000L + p), threads)
    v <- ad_eigs(ad_Psym(ad_P_from_fit(f, ED$keff, cap = ED$cap, clipS = TRUE)), ED$kvals)$values; f$release(); rm(f); invisible(gc(verbose = FALSE)); say(sprintf("  edge permutation %d: lambda2 %.6f", p, v[2L])); c(top = v[1L], edge = v[2L]) }, c(top = 0, edge = 0)))
  edge <- mean(m[, "edge"]); t2 <- tryCatch(ed_t2(edge), error = function(e) NA_integer_)   # ed_t2 stops when the edge is outside (0, 1): recorded as NA
  list(edge = edge, edge_min = min(m[, "edge"]), edge_max = max(m[, "edge"]), t2 = t2, tstar = if (is.finite(edge) && edge > 0 && edge < 1) log(ED$eps) / log(edge) else NA_real_, top_min = min(m[, "top"])) }
