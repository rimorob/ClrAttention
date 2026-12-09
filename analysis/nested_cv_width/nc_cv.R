#!/usr/bin/env Rscript
# Nested cross-validation of the width (docs/plans/nested_cv_width_plan.md, with its Amendment), stage 2, one compendium: gate, then 200 repeats per
# split x metric x tuning fraction, parallel over repeats (forked workers; this process fits nothing). EXPLORATORY; spent truths. Run from the repo root.
#   --ds m3d|ecomac  [--cores 16] [--reps 200] [--tag ""] [--out results/nested_cv_width]
# Metrics: TF-to-gene AUPR/base on the restricted universe (known regulators x genes with at least one known edge in the truth, as regulator or target);
#          pooled regulon co-membership AUPR/base (the list already holds only genes in at least one regulon).
# Splits:  unit  = f of the TFs (TF-to-gene) or of the regulons (co-membership); a pair belongs to every unit it touches (a TF end; a gene in the regulon);
#                  tuning = pairs touching a tuning unit; test = pairs touching a test unit and no tuning unit (shared pairs dropped from the test side).
#          gene  = f of ALL measured genes; tuning = pairs with at least one drawn gene; test = pairs with neither gene drawn (Amendment).
# AUPR/base on a subset = weighted AP over the positive rate with 0/1 weights (wap, copied verbatim from analysis/direct_edge_defect/lib.R; equals
# ap_fast / base rate with all weights 1, same tie convention; the gate checks this against the stored ladder cells).
suppressPackageStartupMessages(source("analysis/tcaclr_depth/grid_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", cores = 16L, reps = 200L, tag = "", out = "results/nested_cv_width"))
ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); dir <- file.path(O$out, ds); say <- gl_say(file.path(dir, sprintf("cv%s.log", O$tag))); T0 <- Sys.time()
say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " "))
wap_prep <- function(v, y) { o <- order(v, decreasing = TRUE, method = "radix"); s <- v[o]; list(o = o, last = c(s[-1L] != s[-length(s)], TRUE), y = y) }
wap <- function(pp, w) { w <- w[pp$o]; yy <- pp$y[pp$o]; cw <- cumsum(w); cp <- cumsum(w * yy); k <- cw[pp$last]; tp <- cp[pp$last]; ok <- k > 0
  ap <- sum((diff(c(0, tp)) * tp / k)[ok]) / sum(w * yy); ap / (sum(w * yy) / sum(w)) }
FR <- c(0.05, 0.10, 0.20); SEED <- 1L

B <- readRDS(file.path(dir, "pair_scores.rds")); M <- B$meta; G <- B$G
ids_L <- M$id[M$grid == "local" & M$id != "L_ref"]; ids_G <- M$id[M$grid == "global" & M$id != "G_V2"]
GRIDS <- list(local = list(ids = ids_L, default = "L_ref"), global = list(ids = ids_G, default = "G_V2"))

## universes
e <- B$edge; known <- unique(c(e$i[e$label == 1L], e$j[e$label == 1L])); rk <- (e$i %in% known) & (e$j %in% known)
say(sprintf("TF-to-gene: broad %d pairs (%d positive); restricted to %d genes with a known edge: %d pairs (%d positive); %d TFs", length(e$label), sum(e$label), length(known), sum(rk), sum(e$label[rk]), length(e$tfs)))
p <- B$pooled; say(sprintf("co-membership: %d pairs (%d positive), %d regulons", length(p$label), sum(p$label), length(B$reg)))

## gate: full-truth values (all weights 1) vs the stored ladder cells (R9, strong/confirmed, raw); broad TF-to-gene universe and co-membership
full <- function(S, y, keep = rep(TRUE, length(y))) vapply(colnames(S), function(id) wap(wap_prep(S[keep, id], y[keep]), rep(1, sum(keep))), 0)
fb <- full(B$SE, e$label); fr <- full(B$SE, e$label, rk); fc <- full(B$SP, p$label)
WS <- utils::read.csv("results/width_ladder/surface_all.csv", check.names = FALSE, stringsAsFactors = FALSE); GS <- utils::read.csv("results/global_temp_ladder/surface_all.csv", check.names = FALSE, stringsAsFactors = FALSE)
stored <- function(id, metric) { S <- if (startsWith(id, "L_")) WS else GS; col <- switch(id, L_ref = "tcaCLR", G_V2 = "V2", sub("^[LG]_", "", id))
  x <- S[[col]][S$dataset == ds & S$rule == "R9" & S$truth == "SC" & S$scope == "raw" & S$metric == metric]; stopifnot(length(x) == 1L); x }
gate <- data.frame(dataset = ds, id = M$id, grid = M$grid, value = M$value, tf_broad = fb, tf_broad_stored = vapply(M$id, stored, 0, "tf_aupr_ratio"), tf_restricted = fr,
                   comem = fc, comem_stored = vapply(M$id, stored, 0, "pooled_aupr_over_base"), stringsAsFactors = FALSE)
gate$diff_tf <- abs(gate$tf_broad - gate$tf_broad_stored); gate$diff_comem <- abs(gate$comem - gate$comem_stored); gate$pass <- gate$diff_tf <= 1e-9 & gate$diff_comem <= 1e-9
gl_wcsv(gate, file.path(dir, sprintf("gate%s.csv", O$tag)))
say(sprintf("gate: %d operators, max abs diff TF-to-gene %.2g, co-membership %.2g; keff 10 TF-to-gene broad %.4f (restricted %.4f), V2 %.4f (restricted %.4f)", nrow(gate), max(gate$diff_tf), max(gate$diff_comem),
            fb[["L_ref"]], fr[["L_ref"]], fb[["G_V2"]], fr[["G_V2"]]))
if (!all(gate$pass)) { gl_wcsv(gate, file.path(dir, "gate_FAILED.csv")); stop("GATE FAILED") }

## metric set-up on the evaluation universes: prepared rankings (shared with forked workers), pair-to-unit and pair-to-gene maps
MET <- list(
  tf_edge = { i <- e$i[rk]; j <- e$j[rk]; S <- B$SE[rk, , drop = FALSE]; y <- e$label[rk]
    list(i = i, j = j, PP = lapply(stats::setNames(colnames(S), colnames(S)), function(id) wap_prep(S[, id], y)), n_units = length(e$tfs),
         touch = function(sel) { m <- logical(G); m[e$tfs[sel]] <- TRUE; m }) },
  comem = { S <- B$SP; y <- p$label; REG <- B$reg
    list(i = p$i, j = p$j, PP = lapply(stats::setNames(colnames(S), colnames(S)), function(id) wap_prep(S[, id], y)), n_units = length(REG),
         touch = function(sel) { m <- logical(G); m[unlist(REG[sel])] <- TRUE; m }) })
rm(B); invisible(gc(verbose = FALSE))

## draws (serial, seed 1 per split x metric x fraction; the gene draw is the same for both metrics)
TASKS <- list()
for (sp in c("unit", "gene")) for (mt in names(MET)) for (f in FR) {
  n <- if (sp == "unit") MET[[mt]]$n_units else G; k <- max(1L, round(f * n)); set.seed(SEED)
  for (r in seq_len(O$reps)) TASKS[[length(TASKS) + 1L]] <- list(split = sp, metric = mt, f = f, rep = r, n = n, sel = sample.int(n, k)) }
say(sprintf("%d tasks (%d repeats x 2 splits x 2 metrics x 3 fractions) on %d cores", length(TASKS), O$reps, O$cores))

one <- function(tk) {
  m <- MET[[tk$metric]]
  if (tk$split == "unit") { tin <- m$touch(tk$sel); tout <- m$touch(setdiff(seq_len(tk$n), tk$sel)); wt <- tin[m$i] | tin[m$j]; ws <- (tout[m$i] | tout[m$j]) & !wt }
  else { d <- logical(G); d[tk$sel] <- TRUE; wt <- d[m$i] | d[m$j]; ws <- !wt }
  wt <- as.numeric(wt); ws <- as.numeric(ws)
  tune <- vapply(m$PP, wap, 0, w = wt); test <- vapply(m$PP, wap, 0, w = ws)
  data.frame(split = tk$split, metric = tk$metric, f = tk$f, rep = tk$rep, id = names(m$PP), tune = tune, test = test,
             n_tune = sum(wt), pos_tune = sum(wt * m$PP[[1]]$y), n_test = sum(ws), pos_test = sum(ws * m$PP[[1]]$y), stringsAsFactors = FALSE) }
t0 <- Sys.time(); res <- parallel::mclapply(TASKS, function(tk) tryCatch(one(tk), error = function(z) paste("ERROR", conditionMessage(z))), mc.cores = O$cores, mc.preschedule = TRUE)
bad <- vapply(res, is.character, NA); if (any(bad)) stop(sum(bad), " tasks failed: ", res[bad][[1]])
long <- do.call(rbind, res); long$dataset <- ds; long$grid <- M$grid[match(long$id, M$id)]; long$value <- M$value[match(long$id, M$id)]
say(sprintf("repeats: %.0f s, peak RSS (main) %.2f GB", as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))
f_long <- file.path(dir, sprintf("repeats_long%s.csv.gz", O$tag)); tmp <- paste0(f_long, ".tmp"); con <- gzfile(tmp, "w"); utils::write.csv(long, con, row.names = FALSE); close(con); invisible(file.rename(tmp, f_long))

## per-repeat choice, oracle and default for each grid
per <- list()
for (gn in names(GRIDS)) { g <- GRIDS[[gn]]
  for (key in split(long, interaction(long$split, long$metric, long$f, long$rep, drop = TRUE))) {
    x <- key[key$id %in% g$ids, ]; x <- x[match(g$ids, x$id), ]; d <- key[key$id == g$default, ]
    ic <- which.max(x$tune); io <- which.max(x$test)
    per[[length(per) + 1L]] <- data.frame(dataset = ds, split = key$split[1], metric = key$metric[1], grid = gn, f = key$f[1], rep = key$rep[1],
      chosen = x$value[ic], oracle = x$value[io], chosen_test = x$test[ic], oracle_test = x$test[io], default_test = d$test, stringsAsFactors = FALSE) } }
per <- do.call(rbind, per); per <- per[order(per$split, per$metric, per$grid, per$f, per$rep), ]
per$within_octave <- abs(log2(per$chosen / per$oracle)) <= 1 + 1e-9; per$rel_regret <- (per$oracle_test - per$chosen_test) / per$oracle_test; per$gain <- per$chosen_test / per$default_test - 1
gl_wcsv(per, file.path(dir, sprintf("repeats%s.csv", O$tag)))
say(sprintf("done: %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
