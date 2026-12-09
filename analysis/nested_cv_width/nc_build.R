#!/usr/bin/env Rscript
# Nested cross-validation of the width (docs/plans/nested_cv_width_plan.md), stage 1: rebuild the R9 (t = 9) pair scores of the two cached grids on the two
# evaluation lists of one compendium, and store them. EXPLORATORY; spent truths. Run from the repo root.
# The ladders stored only metric cells, not pair scores, so the scores are rebuilt here with the ladders' own code, unchanged:
#   local grid  = width ladder (analysis/width_ladder/wl_lib.R: wl_ops, gl_make_P, gl_walk, wl_tca_vec), widths 2..128 + the reference operator (keff 10, cap 50)
#   global grid = global-temperature ladder (analysis/global_temp_ladder/gt_lib.R: gt_topmat, gt_tau_for_eff, gt_make_P), 13 temperatures + V2's own temperature
# Evaluation lists (RegulonDB strong/confirmed): TF-to-gene edge universe (sb_load_ecoli U$SC) and pooled regulon co-membership pairs (bench$SC), plus the
# regulon membership (bench$SC$reg) used as tuning units. Truth loading follows wl_load exactly (same sourcing order).
#   --ds m3d|ecomac  [--threads 8] [--out results/nested_cv_width]
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))   # sources wl_lib.R
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L, out = "results/nested_cv_width"))
ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); dir <- file.path(O$out, ds); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(dir, "build.log")); T0 <- Sys.time(); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " "))

## truths (as wl_load, real truths)
source("analysis/scoreboard/sb_lib.R"); sb_source(); source("analysis/scoreboard/sb_cx_lib.R"); sb_import_truth_defs()
E <- sb_load_ecoli(ds); G <- length(E$genes); U <- gl_ut(G)
pooled <- wl_pooled_from("SC", E$bench$SC$pairs$i, E$bench$SC$pairs$j, E$bench$SC$pairs$label)
eu <- E$U$SC; edge <- wl_pidx(list(name = "SC", i = as.integer(eu$i), j = as.integer(eu$j), label = as.integer(eu$label))); edge$tfs <- as.integer(eu$tfs)
reg <- E$bench$SC$reg$members
say(sprintf("%s: %d genes; co-membership %d pairs (%d positive), %d regulons; TF-to-gene %d pairs (%d positive), %d TFs", ds, G, length(pooled$label), sum(pooled$label),
            length(reg), length(edge$label), sum(edge$label), length(edge$tfs)))

## fit (as the ladders' score stage)
t0 <- Sys.time(); f <- gl_fit(E$X, O$threads); C <- f$clr_scores; f$release(); rm(f, E); invisible(gc(verbose = FALSE))
say(sprintf("MI + CLR fit: %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

SE <- list(); SP <- list(); meta <- list()
keep <- function(id, grid, value, P) {
  t1 <- Sys.time()
  gl_walk(P, WL$t_fixed, function(t, Pt) { v <- wl_tca_vec(Pt, U); v[!is.finite(v)] <- 0; SE[[id]] <<- v[edge$pidx]; SP[[id]] <<- v[pooled$pidx]; rm(v) })
  meta[[length(meta) + 1L]] <<- data.frame(id = id, grid = grid, value = value, t = WL$t_fixed, stringsAsFactors = FALSE)
  say(sprintf("%s (%s, %g): %.0f s, peak RSS %.1f GB", id, grid, value, as.numeric(difftime(Sys.time(), t1, units = "secs")), gl_vmhwm_gb())) }

## local grid: the reference operator (keff 10, cap 50; the fixed default) and the 13 widths (cap min(4 keff, G - 1))
for (o in wl_ops(G, WL$widths)) { P <- gl_make_P(C, o$keff, o$cap); keep(if (o$ref) "L_ref" else paste0("L_", o$id), "local", o$keff, P); rm(P); invisible(gc(verbose = FALSE)) }

## global grid: V2's own temperature (the fixed default) and the 13 ladder temperatures
Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm)
te <- utils::read.csv(file.path(GTL$out, ds, "tau_table.csv"), stringsAsFactors = FALSE); tau_st <- te$tau[te$op == "V2"]
say(sprintf("V2 temperature tau = %.10f (stored %.10f, rel diff %.2g)", tau2, tau_st, abs(tau2 / tau_st - 1))); if (abs(tau2 / tau_st - 1) > 1e-9) stop("V2 tau differs from the ladder's stored value")
for (o in gt_ops(tau2)) { if (o$id == "ref") next; P <- gt_make_P(Tm, o$tau); keep(if (o$id == "V2") "G_V2" else paste0("G_", o$id), "global", o$tau, P); rm(P); invisible(gc(verbose = FALSE)) }
rm(C, Tm); invisible(gc(verbose = FALSE))

meta <- do.call(rbind, meta)
out <- list(ds = ds, G = G, meta = meta, edge = edge[c("i", "j", "label", "tfs")], pooled = pooled[c("i", "j", "label")], reg = reg,
            SE = do.call(cbind, SE[meta$id]), SP = do.call(cbind, SP[meta$id]))
f_out <- file.path(dir, "pair_scores.rds"); tmp <- paste0(f_out, ".tmp", Sys.getpid()); saveRDS(out, tmp, compress = FALSE); file.rename(tmp, f_out)
gl_wcsv(meta, file.path(dir, "grid_meta.csv"))
say(sprintf("saved %s (%d operators); done: %.0f s, peak RSS %.2f GB", f_out, nrow(meta), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
