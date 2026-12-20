#!/usr/bin/env Rscript
# Stage 2 (plan section 3): gates, then scoring of every arm and version that passed the Stage 1 gate (results/sparse_attention_arms/stage1_gate.csv), the descriptive scale
# ladder and the higher-criticism comparator, on one dataset, with the Pareto figure's truths and scorers (analysis/pareto/pa_ecoli.R, pa_lib.R pa_human_truths / pa_pt_vec).
# GATES (stop on failure; writes gate_<ds>_FAILED.csv and scores nothing):
#   1. UT (softmax at unit temperature over the top-50 positive candidates) reproduces the stored global-temperature ladder point log2 tau 0 (G_T+0.00 of pareto_points.csv:
#      TF-to-gene and co-membership AUPR/base to 1e-9; human complexes vs surface_all.csv column T+0.00 to 1e-9) and its effective-partner summary equals
#      results/global_temp_ladder/effective_partners.csv (T+0.00) to 1e-6;
#   2. registered local, CLR and flat-50 recomputed through this scorer equal their stored Pareto points to 1e-9.
#   Rscript analysis/sparse_attention_arms/sa_score.R --ds m3d|ecomac|k562|hepg2 [--threads 8]
suppressPackageStartupMessages({ source("analysis/sparse_attention_arms/sa_lib.R"); source("analysis/pareto/pa_lib.R") })
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2")); human <- ds %in% c("k562", "hepg2")
dir.create(SA$out, recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(SA$out, sprintf("score_%s.log", ds))); T0 <- Sys.time()
K <- readRDS(sa_cache("fit", ds, 0L)); G <- K$G; C <- K$C; rm(K); W <- readRDS(sa_cache("wts", ds, 0L)); TRP <- W$TRP; PG <- W$pg; stopifnot(W$G == G)
st1 <- utils::read.csv(file.path(SA$out, "stage1_gate.csv"), stringsAsFactors = FALSE)
## ---- truths and read-outs (copied from pa_ecoli.R / pa_human.R, via pa_lib.R) ----------------------------------------------------------------------
if (human) { D <- wl_load(ds); stopifnot(D$G == G); U <- D$U; TR <- pa_human_truths(ds, D, say); X <- NULL; D$X <- NULL
  vec_pt <- function(v) pa_pt_vec(v, TR); sizes <- c(length(TR$e$label), sum(TR$e$label), length(TR$pl$label), sum(TR$pl$label), length(TR$cx$label), sum(TR$cx$label))
} else { D <- hc_data(ds, 0L, FALSE); D$X <- NULL; stopifnot(D$G == G); U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC; rs <- pa_restrict(u, G); eI <- u$i[rs]; eJ <- u$j[rs]; ey <- u$label[rs]; e_pidx <- pa_pidx(eI, eJ)
  vec_pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label), NA_real_); sizes <- c(sum(rs), sum(ey), length(pl$label), sum(pl$label), NA, NA)
  say(sprintf("%s: restricted TF-to-gene %d pairs (%d positive); co-membership %d pairs (%d positive)", ds, sum(rs), sum(ey), length(pl$label), sum(pl$label))) }
rm(D); invisible(gc(verbose = FALSE)); say <- gl_say(file.path(SA$out, sprintf("score_%s.log", ds)))   # wl_load's K562 set-up redefines say
UNR <- list(); walk_pt <- function(P) { v <- sa_walk9(P, U); r <- vec_pt(v); attr(r, "unreachable") <- attr(v, "unreachable"); rm(v); invisible(gc(verbose = FALSE)); r }
## ---- gate 1: UT ------------------------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); R <- list(); RT <- list()
R$UT_c <- walk_pt(sa_make_P(TRP$UT_c, G)); say(sprintf("UT scored (%.0f s); peak RSS %.2f GB", as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb()))
sp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); stored <- function(id) { p <- sp[sp$dataset == ds & sp$method_id == id, ]; stopifnot(nrow(p) == 1L); p }
gx <- list(); addg <- function(check, recomputed, expected, tol) gx[[length(gx) + 1L]] <<- data.frame(check = check, recomputed = recomputed, expected = expected, tol = tol, stringsAsFactors = FALSE)
s <- stored("G_T+0.00"); addg("UT TF-to-gene vs pareto_points.csv G_T+0.00", R$UT_c[1], s$tf_gene_aupr_over_base, 1e-9); addg("UT co-membership vs pareto_points.csv G_T+0.00", R$UT_c[2], s$comembership_aupr_over_base, 1e-9)
if (human) { sc <- pa_surface(PA_SURF[["global"]], ds, PA_CX[[ds]]); addg(sprintf("UT complexes vs surface_all.csv R9 %s raw T+0.00", PA_CX[[ds]]), R$UT_c[3], sc[["T+0.00"]], 1e-9) }
ue <- sa_gene_stats(TRP$UT_c, G)$eff; ue <- ue[is.finite(ue)]; ep <- utils::read.csv("results/global_temp_ladder/effective_partners.csv", stringsAsFactors = FALSE); ep <- ep[ep$dataset == ds & ep$op == "T+0.00", ]; stopifnot(nrow(ep) == 1L)
mine <- c(n_rows = length(ue), eff_mean = mean(ue), eff_median = stats::median(ue), eff_q10 = unname(stats::quantile(ue, 0.1)), eff_q90 = unname(stats::quantile(ue, 0.9)), eff_min = min(ue), eff_max = max(ue))
for (nm in names(mine)) addg(sprintf("UT effective partners %s vs effective_partners.csv T+0.00", nm), mine[[nm]], ep[[nm]], 1e-6)
## ---- gate 2: registered local, CLR, flat-50 --------------------------------------------------------------------------------------------------------
R$CLR <- vec_pt(C[U$ut]);  R$local <- walk_pt(gl_make_P(C, GTL$ref$keff, GTL$ref$cap))
Tm <- gt_topmat(C); Wf <- !is.na(Tm$idx) * 1; Wf <- Wf / pmax(rowSums(Wf), 1); A <- A_from_sets(Tm$idx, Wf); R$FLAT50 <- walk_pt(P_from_A(A)); rm(A, Wf, Tm)
for (a in c("CLR", "local", "FLAT50")) { s <- stored(a); addg(paste(a, "TF-to-gene recomputed vs pareto_points.csv"), R[[a]][1], s$tf_gene_aupr_over_base, 1e-9); addg(paste(a, "co-membership recomputed vs pareto_points.csv"), R[[a]][2], s$comembership_aupr_over_base, 1e-9)
  if (human && is.finite(s$complexes_aupr_over_base)) addg(paste(a, "complexes recomputed vs pareto_points.csv"), R[[a]][3], s$complexes_aupr_over_base, 1e-9) }
g <- do.call(rbind, gx); g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 10, row.names = FALSE)
if (!all(g$pass)) { gl_wcsv(g, file.path(SA$out, sprintf("gate_%s_FAILED.csv", ds))); say("GATE FAILED: nothing else is scored"); quit(status = 1) }
gl_wcsv(g, file.path(SA$out, sprintf("gate_%s.csv", ds))); say(sprintf("GATES PASSED: %d checks, max abs diff %.3g (%.0f s)", nrow(g), max(g$abs_diff), as.numeric(difftime(Sys.time(), T0, units = "secs"))))
## ---- Stage 2 scoring --------------------------------------------------------------------------------------------------------------------------------
todo <- st1$id[st1$scored_in_stage2 & st1$id != "UT_c"]; say("scoring: ", paste(todo, collapse = ", "), "; not scored (failed the Stage 1 gate): ", paste(setdiff(st1$id, c(todo, "UT_c")), collapse = ", "))
for (id in todo) { t0 <- Sys.time(); R[[id]] <- walk_pt(sa_make_P(TRP[[id]], G)); TRP[[id]] <- NULL
  say(sprintf("%-8s TF-to-gene %.4f, co-membership %.4f%s (%.0f s, peak RSS %.1f GB)", id, R[[id]][1], R[[id]][2], if (human) sprintf(", complexes %.4f", R[[id]][3]) else "", as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb())) }
## ---- outputs ---------------------------------------------------------------------------------------------------------------------------------------------
AR <- SA_ARMS; rows <- lapply(names(R), function(id) { a <- AR[AR$id == id, ]
  if (!nrow(a)) a <- data.frame(id = id, arm = switch(id, CLR = "CLR (2007 reference)", local = "tcaCLR local (registered), recomputed", FLAT50 = "Flat attention over top 50 candidates, recomputed"), version = "recomputed", tau = NA, n_constants = NA, constants = "", role = "recomputed reference",
                                label = PA_LABEL[[id]], tau_ladder = NA)
  data.frame(dataset = ds, id = id, arm = a$arm, version = a$version, tau = a$tau, role = a$role, label = a$label, n_constants = a$n_constants, constants = a$constants, tf_gene_aupr_over_base = R[[id]][1], comembership_aupr_over_base = R[[id]][2],
             complexes_aupr_over_base = R[[id]][3], unreachable_share_P9 = if (is.null(attr(R[[id]], "unreachable"))) NA_real_ else attr(R[[id]], "unreachable"), stringsAsFactors = FALSE) })
P <- do.call(rbind, rows); P$n_pairs_tf_gene <- sizes[1]; P$n_pos_tf_gene <- sizes[2]; P$n_pairs_comembership <- sizes[3]; P$n_pos_comembership <- sizes[4]; P$n_pairs_complexes <- sizes[5]; P$n_pos_complexes <- sizes[6]
gl_wcsv(P, file.path(SA$out, sprintf("points_%s.csv", ds))); print(P[, c("id", "tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base")], digits = 4, row.names = FALSE)
if (!human) { for (a in c("HCU")) if (a %in% names(R)) { s <- stored(a); say(sprintf("check: HCU recomputed vs stored point: diff TF-to-gene %.3g, co-membership %.3g", abs(R[[a]][1] - s$tf_gene_aupr_over_base), abs(R[[a]][2] - s$comembership_aupr_over_base))) } }
say(sprintf("done: %d points, %.0f s, peak RSS %.2f GB", nrow(P), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
