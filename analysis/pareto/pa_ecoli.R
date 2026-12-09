#!/usr/bin/env Rscript
# Pareto-frontier figure, E. coli (M3D / EcoMAC), RegulonDB strong/confirmed for both axes. DESCRIPTIVE; rescoring of cached pair scores only (nothing rebuilt):
#   results/symlog_arm/cache/scores_<ds>.rds        CLR, LOCAL (= tcaCLR local, registered), SYMLOG                      (packed vectors)
#   results/hc_eig_scoring/cache/scores_<ds>.rds    V2, FLAT50, HCU, HCL, EIG (LOCAL used as a cross-check)              (packed vectors)
#   results/direct_edge_diag/cache/scores_<ds>.rds  tcaCLR2, GENIE3, PIDC, GRNBoost2, |r| (CLR / tcaCLR as cross-checks) (G x G matrices)
#   results/nested_cv_width/<ds>/pair_scores.rds    local width ladder (13 widths) and global-temperature ladder (13 temperatures), t = 9, on the two pair lists
# Gate (stops on failure, writes gate_<ds>_FAILED.csv): restricted TF-to-gene CLR / local / V2 / symmetrised-log equal results/v2_tf_edge/partB_2007_universe.csv (SC, main) to
# 1e-9 (M3D also to the lead's 3-decimal values), co-membership CLR / local / V2 equal results/global_temp_ladder/surface_all.csv (R9, SC, raw) to 1e-9; every cache's
# duplicate arms (CLR, local, V2) agree across caches to 1e-9.
#   Rscript analysis/pareto/pa_ecoli.R --ds m3d|ecomac
source("analysis/pareto/pa_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", out = PA$out)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, sprintf("ecoli_%s.log", ds))); T0 <- Sys.time()
D <- hc_data(ds, 0L, FALSE); D$X <- NULL; G <- D$G; u <- D$edge$SC; pl <- D$pooled$SC
rs <- pa_restrict(u, G); eI <- u$i[rs]; eJ <- u$j[rs]; ey <- u$label[rs]; e_pidx <- pa_pidx(eI, eJ)
say(sprintf("%s: %d genes; restricted TF-to-gene %d pairs (%d positive, %d TFs); co-membership %d pairs (%d positive)", ds, G, sum(rs), sum(ey), length(u$tfs), length(pl$label), sum(pl$label)))
PTS <- list(); add <- function(id, label, family, ladder, value, x, yv, src) PTS[[length(PTS) + 1L]] <<- data.frame(dataset = ds, truth_tf_gene = "RegulonDB strong/confirmed",
  truth_comembership = "RegulonDB strong/confirmed regulons (same-operon pairs dropped)", method_id = id, method_label = label, family = family, ladder = ladder, ladder_value = value,
  tf_gene_aupr_over_base = x, comembership_aupr_over_base = yv, source_file = src, stringsAsFactors = FALSE)
vec_pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label))
mat_pt <- function(S) c(pa_ratio(S[cbind(eI, eJ)], ey), pa_ratio(S[cbind(pl$i, pl$j)], pl$label))
R <- list(); SRC <- list()

## ---- packed-vector caches ----------------------------------------------------------------------------------------------------------------------------
f1 <- sprintf("results/symlog_arm/cache/scores_%s.rds", ds); K <- readRDS(f1); stopifnot(K$G == G)
map <- c(CLR = "CLR", local = "LOCAL", symlog = "SYMLOG"); for (nm in names(map)) { R[[nm]] <- vec_pt(K$VEC[[map[[nm]]]]); SRC[[nm]] <- f1 }; rm(K)
f2 <- sprintf("results/hc_eig_scoring/cache/scores_%s.rds", ds); K <- readRDS(f2); stopifnot(K$G == G)
xchk <- list(); xchk$local_hc <- vec_pt(K$VEC$LOCAL)
for (a in c("V2", "FLAT50", "HCU", "HCL", "EIG")) { R[[a]] <- vec_pt(K$VEC[[a]]); SRC[[a]] <- f2 }; rm(K); invisible(gc(verbose = FALSE))
## ---- matrix cache ------------------------------------------------------------------------------------------------------------------------------------
f3 <- sprintf("results/direct_edge_diag/cache/scores_%s.rds", ds); K <- readRDS(f3); stopifnot(K$G == G, identical(K$genes, D$genes))
sym <- vapply(K$S, isSymmetric, NA, tol = 0); say("direct_edge_diag matrices symmetric as stored: ", paste(names(sym), sym, collapse = ", "))
for (m in names(sym)[!sym]) K$S[[m]] <- pmax(K$S[[m]], t(K$S[[m]]))   # baselines.R sym_max convention for directed weights
xchk$CLR_mat <- mat_pt(K$S$CLR); xchk$local_mat <- mat_pt(K$S$tcaCLR)
for (a in c("tcaCLR2", "GENIE3", "PIDC", "GRNBoost2", "abs_r")) { R[[a]] <- mat_pt(K$S[[a]]); SRC[[a]] <- f3 }; rm(K); invisible(gc(verbose = FALSE))
## ---- ladders -------------------------------------------------------------------------------------------------------------------------------------------
f4 <- sprintf("results/nested_cv_width/%s/pair_scores.rds", ds); K <- readRDS(f4); stopifnot(K$G == G, length(K$edge$label) == length(u$label), identical(as.integer(K$edge$label), as.integer(u$label)),
  identical(pmin(K$edge$i, K$edge$j), pmin(u$i, u$j)), identical(pmax(K$edge$i, K$edge$j), pmax(u$i, u$j)), identical(K$pooled$i, pl$i), identical(K$pooled$j, pl$j), identical(K$pooled$label, pl$label))
LAD <- lapply(K$meta$id, function(id) c(pa_ratio(K$SE[rs, id], ey), pa_ratio(K$SP[, id], pl$label))); names(LAD) <- K$meta$id; meta <- K$meta; rm(K); invisible(gc(verbose = FALSE))
xchk$local_ladder <- LAD$L_ref; xchk$V2_ladder <- LAD$G_V2

## ---- gate ----------------------------------------------------------------------------------------------------------------------------------------------
pb <- utils::read.csv("results/v2_tf_edge/partB_2007_universe.csv", stringsAsFactors = FALSE); pb <- pb[pb$dataset == ds & pb$truth == "SC" & pb$variant == "main", ]
sa <- utils::read.csv("results/global_temp_ladder/surface_all.csv", stringsAsFactors = FALSE, check.names = FALSE); sa <- sa[sa$dataset == ds & sa$rule == "R9" & sa$truth == "SC" & sa$scope == "raw" & sa$metric == "pooled_aupr_over_base", ]
stopifnot(nrow(sa) == 1L, all(pb$n_pairs == sum(rs)), all(pb$n_pos == sum(ey)))
g <- rbind(
  data.frame(check = paste("restricted TF-to-gene", c("CLR", "local", "V2", "symlog"), "vs partB_2007_universe.csv"), recomputed = c(R$CLR[1], R$local[1], R$V2[1], R$symlog[1]),
             expected = pb$aupr_over_base[match(c("CLR", "local", "V2", "symlog"), pb$arm)], tol = 1e-9),
  data.frame(check = paste("co-membership", c("CLR", "local", "V2"), "vs surface_all.csv R9 SC raw"), recomputed = c(R$CLR[2], R$local[2], R$V2[2]), expected = c(sa$CLR, sa$tcaCLR, sa$V2), tol = 1e-9),
  data.frame(check = c(paste("cross-cache", rep(c("local (hc_eig cache)", "CLR (direct_edge_diag matrix)", "local (direct_edge_diag matrix)", "local (width-ladder L_ref)", "V2 (global-ladder G_V2)"), each = 2), rep(c("TF-to-gene", "co-membership"), 5))),
             recomputed = c(xchk$local_hc, xchk$CLR_mat, xchk$local_mat, xchk$local_ladder, xchk$V2_ladder),
             expected = c(R$local, R$CLR, R$local, R$local, R$V2), tol = 1e-9))
if (ds == "m3d") g <- rbind(g, data.frame(check = paste("lead value (3 decimals):", c("TF-to-gene CLR", "TF-to-gene local", "TF-to-gene V2", "TF-to-gene symlog", "co-membership CLR", "co-membership local", "co-membership V2")),
  recomputed = c(R$CLR[1], R$local[1], R$V2[1], R$symlog[1], R$CLR[2], R$local[2], R$V2[2]), expected = c(4.70, 4.17, 5.08, 4.51, 1.441, 1.721, 1.561), tol = c(rep(0.005, 4), rep(0.0005, 3))))
# the lead's rounded values are recorded but do not gate: the brief quotes local TF-to-gene as 4.17 while partB_2007_universe.csv (the cited source) holds 4.16470 (rounds to 4.16)
g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$gating <- !grepl("^lead value", g$check); g$dataset <- ds; print(g, digits = 10, row.names = FALSE)
if (!all(g$pass[g$gating])) { gl_wcsv(g, file.path(O$out, sprintf("gate_%s_FAILED.csv", ds))); say("GATE FAILED"); quit(status = 1) }
gl_wcsv(g, file.path(O$out, sprintf("gate_%s.csv", ds))); say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff[g$gating])))

## ---- points -------------------------------------------------------------------------------------------------------------------------------------------
for (a in names(R)) add(a, PA_LABEL[[a]], PA_FAMILY[[a]], "", NA_real_, R[[a]][1], R[[a]][2], SRC[[a]])
for (k in seq_len(nrow(meta))) { id <- meta$id[k]; if (id %in% c("L_ref", "G_V2")) next
  gr <- if (meta$grid[k] == "local") "local width ladder" else "global-temperature ladder"
  lab <- if (meta$grid[k] == "local") sprintf("Local width ladder, effective partners %g", meta$value[k]) else sprintf("Global-temperature ladder, log2 temperature %+.1f", log2(meta$value[k]))
  add(id, lab, gr, gr, meta$value[k], LAD[[id]][1], LAD[[id]][2], f4) }
P <- do.call(rbind, PTS); P$n_pairs_tf_gene <- sum(rs); P$n_pos_tf_gene <- sum(ey); P$n_pairs_comembership <- length(pl$label); P$n_pos_comembership <- sum(pl$label); P$provenance <- "cached pair scores, rescored"
gl_wcsv(P, file.path(O$out, sprintf("points_%s.csv", ds))); print(P[, c("method_id", "tf_gene_aupr_over_base", "comembership_aupr_over_base")], digits = 4, row.names = FALSE)
say(sprintf("done: %d points, %.0f s, peak RSS %.2f GB", nrow(P), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
