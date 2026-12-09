#!/usr/bin/env Rscript
# Pareto-frontier figure, human (K562 / HepG2), DoRothEA A-B for both axes. DESCRIPTIVE. The human caches hold TF-to-gene universe scores only
# (results/v2_tf_edge/cache/edge_<ds>.rds: CLR / local / V2) and no pair scores for co-membership or for tcaCLR2, so the scores are REBUILT here with the existing code,
# unchanged (as analysis/v2_tf_edge/v2e_score.R: wl_load, gl_fit, gl_make_P keff 10 cap 50, gt_topmat / gt_tau_for_eff / gt_make_P, gl_walk, wl_tca_vec; tcaCLR2 = the
# registered operator walked to the registered t2 of results/tcaclr2/edge_*.tsv, as gt_run.R), plus |r| (abs(cor(t(X))), as analysis/direct_edge_diag/01_build_scores.R).
# K562 external baselines: stored matrices of results/baselines_k562ess_truthgenes_genie3 (same 5671-gene matrix as wl_load("k562")).
# Co-membership: K562 = wl_load's DoRothEA_AB pooled pairs; HepG2 = the same builder (dorothea_sets(genes, A-B) + comembership_pairs(reg, none, genes), as ideas47_lib.R).
# Gate (stops on failure): V2 tau = tau_table.csv; restricted TF-to-gene CLR / local / V2 equal the v2_tf_edge cache (1e-9); K562 co-membership CLR / local / V2 / tcaCLR2
# equal results/global_temp_ladder/surface_all.csv (R9, DoRothEA_AB, raw) to 1e-9.
#   Rscript analysis/pareto/pa_human.R --ds k562|hepg2 [--threads 8]
source("analysis/pareto/pa_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L, out = PA$out)); ds <- O$ds; stopifnot(ds %in% c("k562", "hepg2")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
T0 <- Sys.time()
D <- wl_load(ds); G <- D$G; genes <- D$genes; U <- D$U
say <- gl_say(file.path(O$out, sprintf("human_%s.log", ds)))   # after wl_load: the K562 set-up (ideas47_lib.R) defines its own say
say(sprintf("%s: %d genes x %d experiments", ds, G, ncol(D$X)))
## ---- truths ----------------------------------------------------------------------------------------------------------------------------------------
un <- v2e_universe("DoRothEA_AB", genes); rs <- un$primary; eI <- un$i[rs]; eJ <- un$j[rs]; ey <- un$label[rs]; e_pidx <- pa_pidx(eI, eJ)
if (ds == "k562") pl <- D$pooled$DoRothEA_AB else {
  source("analysis/human_truths.R"); none <- stats::setNames(character(0), character(0)); reg <- dorothea_sets(genes, c("A", "B")); cp <- comembership_pairs(reg, none, genes)
  pl <- wl_pooled_from("DoRothEA_AB", cp$i, cp$j, cp$label); say(sprintf("HepG2 DoRothEA A-B co-membership built: %d regulons, %d genes in them", length(reg$members), length(cp$genes_in))); rm(cp) }
say(sprintf("restricted TF-to-gene %d pairs (%d positive, %d regulators, %d known genes); co-membership %d pairs (%d positive)", sum(rs), sum(ey), length(un$tfs), length(un$known), length(pl$label), sum(pl$label)))
vec_pt <- function(v) c(pa_ratio(v[e_pidx], ey), pa_ratio(v[pl$pidx], pl$label))
mat_pt <- function(S) c(pa_ratio(S[cbind(eI, eJ)], ey), pa_ratio(S[cbind(pl$i, pl$j)], pl$label))
R <- list(); SRC <- list(); rebuilt <- sprintf("rebuilt in analysis/pareto/pa_human.R (%s expression, existing code)", ds)
## ---- |r| and fit ---------------------------------------------------------------------------------------------------------------------------------------
r <- abs(stats::cor(t(D$X))); r[!is.finite(r)] <- 0; diag(r) <- 0; R$abs_r <- mat_pt(r); SRC$abs_r <- rebuilt; rm(r); invisible(gc(verbose = FALSE))
f <- gl_fit(D$X, O$threads); C <- f$clr_scores; f$release(); D$X <- NULL; rm(f); invisible(gc(verbose = FALSE)); say(sprintf("fit %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
R$CLR <- vec_pt(C[U$ut]); SRC$CLR <- rebuilt
t2 <- wl_read_t2(ds)$t2; Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm)
gl_walk(gl_make_P(C, GTL$ref$keff, GTL$ref$cap), sort(unique(c(GTL$t_fixed, t2))), function(t, Pt) { v <- wl_tca_vec(Pt, U)
  if (t == GTL$t_fixed) { R$local <<- vec_pt(v); SRC$local <<- rebuilt }; if (t == t2) { R$tcaCLR2 <<- vec_pt(v); SRC$tcaCLR2 <<- rebuilt }; rm(v) }); invisible(gc(verbose = FALSE))
gl_walk(gt_make_P(Tm, tau2), GTL$t_fixed, function(t, Pt) { R$V2 <<- vec_pt(wl_tca_vec(Pt, U)); SRC$V2 <<- rebuilt }); rm(C, Tm); invisible(gc(verbose = FALSE)); say(sprintf("scores built (t2 = %d)", t2))
## ---- K562 external baselines (stored matrices) ------------------------------------------------------------------------------------------------------
if (ds == "k562") for (m in c("GENIE3", "GRNBoost2", "PIDC")) {
  fm <- sprintf("results/baselines_k562ess_truthgenes_genie3/%s_scores.rds", tolower(m)); M <- readRDS(fm); stopifnot(all(genes %in% rownames(M)), all(genes %in% colnames(M)))
  M <- M[genes, genes]; M[!is.finite(M)] <- 0; diag(M) <- 0; sy <- isSymmetric(unname(M), tol = 0)
  if (!sy) M <- pmax(M, t(M))   # baselines.R sym_max convention for directed weights
  say(sprintf("%s: %s, symmetric as stored: %s", m, fm, sy)); R[[m]] <- mat_pt(M); SRC[[m]] <- fm; rm(M); invisible(gc(verbose = FALSE)) }
## ---- gate ----------------------------------------------------------------------------------------------------------------------------------------------
tt <- utils::read.csv(sprintf("results/global_temp_ladder/%s/tau_table.csv", ds)); fe <- sprintf("results/v2_tf_edge/cache/edge_%s.rds", ds); K <- readRDS(fe); ku <- K$UN$DoRothEA_AB
stopifnot(identical(K$genes, genes), identical(ku$i, un$i), identical(ku$j, un$j), identical(ku$label, un$label), identical(ku$primary, un$primary))
g <- rbind(data.frame(check = "V2 tau = global_temp_ladder tau_table.csv (relative)", recomputed = tau2, expected = tt$tau[tt$op == "V2"], tol = 1e-9),
           data.frame(check = paste("restricted TF-to-gene", c("CLR", "local", "V2"), "vs", fe), recomputed = c(R$CLR[1], R$local[1], R$V2[1]),
                      expected = vapply(c("CLR", "local", "V2"), function(a) pa_ratio(K$EV$DoRothEA_AB[[a]][ku$primary], ey), 0), tol = 1e-9)); rm(K)
g$abs_diff <- abs(g$recomputed - g$expected); g$abs_diff[1] <- abs(g$recomputed[1] / g$expected[1] - 1)
if (ds == "k562") { sa <- utils::read.csv("results/global_temp_ladder/surface_all.csv", stringsAsFactors = FALSE, check.names = FALSE)
  sa <- sa[sa$dataset == ds & sa$rule == "R9" & sa$truth == "DoRothEA_AB" & sa$scope == "raw" & sa$metric == "pooled_aupr_over_base", ]; stopifnot(nrow(sa) == 1L)
  h <- data.frame(check = paste("co-membership", c("CLR", "local", "V2", "tcaCLR2"), "vs surface_all.csv R9 DoRothEA_AB raw"), recomputed = c(R$CLR[2], R$local[2], R$V2[2], R$tcaCLR2[2]),
                  expected = c(sa$CLR, sa$tcaCLR, sa$V2, sa$tcaCLR2), tol = 1e-9); h$abs_diff <- abs(h$recomputed - h$expected); g <- rbind(g, h) }
g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 10, row.names = FALSE)
if (!all(g$pass)) { gl_wcsv(g, file.path(O$out, sprintf("gate_%s_FAILED.csv", ds))); say("GATE FAILED"); quit(status = 1) }
gl_wcsv(g, file.path(O$out, sprintf("gate_%s.csv", ds))); say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff)))
## ---- points -------------------------------------------------------------------------------------------------------------------------------------------
P <- do.call(rbind, lapply(names(R), function(a) data.frame(dataset = ds, truth_tf_gene = "DoRothEA A-B", truth_comembership = "DoRothEA A-B regulons", method_id = a, method_label = PA_LABEL[[a]],
  family = PA_FAMILY[[a]], ladder = "", ladder_value = NA_real_, tf_gene_aupr_over_base = R[[a]][1], comembership_aupr_over_base = R[[a]][2], source_file = SRC[[a]], stringsAsFactors = FALSE)))
P$n_pairs_tf_gene <- sum(rs); P$n_pos_tf_gene <- sum(ey); P$n_pairs_comembership <- length(pl$label); P$n_pos_comembership <- sum(pl$label)
P$provenance <- ifelse(grepl("^rebuilt", P$source_file), "rebuilt (no pair-score cache)", "cached pair scores, rescored")
gl_wcsv(P, file.path(O$out, sprintf("points_%s.csv", ds))); print(P[, c("method_id", "tf_gene_aupr_over_base", "comembership_aupr_over_base")], digits = 4, row.names = FALSE)
say(sprintf("done: %d points, %.0f s, peak RSS %.2f GB", nrow(P), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
