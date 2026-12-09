#!/usr/bin/env Rscript
# Gate for analysis/baselines_ext (no baseline is rerun): the be_lib.R scoring reproduces
#  (1) the stored K562 GENIE3 and PIDC pooled co-membership AUPRs of results/baselines_k562ess_truthgenes_genie3/metrics.csv (DoRothEA A-B, A-C, CollecTRI, CORUM;
#      truths rebuilt as analysis/baselines.R on the genes of the stored matrix), and
#  (2) the K562 external-baseline points of results/pareto/pareto_points.csv (GENIE3, GRNBoost2, PIDC, |r|: restricted TF-to-gene DoRothEA A-B and pooled DoRothEA A-B
#      co-membership on the wl_load("k562") genes). Tolerance 1e-9. Output results/baselines_ext_gate/gate_k562.csv.
#   Rscript analysis/baselines_ext/be_gate_k562.R
source("analysis/baselines_ext/be_lib.R")
out <- "results/baselines_ext_gate"; dir.create(out, recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(out, "gate_k562.log")); T0 <- Sys.time()
src <- "results/baselines_k562ess_truthgenes_genie3"; MT <- utils::read.csv(file.path(src, "metrics.csv"), stringsAsFactors = FALSE); CK <- list()
chk <- function(check, recomputed, expected, tol = 1e-9) CK[[length(CK) + 1L]] <<- data.frame(check = check, recomputed = recomputed, expected = expected,
  abs_diff = abs(recomputed - expected), tol = tol, pass = is.finite(abs(recomputed - expected)) && abs(recomputed - expected) <= tol)
## ---- (1) stored metrics.csv, baselines.R truths on the stored matrix's genes ---------------------------------------------------------------------------------
for (m in c("genie3", "pidc")) { S <- readRDS(file.path(src, paste0(m, "_scores.rds"))); g0 <- rownames(S); stopifnot(identical(g0, colnames(S)))
  tr <- list(DoRothEA_AB = dorothea_sets(g0), DoRothEA_ABC = dorothea_sets(g0, c("A", "B", "C")), CollecTRI = collectri_sets(g0), CORUM = corum_sets(g0))
  POOL <- lapply(tr, function(r) { cp <- comembership_pairs(r, be_none, g0); list(i = cp$i, j = cp$j, label = as.integer(cp$label)) })
  v <- be_score(S, list(), POOL); rm(S); invisible(gc(verbose = FALSE))
  for (nm in names(POOL)) { x <- MT[MT$method == m & MT$truth == nm, ]; stopifnot(nrow(x) == 1L)
    chk(sprintf("%s %s pooled co-membership AUPR/base vs %s/metrics.csv (%d genes)", m, nm, src, length(g0)), v[[nm]], x$aupr / x$base_rate) }
  say(m, ": metrics.csv checks done") }
## ---- (2) pareto_points.csv K562 baseline points ------------------------------------------------------------------------------------------------------------
D <- wl_load("k562"); say <- gl_say(file.path(out, "gate_k562.log")); genes <- D$genes;   # the K562 set-up (ideas47_lib.R) defines its own say
 un <- v2e_universe("DoRothEA_AB", genes); rs <- un$primary
UNR <- list(tf_DoRothEA_AB = list(i = un$i[rs], j = un$j[rs], label = un$label[rs])); p <- D$pooled$DoRothEA_AB; POOL <- list(co_DoRothEA_AB = list(i = p$i, j = p$j, label = p$label))
PP <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); PP <- PP[PP$dataset == "k562" & PP$truth_tf_gene == "DoRothEA A-B", ]
cmp <- function(id, v) { x <- PP[PP$method_id == id, ]; stopifnot(nrow(x) == 1L)
  chk(sprintf("%s TF-to-gene DoRothEA A-B vs pareto_points.csv", id), v[["tf_DoRothEA_AB"]], x$tf_gene_aupr_over_base)
  chk(sprintf("%s co-membership DoRothEA A-B vs pareto_points.csv", id), v[["co_DoRothEA_AB"]], x$comembership_aupr_over_base) }
r <- abs(stats::cor(t(D$X))); r[!is.finite(r)] <- 0; diag(r) <- 0; cmp("abs_r", be_score(r, UNR, POOL)); rm(r); D$X <- NULL
for (m in c("GENIE3", "GRNBoost2", "PIDC")) { S <- readRDS(file.path(src, paste0(tolower(m), "_scores.rds"))); S <- S[genes, genes]
  if (!isSymmetric(unname(S), tol = 0)) S <- be_sym_max(S); cmp(m, be_score(S, UNR, POOL)); rm(S); invisible(gc(verbose = FALSE)) }
g <- do.call(rbind, CK); gl_wcsv(g, file.path(out, "gate_k562.csv")); print(g, digits = 10, row.names = FALSE)
say(sprintf("%s: %d checks, max abs diff %.3g; %.0f s, peak RSS %.2f GB", if (all(g$pass)) "GATE PASSED" else "GATE FAILED", nrow(g), max(g$abs_diff),
  as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
if (!all(g$pass)) quit(status = 1)
