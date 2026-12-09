#!/usr/bin/env Rscript
# External baselines on the ladder matrix of one dataset (see be_lib.R): build the baselines.R score matrices from the stored method outputs, check them,
# save them as results/baselines_<ds>/{genie3,grnboost2,pidc}_scores.rds (the K562 format), and score them with |r| next to CLR and tcaCLR local.
#   Rscript analysis/baselines_ext/be_run.R --ds hepg2|yeast|kemmeren
# Checks (stop on failure, nothing scored): the method outputs were computed on this exact matrix (genes, order and, for yeast, values); every matrix equals the
# packed score files of the tcaCLR confirmation runs (Arm A / B, max abs diff 0) or, for yeast, its DREAM5 cache (GENIE3); reference CLR / local / |r| values
# reproduce results/v2_tf_edge/cache (TF-to-gene), surface_all.csv (complex co-membership) and, HepG2 only, results/pareto/points_hepg2.csv (DoRothEA A-B).
source("analysis/baselines_ext/be_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "")); ds <- O$ds; stopifnot(ds %in% names(BE$src)); s <- BE$src[[ds]]
out <- file.path("results", paste0("baselines_", ds)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(out, "baselines.log")); T0 <- Sys.time(); CK <- list()
chk <- function(check, recomputed, expected, tol = 1e-9) CK[[length(CK) + 1L]] <<- data.frame(dataset = ds, check = check, recomputed = recomputed, expected = expected,
  abs_diff = abs(recomputed - expected), tol = tol, pass = is.finite(abs(recomputed - expected)) && abs(recomputed - expected) <= tol)
D <- wl_load(ds); G <- D$G; genes <- D$genes; say(sprintf("%s: %d genes x %d profiles (ladder matrix, wl_load)", ds, G, ncol(D$X)))
## ---- the stored outputs were computed on this matrix --------------------------------------------------------------------------------------------------
if (s$kind == "tc") {
  gt <- readLines(file.path(s$work, "scores", "genes.txt")); gt <- gt[nzchar(gt)]; stopifnot(identical(gt, genes))
  ex <- utils::read.delim(file.path(s$work, "expression.tsv"), check.names = FALSE); stopifnot(identical(ex[[1]], genes)); rm(ex)
  run_names <- genes
  ef <- normalizePath(file.path(s$work, "expression.tsv")); if (!file.exists(file.path(out, "expression.tsv"))) file.symlink(ef, file.path(out, "expression.tsv"))
} else {
  source("analysis/dream5_lib.R")
  ex <- utils::read.delim(file.path(s$work, "expression__replicate.tsv"), check.names = FALSE); run_names <- ex[[1]]; XE <- as.matrix(ex[, -1]); rm(ex)
  stopifnot(length(run_names) == G, identical(unname(XE), unname(D$X))); rm(XE)          # same values, same gene order; run files use DREAM5 G ids
  nd <- d5_read_net(4L); stopifnot(identical(nd$genes, run_names), identical(nd$gene_names, genes)); rm(nd)
  tsv <- file.path(out, "expression.tsv"); if (!file.exists(tsv)) utils::write.table(data.frame(gene = genes, D$X, check.names = FALSE), tsv, sep = "\t", quote = FALSE, row.names = FALSE)
}
say("stored method outputs: same genes, same order as the ladder matrix", if (s$kind == "d5") " (and identical expression values)" else "")
## ---- truths ----------------------------------------------------------------------------------------------------------------------------------------------
UNR <- be_unr(ds, genes); POOL <- lapply(D$pooled, function(p) list(i = p$i, j = p$j, label = p$label)); names(POOL) <- paste0("co_", names(POOL))
if (ds == "hepg2") POOL$co_DoRothEA_AB <- be_dorothea_ab_pool(genes)
for (nm in names(UNR)) say(sprintf("%s: %d pairs, %d positive (base %.5f)", nm, length(UNR[[nm]]$label), sum(UNR[[nm]]$label), mean(UNR[[nm]]$label)))
for (nm in names(POOL)) say(sprintf("%s: %d pairs, %d positive (base %.5f)", nm, length(POOL[[nm]]$label), sum(POOL[[nm]]$label), mean(POOL[[nm]]$label)))
R <- list()
## ---- |r| ------------------------------------------------------------------------------------------------------------------------------------------------
r <- abs(stats::cor(t(D$X))); r[!is.finite(r)] <- 0; diag(r) <- 0; R$abs_r <- be_score(r, UNR, POOL); rm(r); D$X <- NULL; invisible(gc(verbose = FALSE))
## ---- learned baselines: build, check, save, score ----------------------------------------------------------------------------------------------------
build <- function(m) {
  if (s$kind == "tc") switch(m,
    genie3 = { W <- readRDS(file.path(s$work, "genie3_W.rds")); stopifnot(identical(rownames(W), genes), identical(colnames(W), genes)); be_sym_max(W) },
    grnboost2 = { e <- utils::read.delim(file.path(s$work, "grnboost2_edges.tsv"), stringsAsFactors = FALSE); stopifnot(all(e$TF %in% genes), all(e$target %in% genes))
      be_sym_max(be_edges_to_matrix(e$TF, e$target, e$importance, genes)) },
    pidc = { v <- readBin(file.path(s$work, "pidc.f64"), "double", G * (G - 1) / 2, size = 8L); stopifnot(length(v) == G * (G - 1) / 2, all(is.finite(v)))
      M <- matrix(0, G, G, dimnames = list(genes, genes)); M[lower.tri(M)] <- v; rm(v); M <- M + t(M); be_sym_max(M) })   # row-major upper = column-major lower (make_scores.R)
  else switch(m,
    genie3 = { W <- d5_read_scores(file.path(s$work, "genie3_all__replicate.scores")); stopifnot(identical(dim(W), c(G, G))); dimnames(W) <- list(genes, genes); be_sym_max(W) },
    grnboost2 = { e <- utils::read.delim(file.path(s$work, "grnboost2_all__replicate_edges.tsv"), stringsAsFactors = FALSE); stopifnot(all(e$TF %in% run_names), all(e$target %in% run_names))
      M <- be_edges_to_matrix(e$TF, e$target, e$importance, run_names); dimnames(M) <- list(genes, genes); be_sym_max(M) },
    pidc = { e <- utils::read.delim(gzfile(file.path(s$work, "pidc__replicate_edges.tsv.gz")), header = FALSE, stringsAsFactors = FALSE); stopifnot(all(e[[1]] %in% run_names), all(e[[2]] %in% run_names))
      M <- be_edges_to_matrix(e[[1]], e[[2]], e[[3]], run_names); dimnames(M) <- list(genes, genes); be_sym_max(M) })
}
packed <- c(genie3 = "GENIE3", grnboost2 = "GRNBoost2", pidc = "PIDC")
for (m in names(packed)) { t0 <- Sys.time(); S <- build(m); stopifnot(isSymmetric(unname(S), tol = 0))
  if (s$kind == "tc") { v <- tc_read_bin(file.path(s$work, "scores", paste0(packed[[m]], ".scores"))); d <- max(abs(tc_pack(tc_clean_sym(S)) - v)); rm(v)
    chk(sprintf("%s matrix vs packed %s/scores/%s.scores (max abs diff)", m, s$work, packed[[m]]), d, 0, 0) }
  else if (m == "genie3") { W <- d5_read_scores(file.path(s$work, "genie3_all__replicate.scores")); W[is.na(W)] <- 0
    chk("genie3 matrix vs sym-max of the DREAM5 cache (max abs diff)", max(abs(S - pmax(W, t(W)))), 0, 0); rm(W) }
  rdsf <- file.path(out, paste0(m, "_scores.rds")); tmp <- paste0(rdsf, ".part"); saveRDS(S, tmp); file.rename(tmp, rdsf)
  R[[packed[[m]]]] <- be_score(S, UNR, POOL); rm(S); invisible(gc(verbose = FALSE))
  say(sprintf("%s: built, checked, saved %s, scored (%.0f s)", m, rdsf, as.numeric(difftime(Sys.time(), t0, units = "secs")))) }
## ---- references (CLR, tcaCLR local) and checks ----------------------------------------------------------------------------------------------------------------
K <- readRDS(sprintf("results/v2_tf_edge/cache/edge_%s.rds", ds)); stopifnot(identical(K$genes, genes))
REF <- list(CLR = c(), local = c())
for (nm in names(UNR)) { tr <- sub("^tf_", "", nm); ku <- K$UN[[tr]]; u <- UNR[[nm]]$full
  stopifnot(identical(ku$i, u$i), identical(ku$j, u$j), identical(ku$label, u$label), identical(ku$primary, u$primary))
  for (a in c("CLR", "local")) REF[[a]][nm] <- be_ratio(K$EV[[tr]][[a]][ku$primary], ku$label[ku$primary]) }
SA <- utils::read.csv("results/global_temp_ladder/surface_all.csv", stringsAsFactors = FALSE, check.names = FALSE)
SA <- SA[SA$dataset == ds & SA$rule == "R9" & SA$scope == "raw" & SA$metric == "pooled_aupr_over_base", ]
for (nm in names(POOL)) { tr <- sub("^co_", "", nm)
  if (tr %in% SA$truth) { x <- SA[SA$truth == tr, ]; stopifnot(nrow(x) == 1L); REF$CLR[nm] <- x$CLR; REF$local[nm] <- x$tcaCLR } }
if (ds == "hepg2") { P <- utils::read.csv("results/pareto/points_hepg2.csv", stringsAsFactors = FALSE)
  for (a in c("CLR", "local")) REF[[a]]["co_DoRothEA_AB"] <- P$comembership_aupr_over_base[P$method_id == a]
  for (a in c("CLR", "local")) chk(sprintf("%s DoRothEA A-B TF-to-gene: v2_tf_edge cache vs points_hepg2.csv", a), REF[[a]][["tf_DoRothEA_AB"]], P$tf_gene_aupr_over_base[P$method_id == a])
  chk("abs_r DoRothEA A-B TF-to-gene vs points_hepg2.csv", R$abs_r[["tf_DoRothEA_AB"]], P$tf_gene_aupr_over_base[P$method_id == "abs_r"])
  chk("abs_r DoRothEA A-B co-membership vs points_hepg2.csv", R$abs_r[["co_DoRothEA_AB"]], P$comembership_aupr_over_base[P$method_id == "abs_r"]) }
g <- do.call(rbind, CK); gl_wcsv(g, file.path(out, "gate.csv")); print(g, digits = 10, row.names = FALSE)
if (!all(g$pass)) { say("GATE FAILED"); quit(status = 1) }; say(sprintf("GATE PASSED: %d checks", nrow(g)))
## ---- table ----------------------------------------------------------------------------------------------------------------------------------------------
cols <- c(names(UNR), names(POOL)); R$CLR <- REF$CLR[cols]; R$local <- REF$local[cols]
lab <- c(GENIE3 = "GENIE3", GRNBoost2 = "GRNBoost2", PIDC = "PIDC", abs_r = "absolute Pearson correlation", CLR = "CLR (reference)", local = "tcaCLR local (reference)")
tab <- do.call(rbind, lapply(names(lab), function(a) data.frame(dataset = ds, method_id = a, method = lab[[a]], measure = cols, aupr_over_base = unname(R[[a]][cols]),
  n_pairs = vapply(cols, function(k) length(c(UNR, POOL)[[k]]$label), 0L), n_pos = vapply(cols, function(k) sum(c(UNR, POOL)[[k]]$label), 0L),
  source = if (a %in% c("CLR", "local")) "results/v2_tf_edge/cache (TF-to-gene); surface_all.csv R9 raw or points_hepg2.csv (co-membership)" else "this run", stringsAsFactors = FALSE)))
gl_wcsv(tab, file.path(out, "metrics.csv"))
w <- stats::reshape(tab[, c("method_id", "measure", "aupr_over_base")], idvar = "method_id", timevar = "measure", direction = "wide"); names(w) <- sub("^aupr_over_base\\.", "", names(w))
print(w, digits = 4, row.names = FALSE)
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
