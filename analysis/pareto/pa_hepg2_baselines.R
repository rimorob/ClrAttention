#!/usr/bin/env Rscript
# Pareto figure, HepG2 external baselines (DESCRIPTIVE): GENIE3 / GRNBoost2 / PIDC pair scores stored in results/baselines_hepg2/<m>_scores.rds (symmetric by max; NOT rerun here)
# rescored on the three human read-outs (pa_lib.R pa_human_truths: restricted TF-to-gene DoRothEA A-B, DoRothEA A-B co-membership, complexes_main), as pa_human.R scores the
# K562 stored baselines (M[genes, genes], non-finite -> 0, zero diagonal, pmax(M, t(M)) if not symmetric). Gate (stops on failure): every value and pair count equals
# results/baselines_hepg2/metrics.csv (tf_DoRothEA_AB, co_DoRothEA_AB, co_complexes_main) to 1e-9.
#   Rscript analysis/pareto/pa_hepg2_baselines.R
source("analysis/pareto/pa_lib.R"); ds <- "hepg2"; T0 <- Sys.time()
D <- wl_load(ds); D$X <- NULL; genes <- D$genes; say <- gl_say(file.path(PA$out, "human_hepg2_baselines.log")); TR <- pa_human_truths(ds, D, say)
mt <- utils::read.csv("results/baselines_hepg2/metrics.csv", stringsAsFactors = FALSE); R <- list(); SRC <- list(); gx <- list()
for (m in c("GENIE3", "GRNBoost2", "PIDC")) {
  fm <- sprintf("results/baselines_hepg2/%s_scores.rds", tolower(m)); M <- readRDS(fm); stopifnot(all(genes %in% rownames(M)), all(genes %in% colnames(M)))
  M <- M[genes, genes]; M[!is.finite(M)] <- 0; diag(M) <- 0; sy <- isSymmetric(unname(M), tol = 0); if (!sy) M <- pmax(M, t(M))
  say(sprintf("%s: %s, symmetric as stored: %s", m, fm, sy)); R[[m]] <- pa_pt_mat(M, TR); SRC[[m]] <- fm; rm(M); invisible(gc(verbose = FALSE))
  ex <- mt[mt$dataset == ds & mt$method_id == m, ]; ms <- c("tf_DoRothEA_AB", "co_DoRothEA_AB", "co_complexes_main"); k <- match(ms, ex$measure); stopifnot(!anyNA(k))
  gx[[m]] <- rbind(pa_gate(paste(m, ms, "vs results/baselines_hepg2/metrics.csv"), R[[m]], ex$aupr_over_base[k]),
                   pa_gate(paste(m, ms, "pairs / positives vs metrics.csv"), c(length(TR$e$label), length(TR$pl$label), length(TR$cx$label), sum(TR$e$label), sum(TR$pl$label), sum(TR$cx$label)),
                           c(ex$n_pairs[k], ex$n_pos[k]), 0)[c(1, 4, 2, 5, 3, 6), ]) }
pa_gate_finish(do.call(rbind, gx), ds, "hepg2_baselines", say)
P <- pa_hfinish(do.call(rbind, lapply(names(R), function(a) pa_hrow(ds, a, PA_LABEL[[a]], PA_FAMILY[[a]], "", NA_real_, R[[a]], SRC[[a]]))), TR)
gl_wcsv(P, file.path(PA$out, "points_hepg2_baselines.csv")); print(P[, c("method_id", "tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base")], digits = 4, row.names = FALSE)
say(sprintf("done: %d points, %.0f s, peak RSS %.2f GB", nrow(P), as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
