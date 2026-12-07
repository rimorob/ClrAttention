#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive, exploratory): step 1 of the direct-edge diagnosis. Rebuilds the score matrices of M3D / EcoMAC for CLR, aCLR (t = 9), tcaCLR (t = 9),
# tcaCLR2 (t2), GENIE3, PIDC, GRNBoost2, |r| with the SAME builders as analysis/sota_extended.R (lines 41-70 of that script, copied call for call: ClrAttention fit,
# rz_operator, rz_lazy_P, rz_stationary, tsb_walk, sk_a3r; stored baselines matrices for GENIE3 / PIDC / GRNBoost2). No new operator or scorer.
# Output: results/direct_edge_diag/cache/scores_<ds>.rds (list: genes, U, q, S = list of matrices, t2). Deletable cache (about 1.3 GB per dataset).
#   nice -n 19 Rscript analysis/direct_edge_diag/01_build_scores.R --matrix m3d|ecomac [--threads 8]
suppressPackageStartupMessages(source("analysis/tcaclr2/tsb_lib.R"))
O <- tsb_args(list(matrix = "", threads = 8L, out = "results/direct_edge_diag"))
ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac")); threads <- min(8L, O$threads)
dir.create(file.path(O$out, "cache"), recursive = TRUE, showWarnings = FALSE)
f_out <- file.path(O$out, "cache", sprintf("scores_%s.rds", ds)); if (file.exists(f_out)) stop("exists: ", f_out)
say <- tsb_say(file.path(O$out, sprintf("build_%s.log", ds)))
RUN <- list(m3d = "results/baselines_m3d", ecomac = "results/baselines_ecomac")
EDGE <- list(m3d = "results/tcaclr2/edge_m3d_tf_regulons.tsv", ecomac = file.path(TSB$out, "edge_ecomac.tsv"))
et <- tsb_edge_read(EDGE[[ds]]); t2 <- et$t2; say(sprintf("t2 = %d (edge %.5f)", t2, et$edge))
source("analysis/scoreboard/sb_lib.R"); sb_source()
D <- sb_load_ecoli(ds); X <- D$X; genes <- D$genes; U <- D$U; G <- length(genes); rm(D)
fit <- ClrAttention$new(X)$estimate_mi(bins = "hg", transform = "none", threads = threads); fit$calibrate(method = "normal", combine = "stouffer")
C <- fit$clr_scores; fit$build_operator(alpha = 0.5, softmax_keff = 10, softmax_cap = 50L); A_pkg <- fit$operator; fit$release(); rm(fit)
A <- rz_operator(C); eq_op <- max(abs(A - A_pkg)); rm(A_pkg); say(sprintf("max|A(rz_operator) - package operator| = %.3g", eq_op)); stopifnot(eq_op < 1e-12)
P <- rz_lazy_P(A); rm(A); q <- rz_stationary(P)
W <- tsb_walk(P, c(9L, t2), function(t, Pt) if (t == 9L) list(att = (Pt + t(Pt)) / 2, a3r = sk_a3r(Pt)) else list(a3r = sk_a3r(Pt)))
rm(P); invisible(gc(verbose = FALSE))
S <- list(aCLR = W[["9"]]$att, tcaCLR = W[["9"]]$a3r, tcaCLR2 = W[[as.character(t2)]]$a3r); rm(W)
S$CLR <- C; rm(C); r <- abs(stats::cor(t(X))); r[is.na(r)] <- 0; S$abs_r <- r; rm(r, X)
for (m in c("GENIE3", "PIDC", "GRNBoost2")) { M <- readRDS(file.path(RUN[[ds]], paste0(tolower(m), "_scores.rds"))); stopifnot(identical(rownames(M), genes), identical(colnames(M), genes)); S[[m]] <- M }
S <- S[c("CLR", "aCLR", "tcaCLR", "tcaCLR2", "GENIE3", "PIDC", "GRNBoost2", "abs_r")]
for (m in names(S)) { x <- S[[m]]; x[!is.finite(x)] <- 0; diag(x) <- 0; dimnames(x) <- NULL; S[[m]] <- x }
saveRDS(list(genes = genes, U = U, q = q, S = S, t2 = t2, G = G), f_out)
say(sprintf("saved %s; peak RSS %.1f GB", f_out, tsb_hwm()))
