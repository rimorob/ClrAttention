#!/usr/bin/env Rscript
# Toy example for the graphical abstract "unit temperature versus symmetrised-log". Same 11-gene toy as analysis/graphical_abstract_unit_temp/toy_compute.R (same seed,
# same simulation), now computing THREE cells of the 2 x 2 grid:
#   registered local      = per-gene temperature attention + registered read-out        (production: gl_make_P, gl_walk, wl_tca_vec)
#   unit temperature      = global temperature 1 attention  + registered read-out       (production: gt_topmat, gt_make_P, gl_walk, wl_tca_vec)
#   (fourth cell, never scored on real data: global temperature 1 + symmetrised-log read-out, here only on the toy, same formulas)
#   symmetrised-log       = per-gene temperature attention + symmetrised-log read-out   (production lines of analysis/symlog_arm/sl_run.R, copied verbatim; they are not a function)
# Each of the four is also recomputed by an independent re-implementation written below (nothing from the project except the MI matrix), and the two must agree to 1e-9.
# The toy has only 10 possible partners per gene, so "10 effective partners" would give every gene uniform weights; the toy therefore uses KT = 3 effective partners
# (production code, parameter keff). The script also reports the keff = 10 case so that this statement can be checked.
#   nice -n 19 Rscript analysis/graphical_abstract_unit_vs_symlog/toy_compute.R
suppressPackageStartupMessages({ library(clr); library(Matrix) })
source("analysis/global_temp_ladder/gt_lib.R")
OUT <- "analysis/graphical_abstract_unit_vs_symlog/toy"; dir.create(OUT, showWarnings = FALSE)
SEED <- as.integer(Sys.getenv("TOY_SEED", "11")); N <- 80L; KT <- 3; CAP <- 50L; DEPTH <- 9L
nm <- c("Regulator", "Target 1", "Target 2", "Target 3", "Complex 1", "Complex 2", "Complex 3", "Other 1", "Other 2", "Other 3", "Other 4"); G <- length(nm)
set.seed(SEED)
X <- matrix(rnorm(G * N), G, N, dimnames = list(nm, NULL))
reg <- X[1, ]
for (k in 2:4) X[k, ] <- c(0.80, 0.65, 0.50)[k - 1] * reg + sqrt(1 - c(0.80, 0.65, 0.50)[k - 1]^2) * X[k, ]
fc <- rnorm(N); for (k in 5:7) X[k, ] <- 0.8 * fc + 0.6 * X[k, ]
write.csv(X, file.path(OUT, "X.csv"))
I <- 4L; J <- 1L                                       # the pair shown on the page: i = Target 3, j = Regulator

## ---- production code -------------------------------------------------------------------------------------------------------------------
fit <- ClrAttention$new(X)$estimate_mi(bins = "hg", transform = "none", threads = 1)$calibrate(method = "normal", combine = "stouffer")
MI <- fit$mi; diag(MI) <- 0; C <- fit$clr_scores; diag(C) <- 0
U <- gl_ut(G); Tm <- gt_topmat(C)
P1_uni <- as.matrix(gt_make_P(Tm, 1)); P1_loc <- as.matrix(gl_make_P(C, KT, CAP)); P1_loc10 <- as.matrix(gl_make_P(C, 10, CAP))
walk9 <- function(P) { out <- NULL; gl_walk(Matrix::Matrix(P, sparse = TRUE), DEPTH, function(t, M) out <<- M); out }
P9_uni <- walk9(P1_uni); P9_loc <- walk9(P1_loc); P9_loc10 <- walk9(P1_loc10)
tca_mat <- function(Pt) { Z <- gl_zmat(Pt); S <- (pmax(Z, 0) + pmax(t(Z), 0)) / sqrt(2); diag(S) <- 0; S }       # same arithmetic as wl_tca_vec, as a matrix
F_reg_uni <- tca_mat(P9_uni); F_reg_loc <- tca_mat(P9_loc)
vec_check <- c(uni = max(abs(wl_tca_vec(P9_uni, U) - F_reg_uni[U$ut])), loc = max(abs(wl_tca_vec(P9_loc, U) - F_reg_loc[U$ut])))   # matrix form equals the production packed vector
symlog_prod <- function(Pt) {         # sl_run.R lines, verbatim (S5a then S5x); returns the final score matrix and the symmetrised log matrix a
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L); unreach <- mean(!fin[row(fin) != col(fin)])
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)   # S5a
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0                                                                                                   # S5x
  list(F = Sx, a = a, Zs = Zs, unreach = unreach) }
SL <- symlog_prod(P9_loc); F_sym <- SL$F; SLU <- symlog_prod(P9_uni); F_sym_uni <- SLU$F       # F_sym_uni: global temperature 1 with the symmetrised-log read-out (fourth cell, not yet scored on real data)

## ---- independent re-implementation ---------------------------------------------------------------------------------------------------
zr <- function(M) { M <- M - rowSums(M) / G; M / sqrt(rowSums(M^2) / (G - 1)) }                                                # row z over all G entries (zero diagonal included), sd with G - 1
Z0 <- zr(MI); S2 <- (pmax(Z0, 0) + pmax(t(Z0), 0)) / sqrt(2); diag(S2) <- 0                                                        # first CLR: clip, combine
cand_of <- function(i) { s <- S2[i, ]; s[i] <- -Inf; cand <- order(s, decreasing = TRUE)[1:min(CAP, G - 1)]; cand[s[cand] > 0] }   # top 50 positive partners
effn <- function(w) exp(-sum(w[w > 0] * log(w[w > 0])))
att <- function(rule) { A <- matrix(0, G, G)
  for (i in 1:G) { cand <- cand_of(i); if (!length(cand)) { A[i, i] <- 1; next }; s <- S2[i, cand]
    if (rule == "unit") { w <- exp((s - max(s))); A[i, cand] <- w / sum(w) }
    else { if (length(cand) <= rule) A[i, cand] <- 1 / length(cand) else { lo <- log(1e-4); hi <- log(1e4)                      # rule = number of effective partners wanted
        for (it in 1:200) { mid <- (lo + hi) / 2; w <- exp((s - max(s)) / exp(mid)); w <- w / sum(w); if (effn(w) < rule) lo <- mid else hi <- mid }
        w <- exp((s - max(s)) / exp((lo + hi) / 2)); A[i, cand] <- w / sum(w) } } }
  A }
A_uni <- att("unit"); A_loc <- att(KT); A_loc10 <- att(10)
lazy <- function(A) 0.5 * diag(G) + 0.5 * A
pw <- function(P, n) { R <- diag(G); for (k in seq_len(n)) R <- R %*% P; R }
Q9_uni <- pw(lazy(A_uni), DEPTH); Q9_loc <- pw(lazy(A_loc), DEPTH); Q9_loc10 <- pw(lazy(A_loc10), DEPTH)
rowz_log <- function(Pt) { L <- log(Pt); L[!is.finite(L)] <- NA; diag(L) <- NA; mu <- rowMeans(L, na.rm = TRUE); n <- rowSums(!is.na(L)); L <- L - mu; L <- L / sqrt(rowSums(L^2, na.rm = TRUE) / (n - 1)); L[is.na(L)] <- 0; L }
readout_registered <- function(Pt) { Z <- rowz_log(Pt); S <- (pmax(Z, 0) + pmax(t(Z), 0)) / sqrt(2); diag(S) <- 0; S }
readout_symlog <- function(Pt) {
  L <- log(Pt); L[!is.finite(L)] <- NA; diag(L) <- NA
  Lt <- t(L); Lsym <- matrix(NA_real_, G, G)
  for (i in 1:G) for (j in 1:G) if (i != j) { v <- c(L[i, j], Lt[i, j]); v <- v[!is.na(v)]; if (length(v)) Lsym[i, j] <- mean(v) }
  fl <- min(Lsym, na.rm = TRUE) - 1; Lsym[is.na(Lsym) & row(Lsym) != col(Lsym)] <- fl              # unreachable both ways: lowest value minus 1
  mu <- rowMeans(Lsym, na.rm = TRUE); n <- rowSums(!is.na(Lsym)); Zl <- (Lsym - mu) / sqrt(rowSums((Lsym - mu)^2, na.rm = TRUE) / (n - 1)); Zl[is.na(Zl)] <- 0   # no clipping
  S <- (Zl + t(Zl)) / sqrt(2); diag(S) <- 0; list(F = S, L = Lsym, Z = Zl) }
R_uni <- readout_registered(Q9_uni); R_loc <- readout_registered(Q9_loc); R_sym <- readout_symlog(Q9_loc); R_symu <- readout_symlog(Q9_uni)

d <- function(a, b) max(abs(a - b))
chk <- c(first_CLR = d(S2, C), attention_unit = d(A_uni, (P1_uni - 0.5 * diag(G)) / 0.5), attention_local = d(A_loc, (P1_loc - 0.5 * diag(G)) / 0.5),
         attention_local_keff10 = d(A_loc10, (P1_loc10 - 0.5 * diag(G)) / 0.5),
         walk9_unit = d(Q9_uni, P9_uni), walk9_local = d(Q9_loc, P9_loc), walk9_local_keff10 = d(Q9_loc10, P9_loc10),
         final_unit_temperature = d(R_uni, F_reg_uni), final_registered_local = d(R_loc, F_reg_loc), final_symmetrised_log = d(R_sym$F, F_sym),
         final_unit_with_symlog_readout = d(R_symu$F, F_sym_uni),
         symlog_log_matrix_offdiag = d(R_sym$L[row(R_sym$L) != col(R_sym$L)], SL$a[row(SL$a) != col(SL$a)]),
         packed_vs_matrix_readout = max(vec_check))
print(chk, digits = 3); stopifnot(all(chk < 1e-9))
unreach <- c(unit = mean(P9_uni[row(P9_uni) != col(P9_uni)] == 0), local = mean(P9_loc[row(P9_loc) != col(P9_loc)] == 0))
stopifnot(all(unreach == 0))   # every pair reachable in the toy, so no "minimum - 1" entries occur here

## ---- numbers shown on the page ------------------------------------------------------------------------------------------------------
ef <- function(A) apply(A, 1, effn)
genes <- data.frame(gene = nm, n_candidates = rowSums(A_uni > 0 & (row(A_uni) != col(A_uni))), eff_unit = ef(A_uni), eff_local_KT = ef(A_loc), eff_local_10 = ef(A_loc10))
write.csv(genes, file.path(OUT, "genes.csv"), row.names = FALSE)
for (nmx in c("MI", "S2", "A_uni", "A_loc", "P9_uni", "P9_loc", "F_reg_uni", "F_reg_loc", "F_sym", "F_sym_uni")) write.csv(get(nmx), file.path(OUT, paste0(nmx, ".csv")))
write.csv(R_sym$L, file.path(OUT, "L_sym.csv")); write.csv(R_sym$Z, file.path(OUT, "Z_sym.csv")); write.csv(R_symu$L, file.path(OUT, "L_sym_uni.csv")); write.csv(R_symu$Z, file.path(OUT, "Z_sym_uni.csv"))
write.csv(rowz_log(P9_uni), file.path(OUT, "Z_reg_uni.csv")); write.csv(rowz_log(P9_loc), file.path(OUT, "Z_reg_loc.csv"))
Zr <- Z0; pair <- data.frame(
  quantity = c("CLR z, row i", "CLR z, row j", "first CLR score",
               "P9_ij unit", "P9_ji unit", "P9_ij local", "P9_ji local",
               "z_ij registered unit", "z_ji registered unit", "final registered unit",
               "z_ij registered local", "z_ji registered local", "final registered local",
               "L_ij symlog", "z_ij symlog", "z_ji symlog", "final symlog",
               "L_ij symlog on unit", "z_ij symlog on unit", "z_ji symlog on unit", "final symlog on unit"),
  value = c(Z0[I, J], Z0[J, I], S2[I, J], P9_uni[I, J], P9_uni[J, I], P9_loc[I, J], P9_loc[J, I],
            rowz_log(P9_uni)[I, J], rowz_log(P9_uni)[J, I], F_reg_uni[I, J],
            rowz_log(P9_loc)[I, J], rowz_log(P9_loc)[J, I], F_reg_loc[I, J],
            R_sym$L[I, J], R_sym$Z[I, J], R_sym$Z[J, I], F_sym[I, J],
            R_symu$L[I, J], R_symu$Z[I, J], R_symu$Z[J, I], F_sym_uni[I, J]))
write.csv(pair, file.path(OUT, "pair.csv"), row.names = FALSE)
# stationary mass check (the symmetrised-log rationale): does log(P_ij / P_ji) track log(q_j / q_i)? computed on the toy only, reported in verification.txt
statq <- function(P) { q <- rep(1 / G, G); for (it in 1:20000) { q2 <- as.numeric(q %*% P); if (sum(abs(q2 - q)) < 1e-14) break; q <- q2 }; q }
qa <- statq(lazy(A_loc)); od <- row(P9_loc) != col(P9_loc); r_stat <- cor(log(P9_loc[od] / t(P9_loc)[od]), log(outer(rep(1, G), qa)[od] / outer(qa, rep(1, G))[od]))
cat(sprintf("toy: correlation of log(P9_ij / P9_ji) with log(q_j / q_i), local operator: %.3f\n", r_stat))
cat("toy pair (i = Target 3, j = Regulator):\n"); print(pair, digits = 4)
cat("effective partners (unit, local KT, local 10):\n"); print(genes, digits = 3)
lines <- c(sprintf("%s: max abs difference %.2e", names(chk), chk),
           sprintf("toy parameters: seed %d, %d genes, %d samples, walk depth %d, cap %d, effective-partner target of the per-gene rule on the toy KT = %g (production value on real data: 10; the toy has at most 10 partners per gene so 10 would give uniform weights; checked: keff 10 on the toy gives max effective partners %.2f)", SEED, G, N, DEPTH, CAP, KT, max(genes$eff_local_10)),
           sprintf("unreachable off-diagonal share of P^9 on the toy: unit %g, local %g (so the 'minimum - 1' fill of the symmetrised-log read-out is not exercised on the toy)", unreach[["unit"]], unreach[["local"]]),
           sprintf("toy correlation of log(P9_ij/P9_ji) with log(q_j/q_i) (stationary mass q of the lazy walk, local operator): %.3f", r_stat))
hdr <- c("Verification of the toy against the production code (written by toy_compute.R; the script stops if any difference exceeds 1e-9).",
         "Production calls: ClrAttention MI and CLR; gl_make_P (per-gene temperature operator, parameter keff), gt_topmat / gt_make_P (global temperature 1), gl_walk, gl_zmat, wl_tca_vec (registered read-out).",
         "The symmetrised-log read-out is NOT a function in the project: it is a block of lines in analysis/symlog_arm/sl_run.R (also in analysis/pareto/pa_human_ext.R). Those lines are copied verbatim into symlog_prod() in toy_compute.R and run on the toy walk matrix; they were not called from the project file.",
         "Independent re-implementation: written in toy_compute.R from the formulas only (nothing from the project except the mutual-information matrix) and compared with the production result:", "")
writeLines(c(hdr, lines), "analysis/graphical_abstract_unit_vs_symlog/verification.txt")
