#!/usr/bin/env Rscript
# Toy example for the two-page graphical abstract (unit temperature). Simulates a small expression matrix, runs it through the project's own functions
# (ClrAttention MI + CLR, gt_topmat / gt_w / gt_make_P of analysis/global_temp_ladder/gt_lib.R, gl_walk, gl_zmat, wl_tca_vec) and through an independent
# re-implementation written here in a few lines; the two must agree to 1e-9 or the script stops. Writes the matrices the figure draws as CSV files.
#   nice -n 19 Rscript analysis/graphical_abstract_unit_temp/toy_compute.R
suppressPackageStartupMessages({ library(clr); library(Matrix) })
source("analysis/global_temp_ladder/gt_lib.R")
OUT <- "analysis/graphical_abstract_unit_temp/toy"; dir.create(OUT, showWarnings = FALSE)
SEED <- as.integer(Sys.getenv("TOY_SEED", "11")); N <- 80L
nm <- c("Regulator", "Target 1", "Target 2", "Target 3", "Complex 1", "Complex 2", "Complex 3", "Other 1", "Other 2", "Other 3", "Other 4"); G <- length(nm)
set.seed(SEED)
X <- matrix(rnorm(G * N), G, N, dimnames = list(nm, NULL))
reg <- X[1, ]                                              # the regulator's expression level
for (k in 2:4) X[k, ] <- c(0.80, 0.65, 0.50)[k - 1] * reg + sqrt(1 - c(0.80, 0.65, 0.50)[k - 1]^2) * X[k, ]   # targets follow the regulator
fc <- rnorm(N); for (k in 5:7) X[k, ] <- 0.8 * fc + 0.6 * X[k, ]                                              # complex members share one factor
write.csv(X, file.path(OUT, "X.csv"))

## ---- project functions ----------------------------------------------------------------------------------------
fit <- ClrAttention$new(X)$estimate_mi(bins = "hg", transform = "none", threads = 1)$calibrate(method = "normal", combine = "stouffer")
MI <- fit$mi; diag(MI) <- 0; C <- fit$clr_scores
Tm <- gt_topmat(C); P <- as.matrix(gt_make_P(Tm, 1))
Zp <- NULL; Pt <- list(); gl_walk(Matrix::Matrix(P, sparse = TRUE), c(1L, 3L, 9L), function(t, M) Pt[[as.character(t)]] <<- M)
U <- gl_ut(G); FINAL_proj <- gl_zmat(Pt[["9"]]); FINAL_proj <- (pmax(FINAL_proj, 0) + pmax(t(FINAL_proj), 0)) / sqrt(2); diag(FINAL_proj) <- 0
vec_proj <- wl_tca_vec(Pt[["9"]], U)

## ---- independent re-implementation (written here, nothing from the project except the MI matrix) -------------------
zr <- function(M) { M <- M - rowSums(M) / G; M / sqrt(rowSums(M^2) / (G - 1)) }          # row z-score over all G entries (zero diagonal included), sd with G - 1
Z <- zr(MI); S2 <- (pmax(Z, 0) + pmax(t(Z), 0)) / sqrt(2); diag(S2) <- 0                  # CLR: clip, combine (z_ij + z_ji)/sqrt(2)
A2 <- matrix(0, G, G)
for (i in 1:G) { s <- S2[i, ]; s[i] <- -Inf; cand <- order(s, decreasing = TRUE)[1:min(50, G - 1)]; cand <- cand[s[cand] > 0]   # top 50 positive partners
  if (length(cand)) { w <- exp((s[cand] - max(s[cand])) / 1); A2[i, cand] <- w / sum(w) } else A2[i, i] <- 1 }                   # softmax at temperature 1; none -> itself
P2 <- 0.5 * diag(G) + 0.5 * A2
pw <- function(n) { R <- diag(G); for (k in seq_len(n)) R <- R %*% P2; R }
L <- log(pw(9)); L[!is.finite(L)] <- NA; diag(L) <- NA
mu <- rowMeans(L, na.rm = TRUE); n <- rowSums(!is.na(L)); L <- L - mu; sdv <- sqrt(rowSums(L^2, na.rm = TRUE) / (n - 1)); L <- L / sdv; L[is.na(L)] <- 0
FINAL2 <- (pmax(L, 0) + pmax(t(L), 0)) / sqrt(2); diag(FINAL2) <- 0

chk <- c(CLR = max(abs(S2 - C)), attention_P = max(abs(P2 - P)), P1 = max(abs(pw(1) - Pt[["1"]])), P3 = max(abs(pw(3) - Pt[["3"]])), P9 = max(abs(pw(9) - Pt[["9"]])),
         final_score = max(abs(FINAL2 - FINAL_proj)), final_packed_vector = max(abs(FINAL2[upper.tri(FINAL2)] - vec_proj)))
print(chk, digits = 3); stopifnot(all(chk < 1e-9))
writeLines(sprintf("%s: max abs difference %.2e", names(chk), chk), file.path(OUT, "verification.txt"))

## ---- read-outs and numbers for the captions --------------------------------------------------------------------
eff <- function(a) exp(-sum(a[a > 0] * log(a[a > 0])))
effp <- apply(A2, 1, eff)
ut <- upper.tri(FINAL2); grp <- c(1, 2, 2, 2, 3, 3, 3, 0, 0, 0, 0)
edge_truth <- matrix(FALSE, G, G); edge_truth[1, 2:4] <- TRUE; edge_truth <- edge_truth | t(edge_truth)
comb_truth <- outer(grp, grp, function(a, b) a == b & a > 0) & !diag(G) == 1; comb_truth[1, ] <- FALSE; comb_truth[, 1] <- FALSE   # regulon members (targets) and complex members; the regulator itself is not a node here
rk <- function(s) rank(-s[ut], ties.method = "average")
ap <- function(s, tr) { o <- order(-s[ut]); t <- tr[ut][o]; mean(cumsum(t)[t] / which(t)) }
rep_ <- data.frame(read_out = c("direct edges (regulator to targets)", "co-membership (regulon targets, complex)"),
  base_rate = c(mean(edge_truth[ut]), mean(comb_truth[ut])),
  AP_CLR = c(ap(S2, edge_truth), ap(S2, comb_truth)), AP_final = c(ap(FINAL2, edge_truth), ap(FINAL2, comb_truth)))
print(rep_, digits = 3)
write.csv(rep_, file.path(OUT, "toy_ap.csv"), row.names = FALSE)
for (nmx in c("MI", "S2", "A2", "FINAL2")) write.csv(get(nmx), file.path(OUT, paste0(nmx, ".csv")))
for (t in c(1, 3, 9)) write.csv(pw(t), file.path(OUT, sprintf("P%d.csv", t)))
write.csv(pw(0), file.path(OUT, "P0.csv"))
write.csv(data.frame(gene = nm, group = grp, eff_partners = effp, n_candidates = rowSums(A2 > 0)), file.path(OUT, "genes.csv"), row.names = FALSE)
cat("effective partners per gene:", round(effp, 2), "\nmean:", mean(effp), "\n")
cat("seed", SEED, "\n")
