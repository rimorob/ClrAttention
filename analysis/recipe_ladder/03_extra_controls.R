#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive, exploratory; spent truths). Extra controls added after the ladder (01_ladder.R) showed that the largest single loss is the step S2 -> S3 (CLR -> softmax weights):
#  X1  S2 truncated to the pairs inside the top-50 positive partners of either gene (CLR value kept there, 0 elsewhere): separates the truncation to 50 partners from the re-weighting.
#  X2  the S3 analogue with ONE global temperature (V2 operator of 01_ladder.R, mean effective partners 10): (A_V2 + A_V2^T)/2.
#  X3  V2 operator walk: symmetric P^t read-out at t = 1,2,3,4,6,9,13,18,25 and tcaCLR-style read-out (sk_a3r) at t = 9 and t2.
# Uses the setup (MI, CLR, operator, universe, metrics, eval_stage) of 01_ladder.R by evaluating its lines up to the S0..S3 section; writes extra_controls_<ds>.csv.
#   OMP_NUM_THREADS=8 nice -n 19 Rscript analysis/recipe_ladder/03_extra_controls.R --matrix m3d|ecomac
src <- readLines("analysis/recipe_ladder/01_ladder.R"); k <- grep("^## ---- S0..S3", src)[1]; eval(parse(text = src[1:(k - 1L)]))
topmat <- function(cap) { idx <- matrix(NA_integer_, G, cap); sc <- matrix(NA_real_, G, cap)
  for (g in seq_len(G)) { r <- C[g, ]; r[g] <- -Inf; o <- order(r, decreasing = TRUE)[seq_len(min(cap, G - 1L))]; o <- o[r[o] > 0]; if (length(o)) { idx[g, seq_along(o)] <- o; sc[g, seq_along(o)] <- r[o] } }
  list(idx = idx, sc = sc) }
Tm <- topmat(50L); ok <- !is.na(Tm$idx); rmax <- apply(Tm$sc, 1, max, na.rm = TRUE)
effv <- function(tau) { w <- exp((Tm$sc - rmax) / tau); w[is.na(w)] <- 0; has <- rowSums(w) > 0; w <- w / pmax(rowSums(w), 1e-300); exp(-rowSums(ifelse(w > 0, w * log(w), 0)))[has] }
lo <- log(1e-4); hi <- log(1e4); for (it in 1:80) { mid <- (lo + hi) / 2; if (mean(effv(exp(mid))) < 10) lo <- mid else hi <- mid }; tau <- exp((lo + hi) / 2)
w2 <- exp((Tm$sc - rmax) / tau); w2[is.na(w2)] <- 0; w2 <- w2 / pmax(rowSums(w2), 1e-300); A2 <- matrix(0, G, G); A2[cbind(row(Tm$idx)[ok], Tm$idx[ok])] <- w2[ok]; A2 <- gl_finish_A(A2); rm(Tm, w2)
inset <- (A > 0) | t(A > 0); Ctr <- ifelse(inset, C, 0); diag(Ctr) <- 0
eval_stage("X1_S2_trunc50", Ctr, "S2_CLR", "S2 restricted to pairs in either gene's top-50 positive partners")
eval_stage("X2_S3_globalT", (A2 + t(A2)) / 2, "S2_CLR", sprintf("(A+A')/2 with one global temperature (tau %.3f)", tau))
P2 <- rz_lazy_P(A2, 0.5); t2x <- t2
gl_walk(P2, sort(unique(c(1L, 2L, 3L, 4L, 6L, 9L, 13L, 18L, 25L, t2x))), function(t, Pt) { eval_stage(sprintf("X3_S4_globalT_t%d", t), (Pt + t(Pt)) / 2, "S2_CLR", sprintf("global-T walk P^%d symmetric", t))
  if (t %in% c(9L, t2x)) eval_stage(sprintf("X3_S5d_globalT_t%d", t), sk_a3r(Pt), "S2_CLR", sprintf("global-T tcaCLR read-out at t = %d", t)); invisible(gc(verbose = FALSE)) })
x <- do.call(rbind, ROWS); x <- x[, c("dataset", "truth", "stage", "label", "ratio", "median_auroc", "hubctrl_ratio", "p100", "p1000", "n_tf_top100", "n_tf_top1000", "b1921_share_top100", "hub5_share_top1000")]
x <- x[grepl("^X", x$stage), ]; utils::write.csv(x, file.path(O$out, sprintf("extra_controls_%s.csv", ds)), row.names = FALSE); options(width = 200, digits = 3); print(x[, -4], row.names = FALSE); say("done")
