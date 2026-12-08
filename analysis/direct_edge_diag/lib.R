# Shared helpers of the direct-edge diagnosis (descriptive, exploratory). Metrics are the existing ones: ap_fast (analysis/regulondb.R), the per-TF AUROC of
# sb_per_tf_median_auroc (analysis/scoreboard/sb_lib.R, same rank formula, row S[tf, ] with the TF itself excluded), rz_hub_stratify (robust_z_lib.R).
suppressPackageStartupMessages(source("analysis/tcaclr2/tsb_lib.R"))
suppressPackageStartupMessages({ library(clr); library(Matrix) })
source("analysis/robust_z/robust_z_lib.R"); source("analysis/regulondb.R")
METH <- c("CLR", "aCLR", "tcaCLR", "tcaCLR2", "GENIE3", "PIDC", "GRNBoost2", "abs_r")
FIVE <- c("CLR", "aCLR", "tcaCLR", "tcaCLR2", "GENIE3")
load_cache <- function(ds, out = "results/direct_edge_diag") readRDS(file.path(out, "cache", sprintf("scores_%s.rds", ds)))
# scoreboard_data.csv / cells_tcaclr2_all.csv key of each method
SBKEY <- c(CLR = "CLR", aCLR = "Attention", tcaCLR = "a3r", GENIE3 = "GENIE3", PIDC = "PIDC", GRNBoost2 = "GRNBoost2", abs_r = "abs_r", tcaCLR2 = "tcaCLR2")
# original pooled metric of one truth u (edge_universe): AP of S[i, j] (i < j) over u$label divided by the positive rate
orig_ratio <- function(S, u) ap_fast(S[cbind(u$i, u$j)], u$label) / mean(u$label)
# per-TF accuracy: one row per TF with at least `min_pos` unique truth targets (the TF itself is not a candidate; candidates = all other genes)
tf_rows <- function(S, u, G, min_pos = 3L) {   # rule fixed at 3 known targets (was 5) by docs/plans/direct_edge_defect_diagnostics_plan.md E3: same as sb_per_tf_median_auroc
  out <- lapply(names(u$targets), function(tn) {
    t <- as.integer(tn); tg <- setdiff(unique(u$targets[[tn]]), t); if (length(tg) < min_pos) return(NULL)
    y <- integer(G); y[tg] <- 1L; ok <- rep(TRUE, G); ok[t] <- FALSE; s <- S[t, ok]; yy <- y[ok]
    r <- rank(s); n1 <- sum(yy); n0 <- length(yy) - n1
    data.frame(tf_idx = t, n_targets = n1, n_candidates = length(yy), base_rate = n1 / length(yy),
               auroc = (sum(r[yy == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * n0), ap = ap_fast(s, yy), stringsAsFactors = FALSE) })
  x <- do.call(rbind, out); x$ap_ratio <- x$ap / x$base_rate; x }
