#!/usr/bin/env Rscript
# One PNG per dataset (part 5): saturation, retention and breadth against K (eigengene residualisation). Reads results/null_softmax_probe/part5/summary_<ds>.csv.
out <- "results/null_softmax_probe/part5"
for (ds in c("m3d", "ecomac")) {
  fl <- file.path(out, sprintf("summary_%s.csv", ds)); if (!file.exists(fl)) next
  d <- read.csv(fl); xs <- seq_along(d$K); lab <- d$K
  png(file.path(out, sprintf("saturation_retention_breadth_%s.png", ds)), width = 2400, height = 800, res = 150)
  par(mfrow = c(1, 3), mar = c(5, 4.5, 5, 1))
  xl <- "number of eigengenes removed, K (top axis: cumulative variance share)"
  tick <- function(nm) { axis(1, at = xs, labels = lab); axis(3, at = xs, labels = sprintf("%.2f", d$cum_variance_share), cex.axis = 0.8); title(main = sprintf("%s: %s", toupper(ds), nm), line = 2.8, cex.main = 1.1) }
  # saturation
  plot(xs, d$sat_median, type = "b", pch = 19, col = "#D55E00", lwd = 2, ylim = c(0, 1), xaxt = "n", xlab = xl, ylab = "share of the observed MI row above the permuted 99th percentile", main = "", las = 1)
  lines(xs, d$sat_share_genes_gt_0.5, type = "b", pch = 17, col = "#0072B2", lwd = 2); abline(h = 0.5, lty = 2); abline(h = 0.01, lty = 3, col = "grey50"); tick("saturation"); grid(col = "grey90", lty = 1)
  legend("bottomleft", c("median over genes", "share of genes with saturation > 0.5", "closing rule 0.5", "null nominal 0.01"), col = c("#D55E00", "#0072B2", "black", "grey50"), lty = c(1, 1, 2, 3), pch = c(19, 17, NA, NA), bty = "n", cex = 0.85)
  # retention
  plot(xs, d$jaccard_mean_vs_K0, type = "b", pch = 19, col = "#D55E00", lwd = 2, ylim = c(0, 1), xaxt = "n", xlab = xl, ylab = "agreement with the K = 0 candidates", main = "", las = 1)
  lines(xs, d$spearman_s_vs_s0_on_K0_candidates, type = "b", pch = 17, col = "#0072B2", lwd = 2); abline(h = 0.5, lty = 2); tick("retention"); grid(col = "grey90", lty = 1)
  legend("topright", c("mean Jaccard of the top-50 sets", "Spearman of s with s at K = 0", "closing rule 0.5"), col = c("#D55E00", "#0072B2", "black"), lty = c(1, 1, 2), pch = c(19, 17, NA), bty = "n", cex = 0.85)
  # breadth
  yl <- range(c(1, d$Qcomb_eff_q10, d$Qcomb_eff_q90, d$G0comb_eff_q90, 2), na.rm = TRUE)
  plot(xs, d$G0comb_eff_median, type = "n", ylim = c(1, max(yl)), log = "y", xaxt = "n", xlab = xl, ylab = "effective partners per gene (exp entropy), median and 10-90th percentile", main = "", las = 1)
  polygon(c(xs, rev(xs)), c(d$Qcomb_eff_q10, rev(d$Qcomb_eff_q90)), col = adjustcolor("#009E73", 0.2), border = NA); polygon(c(xs, rev(xs)), c(pmax(d$G0comb_eff_q10, 1), rev(d$G0comb_eff_q90)), col = adjustcolor("#D55E00", 0.2), border = NA)
  lines(xs, d$Qcomb_eff_median, type = "b", pch = 19, col = "#009E73", lwd = 2); lines(xs, d$G0comb_eff_median, type = "b", pch = 19, col = "#D55E00", lwd = 2); abline(h = 2, lty = 2); tick("breadth"); grid(col = "grey90", lty = 1)
  legend("right", c("Q-comb (own-row quantile)", "G0-comb (permuted-row gamma)", "closing rule 2"), col = c("#009E73", "#D55E00", "black"), lty = c(1, 1, 2), pch = c(19, 19, NA), bty = "n", cex = 0.85)
  dev.off()
}
