#!/usr/bin/env Rscript
# results/dial_pilots/pilots.png: one panel per pilot (plain-word labels). Reads only the tables written by the assemble scripts.
out <- "results/dial_pilots"; rd <- function(f) utils::read.csv(file.path(out, f), stringsAsFactors = FALSE)
p1 <- rd("pilot1_shortfall.csv"); p2 <- rd("pilot2_intervals.csv"); p3 <- rd("pilot3_summary.csv"); p4 <- rd("pilot4_seed_table.csv")
col <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73", red = "#D55E00", grey = "#7F7F7F"); dn <- c(m3d = "M3D", ecomac = "EcoMAC", k562 = "K562", hepg2 = "HepG2")
grDevices::png(file.path(out, "pilots.png"), width = 2100, height = 1300, res = 150); op <- par(mfrow = c(2, 3), mar = c(5, 5.2, 3.2, 1), cex.axis = 0.9, cex.lab = 1, cex.main = 1)
## 1: shortfall by dataset (maximum over the frontier points, ladder and unit temperature)
dsn <- c("m3d", "ecomac", "k562", "hepg2"); pr <- p1[p1$in_primary_set, ]
mx <- sapply(dsn, function(d) max(pr$shortfall_ladder_pct[pr$dataset == d])); mu <- sapply(dsn, function(d) max(pr$shortfall_unit_temperature_pct[pr$dataset == d]))
b <- barplot(rbind(mx, mu), beside = TRUE, names.arg = dn[dsn], col = c(col[["blue"]], col[["orange"]]), ylim = c(0, 11.5), ylab = "Worst shortfall against the frontier (percent)", main = "1. Does one dial reach the frontier?")
abline(h = 7, lty = 2, col = col[["red"]], lwd = 1.5); text(par("usr")[2], 7.3, "kill line: 7 percent", adj = c(1, 0), col = col[["red"]], cex = 0.85)
legend("topleft", fill = c(col[["blue"]], col[["orange"]]), legend = c("best of the 13 temperatures", "unit temperature only"), bty = "n", cex = 0.85); text(b[1, ], mx + 0.5, sprintf("%.1f", mx), cex = 0.8); text(b[2, ], mu + 0.5, sprintf("%.1f", mu), cex = 0.8)
## 2: intervals in octaves
lab <- c("effective partners\nat unit temperature", "walk depth\nof the edge rule"); w <- matrix(p2$width_octaves, nrow = 2, dimnames = list(c("m3d", "ecomac"), NULL))   # rows of p2: per dataset (a), (b)
w <- rbind(p2$width_octaves[p2$dataset == "m3d"], p2$width_octaves[p2$dataset == "ecomac"])
b <- barplot(w, beside = TRUE, names.arg = lab, col = c(col[["blue"]], col[["green"]]), ylim = c(0, 3.2), ylab = "5th to 95th percentile interval (octaves)", main = "2. Stability under resampling of blocks")
abline(h = 2, lty = 2, col = col[["red"]], lwd = 1.5); text(par("usr")[2], 2.06, "kill line: 2 octaves (factor 4)", adj = c(1, 0), col = col[["red"]], cex = 0.85)
legend("topleft", inset = c(0, 0.02), fill = c(col[["blue"]], col[["green"]]), legend = c("M3D (laboratory blocks)", "EcoMAC (platform blocks)"), bty = "n", cex = 0.85); text(b, w + 0.08, sprintf("%.2f", w), cex = 0.8)
## 3: share returning no structure
m <- rbind(p3$share_no_structure_primary, p3$share_no_structure_vs_registered_edge_max, p3$share_no_structure_vs_registered_edge_mean) * 100; colnames(m) <- c("M3D", "EcoMAC")[match(p3$dataset, c("m3d", "ecomac"))]
b <- barplot(m, beside = TRUE, col = c(col[["blue"]], col[["orange"]], col[["grey"]]), ylim = c(0, 135), ylab = "Permuted copies returning no structure (percent)", main = "3. Is the edge rule calibrated under the null?")
abline(h = 95, lty = 2, col = col[["red"]], lwd = 1.5); text(par("usr")[2], 97, "kill line: 95 percent", adj = c(1, 0), col = col[["red"]], cex = 0.85); text(b, m - 5, sprintf("%.0f", m), cex = 0.8, col = "white")
legend("topright", fill = c(col[["blue"]], col[["orange"]], col[["grey"]]), bty = "n", cex = 0.78, legend = c("vs largest of the other 19 (the kill test)", "vs largest of the registered 10", "vs mean of the registered 10"))
## 4: best temperature per read-out per seed
for (n in c(466, 2198)) { z <- p4[p4$n == n, ]; plot(NA, xlim = c(0.5, 10.5), ylim = c(-0.5, 2.6), xlab = "Simulation seed", ylab = "Best temperature (log2, 0 = unit temperature)", main = sprintf("4. Planted simulation, %d experiments:\nbest temperature per seed", n), xaxt = "n"); axis(1, 1:10)
  abline(h = 0, col = "grey85"); segments(z$seed, z$best_log2_tau_direct_edge, z$seed, z$best_log2_tau_comembership, col = "grey70")
  points(z$seed - 0.1, z$best_log2_tau_direct_edge, pch = 19, col = col[["blue"]], cex = 1.3); points(z$seed + 0.1, z$best_log2_tau_comembership, pch = 17, col = col[["orange"]], cex = 1.3)
  if (n == 466) legend("topleft", pch = c(19, 17), col = c(col[["blue"]], col[["orange"]]), legend = c("direct edges (hub stars)", "same-group pairs (cliques and modules)"), bty = "n", cex = 0.8)
  text(10.4, -0.4, sprintf("direct edges one octave or more below group pairs:\n%d of 10 seeds (kill if fewer than 8)", sum(z$separates_primary)), adj = 1, cex = 0.75) }
## 5: unit temperature's score relative to the best of the 13 temperatures (every seed one dot)
plot(NA, xlim = c(0.5, 4.5), ylim = c(0.7, 1.02), xaxt = "n", xlab = "", ylab = "Score relative to the best of the 13 temperatures", main = "4. Planted simulation: unit temperature vs best")
axis(1, 1:4, labels = c("direct edges\n466", "direct edges\n2198", "same-group\n466", "same-group\n2198"), padj = 0.5, cex.axis = 0.8); abline(h = 0.9, lty = 2, col = col[["red"]]); text(0.55, 0.91, "within 10 percent", adj = c(0, 0), col = col[["red"]], cex = 0.8)
set.seed(1); k <- 0; for (ro in c("direct_edge", "comembership")) for (n in c(466, 2198)) { k <- k + 1; z <- p4[p4$n == n, ]; points(k + runif(10, -0.15, 0.15), z[[paste0("unit_over_best_", ro)]], pch = 19, col = col[["blue"]], cex = 1.1)
  points(k + 0.3, median(z[[paste0("CLR_over_best_", ro)]]), pch = 4, col = col[["grey"]], cex = 1.3) }
legend("bottomleft", pch = c(19, 4), col = c(col[["blue"]], col[["grey"]]), bty = "n", cex = 0.8, legend = c("unit temperature (one dot per seed)", "CLR (median over seeds)"))
dev.off()
