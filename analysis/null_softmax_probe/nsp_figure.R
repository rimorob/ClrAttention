#!/usr/bin/env Rscript
# One PNG: effective-partner distributions (ECDF over genes, log x) of the six null-calibrated variants against local and V2, M3D and EcoMAC. Reads results/null_softmax_probe/per_gene_<ds>.csv.
out <- "results/null_softmax_probe"; png(file.path(out, "effective_partners_distributions.png"), width = 2300, height = 900, res = 150)
cols <- c("N-a" = "#0072B2", "N-b" = "#56B4E9", "E-a" = "#D55E00", "E-b" = "#E69F00", "F-a" = "#009E73", "F-b" = "#CC79A7", local = "black", V2 = "grey45")
lty <- c("N-a" = 1, "N-b" = 2, "E-a" = 1, "E-b" = 2, "F-a" = 1, "F-b" = 2, local = 1, V2 = 1); lwd <- c(rep(2, 6), 3, 3)
layout(matrix(1:3, 1), widths = c(1, 1, 0.45)); par(mar = c(4.5, 4.5, 3, 1))
for (ds in c("m3d", "ecomac")) {
  d <- read.csv(file.path(out, sprintf("per_gene_%s.csv", ds))); d <- d[d$has_candidate, ]
  plot(NA, xlim = c(1, 50), ylim = c(0, 1), log = "x", xlab = "effective partners per gene, exp(entropy) of the full row (log scale)", ylab = "share of genes with effective partners at most x", main = toupper(ds), cex.main = 1.1, las = 1)
  grid(col = "grey88", lty = 1)
  for (v in names(cols)) { x <- d[[if (v %in% c("local", "V2")) v else paste0(gsub("-", ".", v), "_eff")]]; x <- sort(x[is.finite(x)]); lines(c(1, x, 50), c(0, seq_along(x) / length(x), 1), type = "s", col = cols[[v]], lty = lty[[v]], lwd = lwd[[match(v, names(cols))]]) }
}
par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", legend = names(cols), col = cols, lty = lty, lwd = lwd, bty = "n", cex = 1.1, title = "solid: plain softmax (a)\ndashed: null slot (b)\nN nominal, E empirical null,\nF local fdr", title.cex = 0.95)
dev.off()
