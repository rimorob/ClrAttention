#!/usr/bin/env Rscript
# One PNG per dataset (part 2): effective-partner distributions (ECDF over genes, log x) of the Q/X variants against local (10) and V2.
# Left: registered candidates; right: smallest-p candidates; solid = plain softmax (a), dashed = null slot (b). Reads results/null_softmax_probe/part2/per_gene_<ds>.csv.
out <- "results/null_softmax_probe/part2"
cols <- c("Q-comb" = "#0072B2", "Q-stou" = "#56B4E9", "X-comb" = "#D55E00", "X-stou" = "#E69F00", "N" = "#009E73")
for (ds in c("m3d", "ecomac")) {
  d <- read.csv(file.path(out, sprintf("per_gene_%s.csv", ds)), check.names = FALSE); d <- d[d$has_candidate, ]
  png(file.path(out, sprintf("effective_partners_distributions_%s.png", ds)), width = 2300, height = 900, res = 150)
  layout(matrix(1:3, 1), widths = c(1, 1, 0.42)); par(mar = c(4.5, 4.5, 3, 1))
  for (cs in c("registered", "smallest-p")) {
    plot(NA, xlim = c(1, 50), ylim = c(0, 1), log = "x", xlab = "effective partners per gene, exp(entropy) of the full row (log scale)", ylab = "share of genes with effective partners at most x",
         main = sprintf("%s, candidates: %s", toupper(ds), if (cs == "registered") "registered top-50 positive s" else "50 smallest p of the calibration"), cex.main = 1.0, las = 1); grid(col = "grey88", lty = 1)
    for (k in names(cols)) for (cv in c("a", "b")) { nm <- paste0(k, if (cs == "smallest-p") "-cand" else "", "-", cv, "_eff"); if (!nm %in% names(d)) next
      x <- sort(d[[nm]][is.finite(d[[nm]])]); lines(c(1, x, 50), c(0, seq_along(x) / length(x), 1), type = "s", col = cols[[k]], lty = if (cv == "a") 1 else 2, lwd = 2) }
    for (v in c("local", "V2")) { x <- sort(d[[v]][is.finite(d[[v]])]); lines(c(1, x, 50), c(0, seq_along(x) / length(x), 1), type = "s", col = if (v == "local") "black" else "grey45", lwd = 3) }
  }
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c(names(cols), "local", "V2"), col = c(cols, "black", "grey45"), lty = 1, lwd = c(rep(2, 5), 3, 3), bty = "n", cex = 1.1,
         title = "solid: plain softmax (a)\ndashed: null slot (b)\nN: part-1 nominal normal\n(registered candidates only)", title.cex = 0.95)
  dev.off()
}
