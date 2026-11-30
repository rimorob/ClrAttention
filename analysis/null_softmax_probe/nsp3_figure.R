#!/usr/bin/env Rscript
# One PNG per dataset (part 3): effective-partner distributions (ECDF over genes, log x) of the C1, C2, G0, Q0 variants against Q-comb, X-comb, local (10) and V2.
# Left: second step comb; right: second step stou. Solid = plain softmax (a), dashed = null slot (b). Reads results/null_softmax_probe/part3/per_gene_<ds>.csv.
out <- "results/null_softmax_probe/part3"
cols <- c("C1" = "#0072B2", "C2" = "#56B4E9", "G0" = "#D55E00", "Q0" = "#CC79A7"); refc <- c("Q-comb" = "#009E73", "X-comb" = "#E69F00")
for (ds in c("m3d", "ecomac")) {
  fl <- file.path(out, sprintf("per_gene_%s.csv", ds)); if (!file.exists(fl)) next
  d <- read.csv(fl, check.names = FALSE); d <- d[d$has_candidate, ]
  png(file.path(out, sprintf("effective_partners_distributions_%s.png", ds)), width = 2300, height = 900, res = 150)
  layout(matrix(1:3, 1), widths = c(1, 1, 0.42)); par(mar = c(4.5, 4.5, 3, 1))
  ec <- function(x, col, lty, lwd) { x <- sort(x[is.finite(x)]); lines(c(1, x, 50), c(0, seq_along(x) / length(x), 1), type = "s", col = col, lty = lty, lwd = lwd) }
  for (fm in c("comb", "stou")) {
    plot(NA, xlim = c(1, 50), ylim = c(0, 1), log = "x", xlab = "effective partners per gene, exp(entropy) of the full row (log scale)", ylab = "share of genes with effective partners at most x",
         main = sprintf("%s, second step: %s", toupper(ds), fm), cex.main = 1.0, las = 1); grid(col = "grey88", lty = 1)
    for (k in names(cols)) for (cv in c("a", "b")) { nm <- paste0(k, "-", fm, "-", cv, "_eff"); if (nm %in% names(d)) ec(d[[nm]], cols[[k]], if (cv == "a") 1 else 2, 2) }
    for (k in names(refc)) { nm <- paste0(k, "-a_eff"); if (nm %in% names(d)) ec(d[[nm]], refc[[k]], 1, 1.5) }
    ec(d$local, "black", 1, 3); ec(d$V2, "grey45", 1, 3)
  }
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c(names(cols), names(refc), "local", "V2"), col = c(cols, refc, "black", "grey45"), lty = 1, lwd = c(rep(2, 4), 1.5, 1.5, 3, 3), bty = "n", cex = 1.1,
         title = "solid: plain softmax (a)\ndashed: null slot (b)\nQ-comb, X-comb: part 2\n(plain softmax only)\nG0 dashed: odds cap 1e300 reached,\nsteps = tied capped candidates", title.cex = 0.95)
  dev.off()
}
