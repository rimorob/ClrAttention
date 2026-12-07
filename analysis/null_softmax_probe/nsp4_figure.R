#!/usr/bin/env Rscript
# Part 4: one PNG per dataset (effective-partner ECDFs of the R, E and H arms against local and V2; k* distributions observed vs held-out permutation) and the arm gate table.
#   Rscript analysis/null_softmax_probe/nsp4_figure.R [dir] [tag]       reads <dir>/per_gene_<ds><tag>.csv and effective_partners_<ds><tag>.csv
a <- commandArgs(TRUE); out <- if (length(a) >= 1) a[1] else "results/null_softmax_probe/part4"; tag <- if (length(a) >= 2) a[2] else ""
dss <- c("m3d", "ecomac"); cols <- c("R-glob" = "#0072B2", "R-row" = "#56B4E9", "E" = "#D55E00", "H-E" = "#CC79A7", "H-R" = "#009E73", "H-G" = "#E69F00")
for (ds in dss) {
  fl <- file.path(out, sprintf("per_gene_%s%s.csv", ds, tag)); if (!file.exists(fl)) next
  d <- read.csv(fl, check.names = FALSE); d <- d[d$has_candidate, ]
  png(file.path(out, sprintf("effective_partners_distributions_%s%s.png", ds, tag)), width = 2400, height = 900, res = 150)
  layout(matrix(1:4, 1), widths = c(1, 1, 1, 0.42)); par(mar = c(4.5, 4.5, 3, 1))
  ec <- function(x, col, lty, lwd) { x <- sort(x[is.finite(x)]); if (length(x)) lines(c(1, x, 50), c(0, seq_along(x) / length(x), 1), type = "s", col = col, lty = lty, lwd = lwd) }
  base <- function(main) { plot(NA, xlim = c(1, 50), ylim = c(0, 1), log = "x", xlab = "effective partners per gene, exp(entropy) of the row (log scale)", ylab = "share of genes with effective partners at most x", main = main, cex.main = 1.0, las = 1); grid(col = "grey88", lty = 1) }
  base(sprintf("%s: R and E arms (a solid, b dashed, c dotted)", toupper(ds)))
  for (k in c("R-glob", "R-row", "E")) for (cv in c("a", "b", "c")) ec(d[[paste0(k, "-", cv, "_eff")]], cols[[k]], c(a = 1, b = 2, c = 3)[[cv]], 2)
  ec(d$local, "black", 1, 3); ec(d$V2, "grey45", 1, 3)
  base(sprintf("%s: H arm sets (d solid, e dashed)", toupper(ds)))
  for (k in c("H-E", "H-R", "H-G")) { ec(d[[paste0(k, "-d_eff")]], cols[[k]], 1, 2); ec(d[[paste0(k, "-e_eff")]], cols[[k]], 2, 2) }
  ec(d$local, "black", 1, 3); ec(d$V2, "grey45", 1, 3)
  br <- seq(0, 3.4, by = 0.1)
  hh <- function(x) { h <- hist(log10(pmax(x, 0) + 1), breaks = br, plot = FALSE); h$counts / sum(h$counts) }
  plot(NA, xlim = c(0, 3.4), ylim = c(0, max(sapply(c("H-E", "H-R", "H-G"), function(k) max(hh(d[[paste0(k, "_kstar")]]), hh(d[[paste0(k, "_kstar_perm")]]))))), xlab = "k* + 1 (higher-criticism number of signal partners, log10)", ylab = "share of genes", main = "k*: observed solid, held-out permutation dashed", cex.main = 1.0, las = 1, xaxt = "n")
  axis(1, at = log10(c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2500)), labels = c(0, 1, 4, 9, 19, 49, 99, 199, 499, 999, 2499)); abline(v = log10(51), col = "grey60", lty = 3); grid(col = "grey88", lty = 1)
  for (k in c("H-E", "H-R", "H-G")) { lines(br[-1] - 0.05, hh(d[[paste0(k, "_kstar")]]), col = cols[[k]], lwd = 2); lines(br[-1] - 0.05, hh(d[[paste0(k, "_kstar_perm")]]), col = cols[[k]], lwd = 2, lty = 2) }
  par(mar = c(0, 0, 0, 0)); plot.new()
  legend("center", legend = c(names(cols), "local (10)", "V2"), col = c(cols, "black", "grey45"), lty = 1, lwd = c(rep(2, 6), 3, 3), bty = "n", cex = 1.1,
         title = "(a) plain softmax\n(b) null slot\n(c) no softmax, w = 1 - x\n(d) adaptive set, uniform\n(e) set weighted 1 - lfdr\ndotted vertical: k* = 50 cap", title.cex = 0.95)
  dev.off()
}
# arm gate across datasets (fixed in the plan): median effective partners in [2, 40]; share < 1.5 at most 0.25; (b) share self mass > 0.5 and (c) share S_i < 1 in [0.05, 0.6]
E <- lapply(dss, function(ds) { f <- file.path(out, sprintf("effective_partners_%s%s.csv", ds, tag)); if (file.exists(f)) read.csv(f, check.names = FALSE) else NULL }); names(E) <- dss
if (all(!vapply(E, is.null, TRUE))) {
  arms <- E[[1]]$variant[!E[[1]]$variant %in% c("local", "V2")]
  g <- do.call(rbind, lapply(arms, function(v) { r <- lapply(E, function(e) e[e$variant == v, ]); cv <- sub(".*-", "", v)
    abst <- vapply(r, function(x) if (cv == "b") x$share_self_gt_0.5 else if (cv == "c") x$share_S_lt_1 else NA_real_, 0)
    c1 <- vapply(r, function(x) x$median >= 2 && x$median <= 40, TRUE); c2 <- vapply(r, function(x) x$share_eff_lt_1.5 <= 0.25, TRUE)
    c3 <- if (cv %in% c("b", "c")) abst >= 0.05 & abst <= 0.6 else rep(TRUE, 2)
    data.frame(arm = v, median_m3d = r[[1]]$median, median_ecomac = r[[2]]$median, share_lt_1.5_m3d = r[[1]]$share_eff_lt_1.5, share_lt_1.5_ecomac = r[[2]]$share_eff_lt_1.5,
               abstain_share_m3d = abst[1], abstain_share_ecomac = abst[2], pass_median = all(c1), pass_share_lt_1.5 = all(c2), pass_abstention = all(c3), passes_gate = all(c1) & all(c2) & all(c3)) }))
  write.csv(g, file.path(out, sprintf("gate_arms%s.csv", tag)), row.names = FALSE); print(g, digits = 3, row.names = FALSE)
  cat("arms that pass:", paste(g$arm[g$passes_gate], collapse = ", "), "\n")
}
