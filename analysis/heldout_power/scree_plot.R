# Scree plot of methods: pooled log(Q / Q of CLR 2007) with its 95% interval, methods in rank order, one small dot per dataset.
# Usage: Rscript analysis/heldout_power/scree_plot.R estimates.csv out_prefix "title" "subtitle"
# estimates.csv: method, role (primary | other), dataset, est (log ratio), var (within-dataset variance: regulators + profiles). Pooling as in docs/plans/heldout_plan_DRAFT.md section 6.
a <- commandArgs(TRUE); x <- read.csv(a[1]); bp <- readLines("analysis/battery_power/bpw_sim.R"); i <- grep("^reml_vec <- ", bp); j <- grep("^pool <- ", bp); eval(parse(text = bp[i:(j + 6)]))
p <- do.call(rbind, lapply(split(x, x$method), function(d) { r <- pool(matrix(d$est, 1), d$var); k <- nrow(d); t <- r$mu / r$se_hksj; h <- qt(.975, k - 1) * r$se_hksj
  data.frame(method = d$method[1], role = d$role[1], datasets = k, pooled = r$mu, lo = r$mu - h, hi = r$mu + h, t = t, p_one_sided = pt(t, k - 1, lower.tail = FALSE), spread = sqrt(r$tau2), ratio = exp(r$mu)) }))
p <- p[order(-p$pooled), ]; write.csv(p, paste0(a[2], ".csv"), row.names = FALSE); print(p, digits = 3, row.names = FALSE)
draw <- function() {
  ink <- "#191919"; mut <- "#666666"; blue <- "#257de0"; gr <- "#8a8a8a"; n <- nrow(p); yl <- range(0, p$lo, p$hi, x$est); yl <- yl + c(-.04, .06) * diff(yl)
  par(mar = c(4.6, 5.2, 5.6, 1.2), family = "sans", col.axis = mut, las = 1); plot(NA, xlim = c(.5, n + .5), ylim = yl, axes = FALSE, xlab = "", ylab = "")
  tk <- c(-.5, -.25, -.1, 0, .1, .25, .5, .75, 1, 1.5); tk <- tk[log1p(tk) >= yl[1] & log1p(tk) <= yl[2]]; abline(h = log1p(tk[tk != 0]), col = "#e6e6e6", lwd = 1); axis(2, log1p(tk), ifelse(tk == 0, "0%", sprintf("%+d%%", round(100 * tk))), tick = FALSE, line = -.6, cex.axis = .9)
  abline(h = 0, col = mut, lwd = 1.5, lty = c(6, 4)); text(n + .5, 0, "CLR 2007", adj = c(1, 1.5), cex = .85, col = mut)
  lines(1:n, p$pooled, col = "#bdbdbd", lwd = 2); set.seed(1)
  for (r in 1:n) { c0 <- if (p$role[r] == "primary") blue else gr; d <- x[x$method == p$method[r], ]; points(r + .16 + seq(0, .16, length.out = nrow(d)), d$est, pch = 16, cex = .55, col = "#a8a8a8")
    segments(r, p$lo[r], r, p$hi[r], col = c0, lwd = 2); points(r, p$pooled[r], pch = 21, bg = c0, col = "white", cex = 2.1, lwd = 2); text(r - .07, p$pooled[r] + .055 * diff(yl), sprintf("%+.0f%%", 100 * (p$ratio[r] - 1)), adj = c(1, .5), cex = .95, col = ink, font = 2)
    mtext(paste(strwrap(p$method[r], 17), collapse = "\n"), 1, line = 1.1, at = r, cex = .88, col = ink, padj = .5); mtext(sprintf("t = %.1f", p$t[r]), 1, line = 2.9, at = r, cex = .8, col = mut) }
  mtext("Score relative to CLR 2007", 2, line = 3.7, las = 0, cex = .95, col = mut); mtext(a[3], 3, line = 3.9, adj = 0, cex = 1.15, font = 2, col = ink); mtext(a[4], 3, line = 2.7, adj = 0, cex = .85, col = mut)
  par(xpd = NA); legend(.35, yl[2] + .115 * diff(yl), horiz = TRUE, bty = "n", pch = 16, pt.cex = c(1.5, 1.5, .7), col = c(blue, gr, "#a8a8a8"), legend = c("main methods", "other methods", "single datasets"), text.col = mut, cex = .85) }
png(paste0(a[2], ".png"), 2100, 1400, res = 220); draw(); invisible(dev.off()); pdf(paste0(a[2], ".pdf"), 9.5, 6.4); draw(); invisible(dev.off())
