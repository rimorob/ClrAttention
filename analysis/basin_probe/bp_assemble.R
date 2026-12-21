#!/usr/bin/env Rscript
# Basin reliability probe: read-outs, gate, summary csv, figure, caption (docs/plans/basin_reliability_probe_plan.md). Truth-free. Reads only the per-arm outputs of bp_run.R.
suppressPackageStartupMessages(source("analysis/basin_probe/bp_lib.R"))
OUT <- BP$out; rd <- function(n, ds) utils::read.csv(file.path(OUT, sprintf("%s_%s.csv", n, ds)), stringsAsFactors = FALSE)
spear <- function(x, y) suppressWarnings(stats::cor(x, y, method = "spearman", use = "complete.obs"))
qs <- function(v) stats::quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95), type = 7, names = FALSE)
rows <- list(); fig <- list()
for (ds in BP$dss) {
  F <- rd("b_full", ds); H <- rd("b_half", ds); Pm <- rd("b_perm", ds); PI <- rd("pi_info", ds); G <- nrow(F)
  # (a) split-half
  r <- spear(H$b_h1, H$b_h2); rsb <- 2 * r / (1 + r); nboth <- sum(is.finite(H$b_h1) & is.finite(H$b_h2))
  # (b) permuted band
  pv <- unlist(Pm[, c("b_p1", "b_p2", "b_p3")]); pv <- pv[is.finite(pv)]; band <- stats::quantile(pv, c(0.05, 0.95), type = 7, names = FALSE)
  fb <- F$b[is.finite(F$b)]; share <- mean(fb < band[1] | fb > band[2]); share_perm <- mean(pv < band[1] | pv > band[2])
  share_above <- mean(fb > band[2]); share_below <- mean(fb < band[1])
  # (c) partial Spearman, log b given row maximum
  cc <- function(pi) { ok <- is.finite(F$b) & is.finite(pi) & pi > BP$pi_floor & is.finite(F$rowmax); bp_partial_spearman(log(F$b[ok]), log(pi[ok]), F$rowmax[ok]) }
  cu <- cc(F$pi_unit); cl <- cc(F$pi_local)
  # descriptive: b2 from the pooled permuted tails
  sc <- readRDS(file.path(BP$cache, sprintf("sc200_%s.rds", ds))); tails <- lapply(BP$perm_seeds, function(s) readRDS(file.path(BP$cache, sprintf("tail_%s_p%d.rds", ds, s))))
  q99 <- bp_q_from_tails(tails, G); b2 <- rowSums(sc > q99, na.rm = TRUE); okb <- is.finite(F$b)
  fq <- qs(fb); pq <- qs(pv)
  cnt <- function(cause) c(sum(cause == "fewer_than_5"), sum(cause == "flat"), sum(cause == "no_elbow"))
  c1 <- cnt(H$cause_h1); c2 <- cnt(H$cause_h2); cf <- cnt(F$cause); cp <- cnt(unlist(Pm[, c("cause_p1", "cause_p2", "cause_p3")]))
  gate_a <- is.finite(rsb) && rsb >= 0.5; gate_b <- share >= 0.4; gate_cu <- abs(cu["partial"]) >= 0.3; gate_cl <- abs(cl["partial"]) >= 0.3
  rows[[ds]] <- data.frame(dataset = ds, genes = G, n_experiments_full = NA_integer_,
    split_half_spearman = r, split_half_corrected = rsb, n_genes_split_half = nboth,
    band_lo_5th = band[1], band_hi_95th = band[2], share_full_outside_band = share, share_above_band = share_above, share_below_band = share_below, share_permuted_outside_band = share_perm,
    partial_spearman_unit = cu["partial"], plain_spearman_unit = cu["plain"], n_partial_unit = cu["n"], partial_spearman_local = cl["partial"], plain_spearman_local = cl["plain"], n_partial_local = cl["n"],
    gate_split_half = gate_a, gate_outside_band = gate_b, gate_partial_unit = gate_cu, gate_partial_local = gate_cl,
    gate_pass_both_operators = gate_a && gate_b && gate_cu && gate_cl, gate_pass_either_operator = gate_a && gate_b && (gate_cu || gate_cl),
    b_full_p05 = fq[1], b_full_p25 = fq[2], b_full_median = fq[3], b_full_p75 = fq[4], b_full_p95 = fq[5], b_perm_p05 = pq[1], b_perm_p25 = pq[2], b_perm_median = pq[3], b_perm_p75 = pq[4], b_perm_p95 = pq[5],
    spearman_b_eff_unit = spear(F$b, F$eff_unit),
    b2_median = stats::median(b2), b2_p05 = qs(b2)[1], b2_p95 = qs(b2)[5], b2_share_zero = mean(b2 == 0), spearman_b_b2 = spear(F$b, b2),
    missing_full_few = cf[1], missing_full_flat = cf[2], missing_full_noelbow = cf[3], missing_half1_few = c1[1], missing_half1_flat = c1[2], missing_half1_noelbow = c1[3],
    missing_half2_few = c2[1], missing_half2_flat = c2[2], missing_half2_noelbow = c2[3], missing_perm_few = cp[1], missing_perm_flat = cp[2], missing_perm_noelbow = cp[3],
    pi_unit_squarings = PI$iters[PI$op == "unit"], pi_unit_converged = PI$converged[PI$op == "unit"], pi_unit_residual = PI$residual[PI$op == "unit"], pi_unit_at_or_below_floor = PI$n_at_or_below_floor[PI$op == "unit"],
    pi_local_squarings = PI$iters[PI$op == "local"], pi_local_converged = PI$converged[PI$op == "local"], pi_local_residual = PI$residual[PI$op == "local"], pi_local_at_or_below_floor = PI$n_at_or_below_floor[PI$op == "local"],
    stringsAsFactors = FALSE)
  # run records
  rr <- do.call(rbind, lapply(c("full", "half", "perm"), function(a) rd(sprintf("run_%s", a), ds)))
  rows[[ds]]$wall_s_full <- rr$wall_s[rr$arm == "full"]; rows[[ds]]$wall_s_half <- rr$wall_s[rr$arm == "half"]; rows[[ds]]$wall_s_perm <- rr$wall_s[rr$arm == "perm"]
  rows[[ds]]$peak_gb_full <- rr$peak_rss_gb[rr$arm == "full"]; rows[[ds]]$peak_gb_half <- rr$peak_rss_gb[rr$arm == "half"]; rows[[ds]]$peak_gb_perm <- rr$peak_rss_gb[rr$arm == "perm"]
  nh <- utils::read.csv(file.path(OUT, sprintf("halves_%s.csv", ds))); rows[[ds]]$n_experiments_full <- nrow(nh)
  fig[[ds]] <- list(H = H, fb = fb, pv = pv, band = band, r = r, rsb = rsb, share = share)
  bp_wcsv(data.frame(gene = F$gene, b2 = b2, q99_permuted = q99), file.path(OUT, sprintf("b2_%s.csv", ds)))
}
S <- do.call(rbind, rows); bp_wcsv(S, file.path(OUT, "summary.csv")); print(t(S), quote = FALSE)

## ---- figure: row 1 half 1 vs half 2 (log scale), row 2 full vs permuted histograms
okabe <- c(blue = "#0072B2", orange = "#E69F00", grey = "#999999"); nm <- c(m3d = "E. coli, M3D", ecomac = "E. coli, EcoMAC", k562 = "Human, K562", hepg2 = "Human, HepG2")
png(file.path(OUT, "basin_probe.png"), width = 15, height = 7.6, units = "in", res = 150); par(mfrow = c(2, 4), mar = c(4.6, 4.8, 3.2, 1), oma = c(0, 0, 0, 0), cex.lab = 1.1, cex.axis = 1)
set.seed(1); ticks <- c(5, 10, 20, 50, 100, 200)
for (ds in BP$dss) { f <- fig[[ds]]; x <- f$H$b_h1; y <- f$H$b_h2; ok <- is.finite(x) & is.finite(y); jx <- exp(log(x[ok]) + runif(sum(ok), -0.03, 0.03)); jy <- exp(log(y[ok]) + runif(sum(ok), -0.03, 0.03))
  plot(jx, jy, log = "xy", pch = 16, cex = 0.45, col = adjustcolor(okabe["blue"], 0.35), xlim = c(2, 200), ylim = c(2, 200), axes = FALSE, xlab = "Neighbourhood size in half 1 of the experiments", ylab = "Neighbourhood size in half 2", main = nm[ds], font.main = 1, cex.main = 1.3)
  axis(1, ticks); axis(2, ticks, las = 1); box(col = "grey60"); abline(0, 1, col = okabe["grey"], lty = 2)
  legend("topleft", bty = "n", cex = 1, legend = sprintf("rank correlation %.2f, corrected %.2f", f$r, f$rsb)) }
for (ds in BP$dss) { f <- fig[[ds]]; brk <- seq(log2(2), log2(200) + 0.25, by = 0.25); hf <- hist(log2(f$fb), breaks = brk, plot = FALSE); hp <- hist(log2(f$pv), breaks = brk, plot = FALSE)
  plot(NA, xlim = range(brk), ylim = c(0, max(hf$counts / length(f$fb), hp$counts / length(f$pv)) * 1.12), axes = FALSE, xlab = "Neighbourhood size (number of top candidates before the elbow)", ylab = "Share of genes per bin")
  rect(log2(f$band[1]), 0, log2(f$band[2]), 1, col = adjustcolor(okabe["orange"], 0.12), border = NA)
  lines(rep(hf$breaks, each = 2)[-c(1, 2 * length(hf$breaks))], rep(hf$counts / length(f$fb), each = 2), type = "l", col = okabe["blue"], lwd = 2.4)
  lines(rep(hp$breaks, each = 2)[-c(1, 2 * length(hp$breaks))], rep(hp$counts / length(f$pv), each = 2), type = "l", col = okabe["orange"], lwd = 2.4, lty = 5)
  axis(1, log2(ticks), ticks); axis(2, las = 1); box(col = "grey60")
  legend("topright", bty = "n", cex = 0.95, lwd = 2.4, lty = c(1, 5), col = okabe[c("blue", "orange")], legend = c("real data", "gene-by-gene shuffled"))
  mtext(sprintf("%.0f%% of real genes outside the shaded 5th to 95th band of shuffled data (chance: 10%%)", 100 * f$share), side = 3, line = 0.2, cex = 0.72) }
dev.off()
cat("# Figure caption\n\nbasin_probe.png. Neighbourhood size (\"basin\") of a gene = the position of the elbow (largest drop below the straight line from the best to the last of up to 200 positive candidate scores) in its sorted first-CLR scores (CLR: context likelihood of relatedness). Top row: the size of every gene computed independently from two halves of the experiments (M3D: whole laboratories, balanced by experiment count; EcoMAC: random within each array platform; K562 and HepG2: random halves of the cells); both axes logarithmic, dashed line = equal sizes, rank correlation (Spearman) and its Spearman-Brown corrected value (2r/(1+r)) printed. Bottom row: histograms of the size from the full data (solid blue) and from three gene-by-gene shuffles of the same data (dashed orange; each gene's values shuffled across experiments, which destroys all relationships between genes); the shaded band is the 5th to 95th percentile of the shuffled sizes pooled over genes and shuffles; the title line gives the share of real genes outside it (about 10% expected if real and shuffled data look alike). Colours: Okabe-Ito blue and orange (colour-blind safe); line style also differs. No truth set is used.\n", file = file.path(OUT, "basin_probe_caption.md"))
cat("assembled\n")
