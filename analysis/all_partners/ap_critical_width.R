#!/usr/bin/env Rscript
# Label-free. Critical width of a softmax over n independent normal scores with spread sigma (random energy model, Derrida 1981):
# w = sigma / sqrt(2 ln n). Wider: the background crowd holds the weight; narrower: the few best scores do. No tuned constant.
#   Rscript analysis/all_partners/ap_critical_width.R
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R"); out <- "results/all_partners/critical"; res <- list()
eff <- function(p) exp(-sum(p * log(pmax(p, 1e-300))))
for (ds in c("m3d", "ecomac", "yeast", "kemmeren", "k562", "hepg2")) {
  D <- if (ds %in% c("m3d", "ecomac")) hc_data(ds, 0L, FALSE) else wl_load(ds); X <- D$X; rm(D)
  f <- gl_fit(X, 12L); S <- gl_unclipped_clr(f$mi); f$release(); rm(X, f); G <- nrow(S); L <- sqrt(2 * log(G - 1))
  set.seed(1)
  R <- t(vapply(seq_len(G), function(i) { s <- S[i, -i]
    lower <- s[s < median(s)]; sg <- c(row = sd(s), robust = mad(s), lower = sqrt(mean((lower - median(s))^2)))
    o <- vapply(sg, function(g) { p <- exp((s - max(s)) / (g / L)); p <- p / sum(p); e <- sort(p, decreasing = TRUE); c(eff(p), 1 - sum(e[1:50])) }, numeric(2))
    z <- rnorm(G - 1); pn <- exp((z - max(z)) * L); c(sg / L, eff = o[1, ], outside = o[2, ], null_eff = eff(pn / sum(pn))) }, numeric(10)))
  q <- function(v) unname(quantile(v, c(.1, .5, .9)))
  for (k in c("row", "robust", "lower")) { e <- q(R[, paste0("eff.", k)]); w <- q(R[, k]); a <- paste0("outside.", k)
    res[[length(res) + 1L]] <- data.frame(dataset = ds, genes = G, spread = k, width_q10 = w[1], width_median = w[2], width_q90 = w[3], eff_q10 = e[1], eff_median = e[2], eff_q90 = e[3], share_below_1.5 = mean(R[, paste0("eff.", k)] < 1.5), outside_top50_median = median(R[, a]), null_eff_median = median(R[, "null_eff"])) }
  write.csv(do.call(rbind, res), file.path(out, "critical_width.csv"), row.names = FALSE); rm(S, R); invisible(gc())
}
