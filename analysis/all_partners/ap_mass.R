#!/usr/bin/env Rscript
# How much softmax probability lies outside a gene's top 50 partners if every other gene is a partner? Label-free.
# Signed Stouffer first score; unit width, and the width that gives 10 effective partners over all genes.
#   Rscript analysis/all_partners/ap_mass.R
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
out <- "results/all_partners"; dir.create(out, recursive = TRUE, showWarnings = FALSE); res <- list()
one <- function(s, tau) {   # s: scores of one gene to all others
  w <- exp((s - max(s)) / tau); p <- w / sum(w); top <- order(s, decreasing = TRUE)[1:50]
  c(outside = sum(p[-top]), eff_all = exp(-sum(p * log(pmax(p, 1e-300)))), best = max(s),
    background = log(sum(exp(s[-top]))))   # the single score that would weigh as much as everything outside the top 50
}
width_for <- function(s, keff = 10) {
  f <- function(lt) { w <- exp((s - max(s)) / exp(lt)); p <- w / sum(w); -sum(p * log(pmax(p, 1e-300))) - log(keff) }
  exp(uniroot(f, c(log(1e-3), log(100)), tol = 1e-6)$root)
}
for (ds in c("m3d", "ecomac", "yeast", "kemmeren", "k562", "hepg2")) {
  D <- if (ds %in% c("m3d", "ecomac")) hc_data(ds, 0L, FALSE) else wl_load(ds); X <- D$X; rm(D)
  f <- gl_fit(X, 16L); S <- gl_unclipped_clr(f$mi); f$release(); rm(X, f); G <- nrow(S)
  u <- t(vapply(seq_len(G), function(i) one(S[i, -i], 1), numeric(4)))
  l <- t(vapply(seq_len(G), function(i) { s <- S[i, -i]; tau <- width_for(s); c(one(s, tau)["outside"], width = tau) }, numeric(2)))
  d <- cut(rank(u[, "best"], ties.method = "first"), c(0, G / 10, 9 * G / 10, G), labels = c("weakest", "middle", "strongest"))
  res[[ds]] <- data.frame(dataset = ds, genes = G, score_sd = stats::sd(S[upper.tri(S)]), best_score_median = median(u[, "best"]),
    outside_q25 = unname(quantile(u[, "outside"], .25)), outside_median = median(u[, "outside"]), outside_q75 = unname(quantile(u[, "outside"], .75)),
    share_genes_over_half_outside = mean(u[, "outside"] > 0.5), outside_median_weakest10 = median(u[d == "weakest", "outside"]),
    outside_median_strongest10 = median(u[d == "strongest", "outside"]), effective_partners_median = median(u[, "eff_all"]),
    background_as_score_median = median(u[, "background"]), local_width_outside_median = median(l[, "outside"]), local_width_median = median(l[, "width"]))
  print(res[[ds]], row.names = FALSE); utils::write.csv(do.call(rbind, res), file.path(out, "mass_outside_top50.csv"), row.names = FALSE)
  rm(S, u, l); invisible(gc())
}
