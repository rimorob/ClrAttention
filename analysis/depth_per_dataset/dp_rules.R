#!/usr/bin/env Rscript
# Stage B depth choices from the label-free quantities only (amendments 3, 5, 6, 7). Reads no truth and no score: split_*.csv, edge_*.csv, sinks_*.csv.
#   Rscript analysis/depth_per_dataset/dp_rules.R
source("analysis/depth_per_dataset/dp_lib.R"); out <- DP$out; dp <- DP$depths
grid <- function(x) dp[vapply(x, function(v) which.min(abs(log(dp) - log(v))), 1L)]   # nearest on the log scale; ties to the smaller
sinks <- do.call(rbind, lapply(DP$ds, function(d) utils::read.csv(file.path(out, sprintf("sinks_%s.csv", d)))))
capf <- function(ds, op) if (op == "local") max(dp) else { s <- sinks[sinks$dataset == ds & sinks$op == op, ]; s$t[which.max(s$median_perplexity)] }
rows <- list(); persplit <- list()
add <- function(ds, op, rule, raw, t_uncapped, t) rows[[length(rows) + 1L]] <<- data.frame(dataset = ds, op = op, rule = rule, raw = raw, t_uncapped = t_uncapped, t = t, cap = capf(ds, op))
crit <- c(heldout = "ap_mass", reproducibility = "C2_adj", likelihood = "C3")
for (ds in DP$ds) {
  fs <- file.path(out, sprintf("split_%s_%02d.csv", ds, seq_len(DP$nsplit))); stopifnot(all(file.exists(fs))); S <- do.call(rbind, lapply(fs, utils::read.csv))
  for (op in DP$ops) for (rule in names(crit)) {
    one <- function(cap) vapply(seq_len(DP$nsplit), function(s) { best <- vapply(1:2, function(d) { x <- S[S$split == s & S$direction == d & S$op == op & S$t <= cap, ]; x$t[which.max(x[[crit[[rule]]]])] }, 0); exp(mean(log(best))) }, 0)
    a <- one(capf(ds, op)); b <- one(max(dp)); add(ds, op, rule, stats::median(a), grid(stats::median(b)), grid(stats::median(a)))
    persplit[[length(persplit) + 1L]] <- data.frame(dataset = ds, op = op, rule = rule, split = seq_len(DP$nsplit), t_split = a, t_split_uncapped = b) }
}
E <- do.call(rbind, lapply(DP$ds, function(d) utils::read.csv(file.path(out, sprintf("edge_%s.csv", d)))))
for (op in DP$ops) {
  e <- E[E$op == op, ]; e <- e[match(DP$ds, e$dataset), ]; flag <- e$edge >= 1 - 1e-6; l <- abs(log(e$edge)); Gm <- exp(mean(log(l[!flag])))
  raw <- ifelse(flag, max(dp), 9 * Gm / l)
  for (k in seq_along(DP$ds)) { cap <- capf(DP$ds[k], op); add(DP$ds[k], op, "edge", raw[k], grid(raw[k]), grid(min(raw[k], cap)))
    add(DP$ds[k], op, "specific_heat", e$tau_peak[k], grid(e$tau_peak[k]), grid(min(e$tau_peak[k], cap))) }
}
R <- do.call(rbind, rows); R <- R[order(match(R$rule, c("heldout", "reproducibility", "edge", "likelihood", "specific_heat")), R$op, match(R$dataset, DP$ds)), ]
gl_wcsv(R, file.path(out, "rules_depths.csv")); gl_wcsv(do.call(rbind, persplit), file.path(out, "rules_per_split.csv")); gl_wcsv(E, file.path(out, "edges.csv"))
print(R, row.names = FALSE)
