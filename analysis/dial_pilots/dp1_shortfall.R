#!/usr/bin/env Rscript
# Pilot 1 of docs/plans/resolution_dial_pilots_plan.md: frontier shortfall of the global-temperature ladder (stored results only).
# x = TF-to-gene AUPR over base rate (restricted universe), y = pooled regulon co-membership AUPR over base rate, both from results/pareto/pareto_points.csv.
# Frontier F = points not dominated (no other point with both axes >= and one strictly >) among ALL points of the file, both ladders included.
# shortfall(q) = min over the 13 global-temperature ladder points r of max(0, 1 - r_x/q_x, 1 - r_y/q_y).
p <- read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE)
p$x <- p$tf_gene_aupr_over_base; p$y <- p$comembership_aupr_over_base
p$is_global <- p$ladder == "global-temperature ladder"; p$is_local <- p$ladder == "local width ladder"
out <- list(); chk <- list()
for (ds in c("m3d", "ecomac", "k562", "hepg2")) {
  d <- p[p$dataset == ds, ]; stopifnot(sum(d$is_global) == 13)
  dom <- vapply(seq_len(nrow(d)), function(i) any(d$x >= d$x[i] & d$y >= d$y[i] & (d$x > d$x[i] | d$y > d$y[i])), NA)
  d$frontier <- !dom; chk[[ds]] <- data.frame(dataset = ds, recomputed_frontier = sum(d$frontier), stored_flag = sum(d$on_frontier), identical = all(d$frontier == d$on_frontier))
  R <- d[d$is_global, ]; u0 <- R[R$method_id == "G_T+0.00", ]; stopifnot(nrow(u0) == 1)
  sf <- function(q, R) min(pmax(0, pmax(1 - R$x / q$x, 1 - R$y / q$y)))
  for (i in which(d$frontier & !d$is_global)) { q <- d[i, ]
    out[[length(out) + 1]] <- data.frame(dataset = ds, method_id = q$method_id, method_label = q$method_label, family = ifelse(q$is_local, "local width ladder", ifelse(q$ladder == "", q$family, q$ladder)),
      q_tf_gene = q$x, q_comembership = q$y, in_primary_set = !q$is_local, shortfall_ladder_pct = 100 * sf(q, R),
      best_ladder_point = R$method_id[which.min(sapply(seq_len(nrow(R)), function(k) max(0, 1 - R$x[k] / q$x, 1 - R$y[k] / q$y)))],
      shortfall_unit_temperature_pct = 100 * sf(q, u0), stringsAsFactors = FALSE) } }
o <- do.call(rbind, out); chk <- do.call(rbind, chk)
write.csv(o, "results/dial_pilots/pilot1_shortfall.csv", row.names = FALSE); write.csv(chk, "results/dial_pilots/pilot1_frontier_check.csv", row.names = FALSE)
print(chk); print(o[, c("dataset", "method_id", "family", "q_tf_gene", "q_comembership", "shortfall_ladder_pct", "best_ladder_point", "shortfall_unit_temperature_pct")], digits = 4, row.names = FALSE)
for (s in c("primary (non-ladder frontier points)", "variant (also local-width-ladder frontier points)")) { z <- if (grepl("^primary", s)) o[o$in_primary_set, ] else o
  cat("\n", s, "\n"); print(aggregate(cbind(shortfall_ladder_pct, shortfall_unit_temperature_pct) ~ dataset, z, max), digits = 4) }
