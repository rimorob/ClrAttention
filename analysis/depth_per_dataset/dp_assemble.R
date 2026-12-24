#!/usr/bin/env Rscript
# Stage A and stage B tables, adoption rule (amendments 10, 11) and the figure, from curves_*.csv, sinks_*.csv, boot_*.rds and rules_depths.csv.
#   Rscript analysis/depth_per_dataset/dp_assemble.R
suppressPackageStartupMessages({ source("analysis/depth_per_dataset/dp_lib.R"); library(ggplot2) })
out <- DP$out; dp <- DP$depths; i9 <- match(9L, dp); dss <- DP$ds; ops <- DP$ops
rcsv <- function(f) utils::read.csv(file.path(out, f))
curves <- do.call(rbind, lapply(dss, function(d) rcsv(sprintf("curves_%s.csv", d)))); sinks <- do.call(rbind, lapply(dss, function(d) rcsv(sprintf("sinks_%s.csv", d))))
BT <- lapply(stats::setNames(dss, dss), function(d) readRDS(file.path(out, sprintf("boot_%s.rds", d))))
RU <- rcsv("rules_depths.csv"); B <- BT[[1]]$B
q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
## log Q(t)/Q(9) replicates, depth x B
lr <- lapply(c(plain = "plain", cluster = "cluster"), function(type) lapply(BT, function(b) lapply(stats::setNames(ops, ops), function(op) {
  k <- which(b$key$op == op); stopifnot(identical(as.integer(b$key$t[k]), as.integer(dp))); Q <- b[[type]]$tf[k, ] * b[[type]]$co[k, ]; sweep(log(Q), 2, log(Q[i9, ])) })))
## ---- stage A: curves -----------------------------------------------------------------------------------------------------------
A <- do.call(rbind, lapply(dss, function(d) do.call(rbind, lapply(ops, function(op) {
  cu <- curves[curves$dataset == d & curves$op == op, ]; cu <- cu[match(dp, cu$t), ]; sk <- sinks[sinks$dataset == d & sinks$op == op, ]; sk <- sk[match(dp, sk$t), ]
  data.frame(dataset = d, op = op, t = dp, tf_gene = cu$tf_gene, comembership = cu$comembership, Q = cu$Q, log_ratio = log(cu$Q / cu$Q[i9]),
             lo = apply(lr$plain[[d]][[op]], 1, q, 0.025), hi = apply(lr$plain[[d]][[op]], 1, q, 0.975), lo_cluster = apply(lr$cluster[[d]][[op]], 1, q, 0.025), hi_cluster = apply(lr$cluster[[d]][[op]], 1, q, 0.975),
             sd_boot = apply(lr$plain[[d]][[op]], 1, stats::sd), median_perplexity = sk$median_perplexity, top3_share = sk$mean_top3_share, eligible = dp <= BT[[d]]$cap[[op]]) }))))
gl_wcsv(A, file.path(out, "stageA_curves.csv"))
best <- do.call(rbind, lapply(split(A, list(A$dataset, A$op), drop = TRUE), function(x) { e <- x[x$eligible, ]; e <- e[which.max(e$Q), ]; u <- x[which.max(x$Q), ]
  data.frame(dataset = x$dataset[1], op = x$op[1], cap = BT[[x$dataset[1]]]$cap[[x$op[1]]], best_t = e$t, best_log_ratio = e$log_ratio, best_t_uncapped = u$t, best_log_ratio_uncapped = u$log_ratio) }))
## ---- stage A: cross-fitted gain ----------------------------------------------------------------------------------------------------
cf <- do.call(rbind, lapply(ops, function(op) do.call(rbind, lapply(dss, function(d) { b <- BT[[d]]; g <- b$cf_point[paste0(op, ".gain"), ]; x <- b$cf_boot[paste0(op, ".gain"), ]; tt <- c(b$cf_point[paste0(op, ".ta"), ], b$cf_point[paste0(op, ".tb"), ])
  data.frame(dataset = d, op = op, gain = mean(g, na.rm = TRUE), lo = q(x, 0.025), hi = q(x, 0.975), uncapped_gain = mean(b$cf_point[paste0(op, ".uncapped"), ], na.rm = TRUE),
             median_t = stats::median(tt, na.rm = TRUE), t_q10 = q(tt, 0.1), t_q90 = q(tt, 0.9), na_replicates = sum(is.na(x))) }))))
cfg <- do.call(rbind, lapply(ops, function(op) do.call(rbind, lapply(c(unique(unname(DP$organism)), "all six"), function(g) { d <- if (g == "all six") dss else names(DP$organism)[DP$organism == g]
  x <- Reduce(`+`, lapply(d, function(k) BT[[k]]$cf_boot[paste0(op, ".gain"), ])) / length(d)
  data.frame(op = op, group = g, gain = mean(cf$gain[cf$op == op & cf$dataset %in% d]), lo = q(x, 0.025), hi = q(x, 0.975)) }))))
gl_wcsv(best, file.path(out, "stageA_best.csv")); gl_wcsv(cf, file.path(out, "stageA_crossfit.csv")); gl_wcsv(cfg, file.path(out, "stageA_crossfit_groups.csv"))
## ---- margin (amendment 10): fixed from stage A noise before the rules are scored ---------------------------------------------------
margin <- vapply(ops, function(op) mean(vapply(c("yeast", "kemmeren"), function(d) stats::median(apply(lr$plain[[d]][[op]][-i9, ], 1, stats::sd)), 0)), 0)
gl_wcsv(data.frame(op = ops, margin = margin), file.path(out, "stageB_margin.csv"))
## ---- stage B -------------------------------------------------------------------------------------------------------------------------
rules <- c("heldout", "reproducibility", "edge", "likelihood", "specific_heat"); eligible_rules <- rules[1:3]
per <- list(); pooled <- list()
for (type in c("plain", "cluster")) for (rule in rules) for (op in ops) {
  r <- RU[RU$rule == rule & RU$op == op, ]; r <- r[match(dss, r$dataset), ]; stopifnot(!anyNA(r$t))
  reps <- sapply(seq_along(dss), function(k) lr[[type]][[dss[k]]][[op]][match(r$t[k], dp), ])   # B x 6
  pt <- vapply(seq_along(dss), function(k) A$log_ratio[A$dataset == dss[k] & A$op == op & A$t == r$t[k]], 0)
  pw <- ifelse(r$t == 9, NA, (1 + colSums(reps >= 0)) / (B + 1))
  per[[length(per) + 1L]] <- data.frame(bootstrap = type, rule = rule, op = op, dataset = dss, t = r$t, t_uncapped = r$t_uncapped, log_ratio = pt, lo = apply(reps, 2, q, 0.025), hi = apply(reps, 2, q, 0.975), p_worse = pw)
  m <- rowMeans(reps)
  pooled[[length(pooled) + 1L]] <- data.frame(bootstrap = type, rule = rule, op = op, eligible = rule %in% eligible_rules, mean_log_ratio = mean(pt), lo = q(m, 0.025), hi = q(m, 0.975), p = (1 + sum(m <= 0)) / (B + 1),
    margin = margin[[op]], datasets_worse = paste(dss[!is.na(pw) & pw < 0.05], collapse = " "))
}
per <- do.call(rbind, per); P <- do.call(rbind, pooled); P$p_holm <- NA_real_
for (type in c("plain", "cluster")) { k <- P$bootstrap == type & P$eligible; P$p_holm[k] <- stats::p.adjust(P$p[k], "holm") }
P$lower_above_0 <- P$p_holm < 0.025; P$above_margin <- P$mean_log_ratio > P$margin; P$none_worse <- P$datasets_worse == ""; P$passes <- P$eligible & P$lower_above_0 & P$above_margin & P$none_worse
gl_wcsv(per, file.path(out, "stageB_per_dataset.csv")); gl_wcsv(P, file.path(out, "stageB_adoption.csv"))
## ---- spread of chosen depth in doublings ------------------------------------------------------------------------------------------------
ch <- rbind(data.frame(choice = "best depth (truth)", dataset = best$dataset, op = best$op, t = best$best_t), data.frame(choice = RU$rule, dataset = RU$dataset, op = RU$op, t = RU$t))
spread <- do.call(rbind, lapply(split(ch, list(ch$choice, ch$op), drop = TRUE), function(x) { l <- stats::setNames(log2(x$t), x$dataset); org <- DP$organism[names(l)]
  within <- tapply(l, org, function(v) abs(diff(v))); between <- diff(range(tapply(l, org, mean)))
  data.frame(choice = x$choice[1], op = x$op[1], within_bacterium = within[["bacterium"]], within_fungus = within[["fungus"]], within_human = within[["human"]], between_organisms = between) }))
gl_wcsv(spread, file.path(out, "spread_doublings.csv"))
## ---- figure --------------------------------------------------------------------------------------------------------------------------
lab <- c(yeast = "Yeast (DREAM5 compendium)", kemmeren = "Yeast (Kemmeren deletions)", m3d = "E. coli (M3D)", ecomac = "E. coli (EcoMAC)", k562 = "Human K562", hepg2 = "Human HepG2")
opl <- c(unit = "unit width", local = "local width, symmetrised-log")
A$panel <- factor(lab[A$dataset], lab[c("m3d", "ecomac", "yeast", "kemmeren", "k562", "hepg2")]); A$arm <- factor(opl[A$op], opl)
g <- ggplot(A, aes(t, log(Q), colour = arm)) +
  geom_vline(xintercept = 9, colour = "grey60", linewidth = 0.4, linetype = "22") +
  geom_ribbon(aes(ymin = log(Q) - log_ratio + lo, ymax = log(Q) - log_ratio + hi, fill = arm), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.7) + geom_point(aes(shape = eligible), size = 1.8) +
  scale_x_continuous(trans = "log2", breaks = c(1, 2, 4, 9, 18, 32, 64, 128)) + facet_wrap(~panel, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = stats::setNames(c("#257de0", "#f47230"), opl), name = NULL) + scale_fill_manual(values = stats::setNames(c("#257de0", "#f47230"), opl), guide = "none") +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "eligible", `FALSE` = "beyond the unit-width eligibility cap"), name = NULL) +
  labs(x = "walk depth t (log scale)", y = "log Q", caption = "Q = transcription-factor-to-gene times co-membership average precision over base rate.\nBand: 95% paired block bootstrap of the difference from depth 9 (dashed line), drawn around the point value;\nit is not the uncertainty of log Q itself. Vertical scales differ between panels.") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "top", plot.caption = element_text(hjust = 0, colour = "grey30"))
ggsave(file.path(out, "logQ_vs_depth.png"), g, width = 7.5, height = 8.2, dpi = 180, bg = "white")
cat("\nmargin:\n"); print(margin); cat("\nbest:\n"); print(best, row.names = FALSE); cat("\ncross-fit:\n"); print(cf, row.names = FALSE, digits = 3); print(cfg, row.names = FALSE, digits = 3)
cat("\nadoption:\n"); print(P, row.names = FALSE, digits = 3); cat("\nspread:\n"); print(spread, row.names = FALSE, digits = 3)
