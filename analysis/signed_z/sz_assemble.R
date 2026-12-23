#!/usr/bin/env Rscript
# Signed z / empirical z (docs/plans/signed_z_and_ecdf_plan.md + amendment 1): scores, regret, contrasts, adoption rule, predictions, effective partners, gates, figure and tables
# from scores_<ds>.csv and boot_<ds>.rds. Run from the repo root:  Rscript analysis/signed_z/sz_assemble.R
suppressPackageStartupMessages(library(ggplot2))
OUT <- "results/signed_z"; DS <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2")
DSL <- c(yeast = "Yeast", kemmeren = "Kemmeren", m3d = "M3D", ecomac = "EcoMAC", k562 = "K562", hepg2 = "HepG2")
ARM <- c(unit_signed = "Unit width, signed", local_symlog_signed = "Local + symmetrised-log, signed", emp_unit = "Empirical z, unit width", emp_matched = "Empirical z, matched width",
  emp_local_symlog = "Empirical z, local + symmetrised-log", smooth_unit = "Smoothed empirical z, unit width", smooth_matched = "Smoothed empirical z, matched width",
  adaptive_matched = "Leave-one-out adaptive smoothed z, matched width (descriptive)", clr_stouffer_signed = "CLR signed Stouffer", clr_euclidean = "CLR 2007 Euclidean",
  clr_kde = "Original kernel-density CLR (archival)", unit_clipped_first = "Unit width, clipped first score (continuity)", local_symlog_clipped_first = "Local + symmetrised-log, clipped first score (continuity)",
  clr_stouffer_clipped = "CLR Stouffer, clipped (continuity)")
EVAL <- names(ARM)[1:11]; TYPES <- c("plain", "cluster")
BT <- lapply(stats::setNames(DS, DS), function(d) readRDS(file.path(OUT, sprintf("boot_%s.rds", d))))
rd <- function(f) do.call(rbind, lapply(DS, function(d) utils::read.csv(file.path(OUT, sprintf(f, d)), stringsAsFactors = FALSE)))
wr <- function(x, f) utils::write.csv(x, file.path(OUT, f), row.names = FALSE)
SC <- rd("scores_%s.csv"); EF <- rd("effective_partners_%s.csv"); KDE <- rd("kde_%s.csv"); ZG <- rd("gate_z_%s.csv"); CG <- rd("gate_continuity_%s.csv"); BG <- rd("gate_boot_%s.csv")
stopifnot(all(CG$pass), all(ZG$pass), all(BG$pass))
qu <- function(x, p) unname(stats::quantile(x, p, names = FALSE))
Qp <- lapply(BT, function(b) vapply(b$ids, function(a) b$points[[a]][1] * b$points[[a]][2], 0))
LQ <- lapply(stats::setNames(TYPES, TYPES), function(t) lapply(BT, function(b) log(b[[t]]$tf * b[[t]]$co)))
## ---- per dataset: Q, log Q interval, regret ---------------------------------------------------------------------------------------------------------------
RG <- do.call(rbind, lapply(DS, function(d) { best <- max(Qp[[d]][EVAL]); x <- SC[SC$dataset == d, ]; x <- x[match(names(ARM), x$arm), ]
  stopifnot(max(abs(x$Q - Qp[[d]][names(ARM)])) < 1e-9)
  r <- data.frame(dataset = d, arm = names(ARM), arm_name = unname(ARM), tf_gene = x$tf_gene_aupr_over_base, comembership = x$comembership_aupr_over_base, Q = x$Q, log_Q = log(x$Q), regret = 1 - x$Q / best, best = x$arm == names(which.max(Qp[[d]][EVAL])))
  for (t in TYPES) { L <- LQ[[t]][[d]]; B <- ncol(L); bb <- apply(L[EVAL, ], 2, max); R <- 1 - exp(t(t(L[names(ARM), ]) - bb))
    r[[paste0("log_Q_lo_", t)]] <- apply(L[names(ARM), ], 1, qu, 0.025); r[[paste0("log_Q_hi_", t)]] <- apply(L[names(ARM), ], 1, qu, 0.975)
    r[[paste0("regret_lo_", t)]] <- apply(R, 1, qu, 0.025); r[[paste0("regret_hi_", t)]] <- apply(R, 1, qu, 0.975) }
  r }))
wr(RG, "regret.csv"); wr(SC, "scores.csv")
## ---- contrasts ----------------------------------------------------------------------------------------------------------------------------------------------
CON <- rbind(
  c("1 signed minus clipped", "unit_signed", "unit_clipped_first"), c("1 signed minus clipped", "local_symlog_signed", "local_symlog_clipped_first"),
  c("2 adoption rule", "emp_matched", "unit_signed"), c("2 adoption rule", "smooth_matched", "unit_signed"),
  c("3 comparators", "clr_stouffer_signed", "clr_euclidean"),
  c("4 co-primary vs comparator", "unit_signed", "clr_stouffer_signed"), c("4 co-primary vs comparator", "unit_signed", "clr_euclidean"), c("4 co-primary vs comparator", "unit_signed", "clr_kde"),
  c("4 co-primary vs comparator", "local_symlog_signed", "clr_stouffer_signed"), c("4 co-primary vs comparator", "local_symlog_signed", "clr_euclidean"), c("4 co-primary vs comparator", "local_symlog_signed", "clr_kde"),
  c("descriptive", "emp_unit", "unit_signed"), c("descriptive", "smooth_unit", "unit_signed"), c("descriptive", "adaptive_matched", "unit_signed"), c("descriptive", "smooth_matched", "emp_matched"),
  c("descriptive", "emp_local_symlog", "local_symlog_signed"), c("descriptive", "clr_stouffer_signed", "clr_stouffer_clipped"))
CT <- do.call(rbind, lapply(seq_len(nrow(CON)), function(k) { x <- CON[k, 2]; y <- CON[k, 3]; do.call(rbind, lapply(TYPES, function(t) {
  reps <- sapply(DS, function(d) LQ[[t]][[d]][x, ] - LQ[[t]][[d]][y, ]); pts <- vapply(DS, function(d) log(Qp[[d]][[x]] / Qp[[d]][[y]]), 0)
  all <- cbind(reps, mean_of_six = rowMeans(reps)); pa <- c(pts, mean_of_six = mean(pts))
  data.frame(contrast_set = CON[k, 1], arm = x, against = y, bootstrap = t, dataset = colnames(all), log_Q_ratio = unname(pa), lo = apply(all, 2, qu, 0.025), hi = apply(all, 2, qu, 0.975),
    p_worse = (1 + colSums(all >= 0)) / (nrow(all) + 1), row.names = NULL) })) }))
wr(CT, "contrasts.csv")
cg <- function(x, y, t = "plain") { r <- CT[CT$arm == x & CT$against == y & CT$bootstrap == t, ]; r[match(c(DS, "mean_of_six"), r$dataset), ] }
## ---- adoption rule, applied mechanically ----------------------------------------------------------------------------------------------------------------------
RU <- do.call(rbind, lapply(c("emp_matched", "smooth_matched"), function(a) do.call(rbind, lapply(TYPES, function(t) { r <- cg(a, "unit_signed", t); m <- r[r$dataset == "mean_of_six", ]; d <- r[r$dataset != "mean_of_six", ]
  data.frame(kind = a, bootstrap = t, mean_log_Q_ratio = m$log_Q_ratio, lower_97.5 = m$lo, upper = m$hi, mean_above_0.05 = m$log_Q_ratio > 0.05, lower_bound_above_0 = m$lo > 0,
    datasets_significantly_worse = paste(d$dataset[d$p_worse < 0.05], collapse = " "), no_dataset_worse = !any(d$p_worse < 0.05), passes = m$log_Q_ratio > 0.05 && m$lo > 0 && !any(d$p_worse < 0.05), stringsAsFactors = FALSE) }))))
wr(RU, "rule.csv")
pass <- tapply(RU$passes, RU$kind, all); outcome <- if (pass[["emp_matched"]]) "empirical z (unsmoothed rank) replaces normal z" else if (pass[["smooth_matched"]]) "smoothed empirical z replaces normal z" else "normal z stays"
## ---- predictions ----------------------------------------------------------------------------------------------------------------------------------------------
six <- function(r) r$log_Q_ratio[r$dataset != "mean_of_six"]
p1 <- c(six(cg("unit_signed", "unit_clipped_first")), six(cg("local_symlog_signed", "local_symlog_clipped_first")))
p2 <- cg("emp_unit", "unit_signed"); p2 <- p2[p2$dataset %in% c("m3d", "ecomac"), ]; p3 <- six(cg("emp_matched", "unit_signed")); p4 <- six(cg("clr_stouffer_signed", "clr_euclidean")); p5 <- six(cg("smooth_matched", "emp_matched"))
PR <- data.frame(prediction = c("P1 signed and clipped first scores within 0.05 in log Q, every dataset, both co-primaries", "P2 empirical z at unit width worse than normal z on M3D and EcoMAC",
    "P3 empirical z at matched width within 0.10 in log Q on at least four datasets, and does not meet rule 2", "P4 signed Stouffer CLR at least as good as Euclidean CLR on at least four datasets",
    "P5 smoothed and unsmoothed empirical z within 0.05 in log Q at matched width, every dataset"),
  observed = c(sprintf("largest absolute log ratio %.3f; %d of 12 within 0.05", max(abs(p1)), sum(abs(p1) < 0.05)), sprintf("M3D %.3f, EcoMAC %.3f", p2$log_Q_ratio[p2$dataset == "m3d"], p2$log_Q_ratio[p2$dataset == "ecomac"]),
    sprintf("%d of 6 within 0.10; rule 2 %s", sum(abs(p3) < 0.10), if (pass[["emp_matched"]]) "met" else "not met"), sprintf("%d of 6", sum(p4 >= 0)), sprintf("largest absolute log ratio %.3f; %d of 6 within 0.05", max(abs(p5)), sum(abs(p5) < 0.05))),
  held = c(all(abs(p1) < 0.05), all(p2$log_Q_ratio < 0), sum(abs(p3) < 0.10) >= 4 && !pass[["emp_matched"]], sum(p4 >= 0) >= 4, all(abs(p5) < 0.05)))
wr(PR, "predictions.csv")
## ---- effective partners, gates ----------------------------------------------------------------------------------------------------------------------------------
wr(EF, "effective_partners.csv"); wr(CG, "gates_continuity.csv"); wr(ZG, "gates_z.csv"); wr(KDE, "kde_counts.csv")
INFO <- do.call(rbind, lapply(BT, `[[`, "info")); wr(INFO, "bootstrap_blocks.csv")
GS <- utils::read.csv(file.path(OUT, "gate_synthetic.csv"))
gates <- rbind(data.frame(gate = "continuity arms vs stored bridging check (relative difference)", n = nrow(CG), largest = max(CG$rel_diff), tolerance = 1e-6, passed = all(CG$pass)),
  data.frame(gate = "synthetic: kernel-density CLR vs transcription of clr.m", n = GS$n_compared[1], largest = GS$max_abs_diff[1], tolerance = GS$tol[1], passed = GS$pass[1]),
  data.frame(gate = "synthetic: smoothed and adaptive z against direct evaluation", n = sum(GS$n_compared[2:5]), largest = max(GS$max_abs_diff[2:5]), tolerance = 0.01, passed = all(GS$pass[2:5])),
  data.frame(gate = "real data: smoothed z, entries with z > 2, 200 genes per dataset", n = sum(ZG$n_entries_z_above_2[ZG$z == "smooth"]), largest = max(ZG$max_abs_diff[ZG$z == "smooth"]), tolerance = 0.01, passed = all(ZG$pass[ZG$z == "smooth"])),
  data.frame(gate = "real data: leave-one-out adaptive z, entries with z > 2, 200 genes per dataset", n = sum(ZG$n_entries_z_above_2[ZG$z == "adaptive"]), largest = max(ZG$max_abs_diff[ZG$z == "adaptive"]), tolerance = 0.01, passed = all(ZG$pass[ZG$z == "adaptive"])),
  data.frame(gate = "bootstrap: all-ones weights reproduce point scores", n = nrow(BG), largest = max(BG$abs_diff), tolerance = 1e-9, passed = all(BG$pass)))
wr(gates, "gates.csv")
## ---- figure -------------------------------------------------------------------------------------------------------------------------------------------------
FAM <- c(unit_signed = "Normal z", local_symlog_signed = "Normal z", emp_unit = "Empirical z", emp_matched = "Empirical z", emp_local_symlog = "Empirical z", smooth_unit = "Smoothed empirical z", smooth_matched = "Smoothed empirical z",
  adaptive_matched = "Smoothed empirical z", clr_stouffer_signed = "CLR comparator", clr_euclidean = "CLR comparator", clr_kde = "CLR comparator", unit_clipped_first = "Normal z", local_symlog_clipped_first = "Normal z", clr_stouffer_clipped = "CLR comparator")
F <- RG; F$family <- factor(FAM[F$arm], levels = c("Normal z", "Empirical z", "Smoothed empirical z", "CLR comparator")); F$kind <- ifelse(F$arm %in% EVAL, "scored arm or comparator", "continuity (clipped first score)")
short <- ARM; short[["adaptive_matched"]] <- "Adaptive smoothed z, matched (descr.)"; short[["unit_clipped_first"]] <- "Unit width, clipped first score"; short[["local_symlog_clipped_first"]] <- "Local + sym-log, clipped first score"
short[["local_symlog_signed"]] <- "Local + sym-log, signed"; short[["emp_local_symlog"]] <- "Empirical z, local + sym-log"; short[["clr_kde"]] <- "Kernel-density CLR (archival)"; short[["clr_stouffer_clipped"]] <- "CLR Stouffer, clipped"
F$arm_f <- factor(F$arm, levels = rev(names(ARM)), labels = rev(unname(short))); F$dataset_f <- factor(DSL[F$dataset], levels = DSL[DS])
best <- F[F$best, ]
p <- ggplot(F, aes(x = log_Q, y = arm_f, colour = family)) +
  geom_vline(data = best, aes(xintercept = log_Q), colour = "#999999", linewidth = 0.3, linetype = "dashed") +
  geom_errorbar(aes(xmin = log_Q_lo_plain, xmax = log_Q_hi_plain), orientation = "y", width = 0, linewidth = 0.6) +
  geom_point(aes(shape = kind), size = 2.2, stroke = 0.8, fill = "white") +
  scale_colour_manual(values = c("Normal z" = "#257de0", "Empirical z" = "#f47230", "Smoothed empirical z" = "#00b894", "CLR comparator" = "#666666"), name = NULL) +
  scale_shape_manual(values = c("scored arm or comparator" = 16, "continuity (clipped first score)" = 21), name = NULL) +
  facet_wrap(~dataset_f, nrow = 2, scales = "free_x") + labs(x = "log Q  (Q = TF-to-gene AUPR/base x co-membership AUPR/base); bar = 95% regulator-block bootstrap interval", y = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.y = element_line(linewidth = 0.2), strip.text = element_text(face = "bold"), plot.background = element_rect(fill = "white", colour = NA))
png(file.path(OUT, "signed_z_logQ.png"), width = 2400, height = 1600, res = 200); print(p); dev.off()
writeLines(c("**Figure. Combined score (log Q) of every arm on six spent datasets.** Q is TF-to-gene average precision over base rate times co-membership average precision over base rate, genes with no known edge excluded.",
  "Dots are point estimates; bars are 2.5th to 97.5th percentiles of 1,000 regulator-block (and group-block) bootstrap resamples, the same resample for all arms. Bars show each arm's own spread and are not a test of",
  "differences between arms; the paired contrasts are in contrasts.csv. Dashed line: best arm or comparator of the panel. Hollow circles: the earlier clipped-first-score versions, shown for continuity only.",
  "Exploratory: all six datasets have been used before; nothing is held out. Horizontal scales differ between panels."), file.path(OUT, "signed_z_logQ_caption.md"))
## ---- tables (markdown) ------------------------------------------------------------------------------------------------------------------------------------
tab <- function(h, rows) c(paste0("| ", paste(h, collapse = " | "), " |"), paste0("|", paste(rep("---", length(h)), collapse = "|"), "|"), vapply(seq_len(nrow(rows)), function(i) paste0("| ", paste(rows[i, ], collapse = " | "), " |"), ""), "")
hd <- unname(DSL[DS])
m <- function(fun) t(sapply(names(ARM), function(a) c(ARM[[a]], vapply(DS, function(d) fun(a, d), ""))))
rg <- function(a, d) RG[RG$arm == a & RG$dataset == d, ]
T1 <- tab(c("Arm (Q; * = best on the dataset)", hd), m(function(a, d) sprintf("%.3f%s", rg(a, d)$Q, if (rg(a, d)$best) " *" else "")))
nz <- function(x) ifelse(abs(x) < 0.05, 0, x)   # no "-0.0"
T2 <- tab(c("Arm (regret, percent below the best; 95% plain-bootstrap interval)", hd, "Largest of the six"), t(sapply(names(ARM), function(a) c(ARM[[a]], vapply(DS, function(d) { r <- rg(a, d); sprintf("%.1f (%.1f, %.1f)", nz(100 * r$regret), nz(100 * r$regret_lo_plain), nz(100 * r$regret_hi_plain)) }, ""), sprintf("%.1f", 100 * max(RG$regret[RG$arm == a]))))))
ct <- function(t) { keys <- unique(CT[, c("contrast_set", "arm", "against")])
  rows <- t(sapply(seq_len(nrow(keys)), function(k) { r <- cg(keys$arm[k], keys$against[k], t); c(keys$contrast_set[k], paste(ARM[[keys$arm[k]]], "vs", ARM[[keys$against[k]]]), sprintf("%+.3f (%+.3f, %+.3f)", r$log_Q_ratio, r$lo, r$hi)) }))
  tab(c("Contrast set", sprintf("log Q ratio (%s bootstrap, 95%% interval)", t), hd, "Mean of six"), rows) }
ef <- function(a, d) { r <- EF[EF$arm == a & EF$dataset == d, ]; if (!nrow(r)) "-" else sprintf("%.2f [%.1f, %.1f, %.1f]; %d; %.0f%%", r$mean_effective_partners, r$q10, r$median, r$q90, r$n_genes_fewer_than_50_candidates, 100 * r$share_partner_sets_differing_from_clipped) }
atts <- names(ARM)[names(ARM) %in% EF$arm]
T3 <- tab(c("Arm (mean effective partners [10th, 50th, 90th percentile]; genes with fewer than 50 candidates; partner sets differing from clipped)", hd), t(sapply(atts, function(a) c(ARM[[a]], vapply(DS, function(d) ef(a, d), "")))))
wid <- function(a, d) sprintf("%.4f", EF$width[EF$arm == a & EF$dataset == d])
T4 <- tab(c("Matched attention width", hd), t(sapply(c("emp_matched", "smooth_matched", "adaptive_matched"), function(a) c(ARM[[a]], vapply(DS, function(d) wid(a, d), "")))))
T5 <- tab(c("Kind of z", "Bootstrap", "Mean log Q ratio", "97.5% lower bound", "Datasets significantly worse (p < 0.05)", "Passes"), as.matrix(data.frame(ARM[RU$kind], RU$bootstrap, sprintf("%+.3f", RU$mean_log_Q_ratio), sprintf("%+.3f", RU$lower_97.5), ifelse(RU$datasets_significantly_worse == "", "none", RU$datasets_significantly_worse), ifelse(RU$passes, "yes", "no"))))
T6 <- tab(c("Prediction", "Observed", "Outcome"), as.matrix(data.frame(PR$prediction, PR$observed, ifelse(PR$held, "held", "failed"))))
T7 <- tab(c("Gate", "Compared", "Largest difference", "Tolerance", "Passed"), as.matrix(data.frame(gates$gate, gates$n, sprintf("%.2g", gates$largest), sprintf("%.0e", gates$tolerance), ifelse(gates$passed, "yes", "NO"))))
T8 <- tab(c("Component (AUPR over base: TF-to-gene / co-membership)", hd), m(function(a, d) sprintf("%.3f / %.3f", rg(a, d)$tf_gene, rg(a, d)$comembership)))
writeLines(c("## Gates", T7, "## Adoption rule", T5, sprintf("Outcome: %s.", outcome), "", "## Predictions", T6, "## Q per dataset and arm", T1, "## Regret", T2, "## Components", T8,
  "## Contrasts, plain bootstrap", ct("plain"), "## Contrasts, clustered bootstrap", ct("cluster"), "## Effective partners", T3, "## Matched widths", T4), file.path(OUT, "tables.md"))
cat("outcome:", outcome, "\n"); print(RU, digits = 3, row.names = FALSE); print(PR, row.names = FALSE); print(gates, digits = 3, row.names = FALSE)
