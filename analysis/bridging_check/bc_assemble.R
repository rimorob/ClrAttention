#!/usr/bin/env Rscript
# Bridging check (docs/plans/bridging_check_plan.md): summaries, tests, minimum detectable differences, pooled view, margin proposal, predictions, figure and caption from boot_<ds>.rds.
# DESCRIPTIVE; spent truths. Run from the repo root:  Rscript analysis/bridging_check/bc_assemble.R
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
OUT <- "results/bridging_check"; DS <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2"); BRIDGE <- c("yeast", "kemmeren"); MAIN <- setdiff(DS, BRIDGE)
DSL <- c(yeast = "Yeast", kemmeren = "Kemmeren yeast deletions", m3d = "M3D (E. coli)", ecomac = "EcoMAC (E. coli)", k562 = "K562 (human)", hepg2 = "HepG2 (human)")
FIX <- c("A1", "A2", "A3", "A4", "A5"); CMP <- c("A2", "A3", "A4", "A5")
ARM <- c(A1 = "Unit temperature, unclipped (primary)", A2 = "Unit temperature, clipped", A3 = "CLR 2007 reference", A4 = "Local attention (registered)", A5 = "Local attention, symmetrised log",
         FLAT50 = "Flat attention, top 50 partners", UNIT_SYMLOG = "Unit temperature, symmetrised log", SCALE_M1 = "Scale check: temperature halved", SCALE_P1 = "Scale check: temperature doubled")
Z <- stats::qnorm(0.95) + stats::qnorm(0.80)
BT <- lapply(DS, function(d) readRDS(file.path(OUT, sprintf("boot_%s.rds", d)))); names(BT) <- DS
q <- function(x, p) unname(stats::quantile(x, p, names = FALSE))
srow <- function(ds, quantity, arm, pt, x) data.frame(dataset = ds, quantity = quantity, arm = arm, point = pt, boot_median = stats::median(x), boot_se = stats::sd(x), q025 = q(x, .025), q975 = q(x, .975), q05 = q(x, .05), q95 = q(x, .95), halfwidth95 = (q(x, .975) - q(x, .025)) / 2, stringsAsFactors = FALSE)
SUM <- list(); TST <- list(); MDD <- list(); SC <- list(); LR <- list(); REG <- list()   # LR: per dataset log-ratio replicates (for the pooled view)
for (d in DS) { b <- BT[[d]]; ids <- b$ids; Qb <- b$tf * b$co; Qp <- vapply(ids, function(a) b$points[[a]][1] * b$points[[a]][2], 0); names(Qp) <- ids; B <- b$B
  for (a in ids) { SUM[[length(SUM) + 1L]] <- srow(d, "Q", a, Qp[[a]], Qb[a, ]); SUM[[length(SUM) + 1L]] <- srow(d, "tf_gene_aupr_over_base", a, b$points[[a]][1], b$tf[a, ]); SUM[[length(SUM) + 1L]] <- srow(d, "comembership_aupr_over_base", a, b$points[[a]][2], b$co[a, ]) }
  lr <- function(x, y) log(Qb[x, ] / Qb[y, ]); lp <- function(x, y) log(Qp[[x]] / Qp[[y]])
  for (a in CMP) { SUM[[length(SUM) + 1L]] <- srow(d, "log_ratio_Q_A1_over_X", a, lp("A1", a), lr("A1", a))
    SUM[[length(SUM) + 1L]] <- srow(d, "log_ratio_tf_gene_A1_over_X", a, log(b$points$A1[1] / b$points[[a]][1]), log(b$tf["A1", ] / b$tf[a, ]))
    SUM[[length(SUM) + 1L]] <- srow(d, "log_ratio_comembership_A1_over_X", a, log(b$points$A1[2] / b$points[[a]][2]), log(b$co["A1", ] / b$co[a, ])) }
  best <- apply(Qb[FIX, ], 2, max); bestp <- max(Qp[FIX]); reg <- 1 - Qb["A1", ] / best; regp <- 1 - Qp[["A1"]] / bestp; lbest <- log(Qb["A1", ] / best)
  SUM[[length(SUM) + 1L]] <- srow(d, "regret_A1", "A1 vs best of A1-A5", regp, reg); SUM[[length(SUM) + 1L]] <- srow(d, "log_ratio_Q_A1_over_best", "A1 vs best of A1-A5", log(Qp[["A1"]] / bestp), lbest)
  isb <- t(t(Qb[FIX, ]) == best); sh <- rowMeans(t(t(isb) / colSums(isb))); for (a in FIX) SC[[length(SC) + 1L]] <- data.frame(dataset = d, arm = a, share_of_replicates_best = sh[[a]], is_best_at_point = Qp[[a]] == bestp, point_Q = Qp[[a]], stringsAsFactors = FALSE)
  pA <- function(x) (1 + sum(x <= 0)) / (B + 1)
  pa <- pA(lr("A1", "A3")); TST[[length(TST) + 1L]] <- data.frame(dataset = d, test = "(a) A1 beats CLR", comparator = "A3", statistic = "log(Q_A1/Q_CLR) <= 0", point = lp("A1", "A3"), p = pa, p_holm = NA_real_, stringsAsFactors = FALSE)
  pb <- vapply(c("A2", "A4", "A5"), function(a) pA(lr(a, "A1")), 0); ph <- stats::p.adjust(pb, "holm"); pc <- vapply(c("A2", "A4", "A5"), function(a) pA(lr("A1", a)), 0); pch <- stats::p.adjust(pc, "holm")
  for (a in c("A2", "A4", "A5")) { TST[[length(TST) + 1L]] <- data.frame(dataset = d, test = "(b) comparator X beats A1", comparator = a, statistic = "log(Q_X/Q_A1) <= 0 (small p: X significantly better than A1)", point = lp(a, "A1"), p = pb[[a]], p_holm = ph[[a]], stringsAsFactors = FALSE)
    TST[[length(TST) + 1L]] <- data.frame(dataset = d, test = "(b') complementary: A1 beats X", comparator = a, statistic = "log(Q_A1/Q_X) <= 0 (small p: A1 significantly better than X)", point = lp("A1", a), p = pc[[a]], p_holm = pch[[a]], stringsAsFactors = FALSE) }
  for (a in CMP) { se <- stats::sd(lr("A1", a)); MDD[[length(MDD) + 1L]] <- data.frame(dataset = d, comparator = a, se_log_ratio = se, mdd_log = Z * se, mdd_percent = 100 * (exp(Z * se) - 1), halfwidth95_log_ratio = (q(lr("A1", a), .975) - q(lr("A1", a), .025)) / 2, stringsAsFactors = FALSE) }
  se <- stats::sd(lbest); MDD[[length(MDD) + 1L]] <- data.frame(dataset = d, comparator = "best of A1-A5", se_log_ratio = se, mdd_log = Z * se, mdd_percent = 100 * (exp(Z * se) - 1), halfwidth95_log_ratio = (q(lbest, .975) - q(lbest, .025)) / 2, stringsAsFactors = FALSE)
  LR[[d]] <- list(cmp = sapply(CMP, function(a) lr("A1", a)), best = lbest, pt = c(sapply(CMP, function(a) lp("A1", a)), best = log(Qp[["A1"]] / bestp)))
  REG[[d]] <- list(reg = reg, regp = regp) }
## pooled view: mean over datasets of the per-dataset log ratio (replicate b of each dataset independent)
POOL <- list(); for (nmset in c("bridge (yeast, Kemmeren)", "main four", "all six")) { dd <- switch(nmset, "bridge (yeast, Kemmeren)" = BRIDGE, "main four" = MAIN, "all six" = DS)
  for (k in c(CMP, "best")) { x <- rowMeans(sapply(dd, function(d) if (k == "best") LR[[d]]$best else LR[[d]]$cmp[, k])); pt <- mean(sapply(dd, function(d) LR[[d]]$pt[[k]]))
    POOL[[length(POOL) + 1L]] <- data.frame(set = nmset, n_datasets = length(dd), contrast = if (k == "best") "log(Q_A1/Q_best)" else paste0("log(Q_A1/Q_", k, ")"), point = pt, boot_se = stats::sd(x), q025 = q(x, .025), q975 = q(x, .975), mdd_log = Z * stats::sd(x), stringsAsFactors = FALSE) } }
SUM <- do.call(rbind, SUM); TST <- do.call(rbind, TST); MDD <- do.call(rbind, MDD); SC <- do.call(rbind, SC); POOL <- do.call(rbind, POOL)
gl <- function(x, f) utils::write.csv(x, file.path(OUT, f), row.names = FALSE)
gl(SUM, "bootstrap_summary.csv"); gl(TST, "tests.csv"); gl(MDD, "mdd.csv"); gl(SC, "share_best.csv"); gl(POOL, "pooled.csv")
SCO <- do.call(rbind, lapply(DS, function(d) utils::read.csv(file.path(OUT, sprintf("scores_%s.csv", d)), stringsAsFactors = FALSE))); gl(SCO, "scores.csv")
TL <- lapply(DS, function(d) utils::read.csv(file.path(OUT, sprintf("truths_%s.csv", d)), stringsAsFactors = FALSE)); cn <- unique(unlist(lapply(TL, names)))
TRU <- do.call(rbind, lapply(TL, function(x) { for (k in setdiff(cn, names(x))) x[[k]] <- NA; x[, cn] })); gl(TRU, "truths.csv")
GAT <- do.call(rbind, lapply(DS, function(d) rbind(cbind(stage = "reuse", utils::read.csv(file.path(OUT, sprintf("gate_%s.csv", d)), stringsAsFactors = FALSE)), cbind(stage = "bootstrap", utils::read.csv(file.path(OUT, sprintf("gate_boot_%s.csv", d)), stringsAsFactors = FALSE)[, c("check", "recomputed", "expected", "tol", "abs_diff", "pass", "dataset")])))); gl(GAT, "gates.csv")
## margin proposal (text only): smallest MDD, median half-width of log(Q_A1/Q_best), expected half-width for N regulators by 1/sqrt(N) scaling
nreg <- vapply(DS, function(d) BT[[d]]$n_reg_pos, 0); hw <- vapply(DS, function(d) SUM$halfwidth95[SUM$dataset == d & SUM$quantity == "log_ratio_Q_A1_over_best"], 0); mm <- vapply(DS, function(d) min(MDD$mdd_log[MDD$dataset == d & MDD$comparator != "best of A1-A5"]), 0)
reghw <- vapply(DS, function(d) SUM$halfwidth95[SUM$dataset == d & SUM$quantity == "regret_A1"], 0)
MG <- data.frame(dataset = DS, n_regulators_with_known_target = nreg, n_regulator_blocks = vapply(DS, function(d) BT[[d]]$n_tf, 0), n_truth_groups = vapply(DS, function(d) BT[[d]]$K, 0), min_mdd_log_over_comparators = mm, halfwidth95_log_Q_A1_over_best = hw, halfwidth95_regret_A1 = reghw, stringsAsFactors = FALSE)
for (N in c(25, 50, 100, 200)) { MG[[paste0("expected_halfwidth_log_N", N)]] <- hw * sqrt(nreg / N); MG[[paste0("expected_min_mdd_log_N", N)]] <- mm * sqrt(nreg / N) }
gl(MG, "margin.csv")
MS <- data.frame(set = c("bridge (yeast, Kemmeren)", "all six"), smallest_mdd_log = c(min(mm[BRIDGE]), min(mm)), median_halfwidth_log = c(stats::median(hw[BRIDGE]), stats::median(hw)), stringsAsFactors = FALSE)
for (N in c(25, 50, 100, 200)) { MS[[paste0("median_expected_halfwidth_log_N", N)]] <- c(stats::median((hw * sqrt(nreg / N))[BRIDGE]), stats::median(hw * sqrt(nreg / N))) }
gl(MS, "margin_summary.csv")
## predictions
get <- function(d, qt, a = NULL) { r <- SUM[SUM$dataset == d & SUM$quantity == qt & (is.null(a) | SUM$arm == a), ]; stopifnot(nrow(r) == 1L); r }
PRD <- do.call(rbind, lapply(DS, function(d) { A12tf <- exp(get(d, "log_ratio_tf_gene_A1_over_X", "A2")$point); A12co <- exp(get(d, "log_ratio_comembership_A1_over_X", "A2")$point)
  data.frame(dataset = d, in_bridge = d %in% BRIDGE, P1_regret_point = REG[[d]]$regp, P1_held = REG[[d]]$regp < 0.05, P2_p_A1_beats_CLR = TST$p[TST$dataset == d & grepl("^\\(a\\)", TST$test)], P2_held = TST$p[TST$dataset == d & grepl("^\\(a\\)", TST$test)] < 0.05,
    P3_A1_over_A2_tf_gene = A12tf, P3_A1_over_A2_comembership = A12co, P3_held = abs(A12tf - 1) < 0.03 & abs(A12co - 1) < 0.03, P4_regret_halfwidth95 = reghw[[d]], P4_held = reghw[[d]] >= 0.05, stringsAsFactors = FALSE) }))
gl(PRD, "predictions.csv")
## figure
OI <- c(A1 = "#0072B2", A2 = "#56B4E9", A3 = "#999999", A4 = "#D55E00", A5 = "#E69F00", FLAT50 = "#009E73", UNIT_SYMLOG = "#CC79A7", SCALE_M1 = "#000000", SCALE_P1 = "#000000")
AL <- ARM[c("A1", "A2", "A3", "A4", "A5", "FLAT50", "UNIT_SYMLOG", "SCALE_M1", "SCALE_P1")]
fq <- SUM[SUM$quantity == "Q", ]; fq$arm_f <- factor(fq$arm, levels = rev(names(AL)), labels = rev(AL)); fq$dataset_f <- factor(DSL[fq$dataset], levels = DSL[DS]); fq$fixed <- fq$arm %in% FIX
pA <- ggplot(fq, aes(x = point, y = arm_f, colour = arm, shape = fixed)) + geom_errorbarh(aes(xmin = q025, xmax = q975), height = 0, linewidth = 0.6) + geom_point(size = 2.4, stroke = 0.7, fill = "white") +
  scale_colour_manual(values = OI, guide = "none") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "fixed set A1 to A5", `FALSE` = "descriptive extra"), name = NULL) +
  facet_wrap(~dataset_f, nrow = 1, scales = "free_x") + labs(x = "Combined score Q = (TF-to-gene AUPR / base) x (co-membership AUPR / base); dot = point, bar = 95% bootstrap interval", y = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), axis.text.y = element_text(size = 8))
rg <- do.call(rbind, lapply(DS, function(d) data.frame(dataset = d, regret = 100 * REG[[d]]$reg))); rg$dataset_f <- factor(DSL[rg$dataset], levels = DSL[DS])
rp <- data.frame(dataset_f = factor(DSL[DS], levels = DSL[DS]), pt = 100 * vapply(DS, function(d) REG[[d]]$regp, 0), med = 100 * vapply(DS, function(d) stats::median(REG[[d]]$reg), 0), lo = 100 * vapply(DS, function(d) q(REG[[d]]$reg, .05), 0), hi = 100 * vapply(DS, function(d) q(REG[[d]]$reg, .95), 0))
pB <- ggplot(rg, aes(x = regret)) + geom_histogram(bins = 40, fill = "#0072B2", colour = "white", linewidth = 0.2) + geom_vline(data = rp, aes(xintercept = pt), colour = "#D55E00", linewidth = 0.7) +
  geom_vline(data = rp, aes(xintercept = hi), colour = "#000000", linetype = "dashed", linewidth = 0.5) + facet_wrap(~dataset_f, nrow = 1, scales = "free") +
  labs(x = "Regret of the primary candidate (percent below the best of the five fixed arms), 1000 resamples; orange line = point estimate, dashed = 95th percentile", y = "Resamples") + theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
png(file.path(OUT, "bridging_check.png"), width = 3000, height = 1500, res = 200); print(pA / pB + plot_layout(heights = c(1.5, 1))); dev.off()
cat("assembled\n"); print(PRD, digits = 4); print(MS, digits = 4); print(POOL, digits = 4)
