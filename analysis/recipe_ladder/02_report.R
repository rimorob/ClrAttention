#!/usr/bin/env Rscript
# DIAGNOSTIC report builder: reads the CSVs of 01_ladder.R / 03_extra_controls.R and writes results/recipe_ladder/stage_table.md, stage_table.csv, ledger.csv, rank_trace_summary.csv. No computation of scores.
O <- "results/recipe_ladder"; rd <- function(f) utils::read.csv(file.path(O, f), stringsAsFactors = FALSE)
f3 <- function(x, d = 3) ifelse(is.na(x), "", formatC(x, format = "f", digits = d))
md <- function(df) { df[] <- lapply(df, as.character); df[is.na(df)] <- ""; c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"), apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))) }
DS <- c("m3d", "ecomac"); ST <- do.call(rbind, lapply(DS, function(d) rd(sprintf("stage_metrics_%s.csv", d)))); VR <- do.call(rbind, lapply(DS, function(d) rd(sprintf("variants_%s.csv", d))))
EX <- do.call(rbind, lapply(DS, function(d) { f <- file.path(O, sprintf("extra_controls_%s.csv", d)); if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) }))
utils::write.csv(ST, file.path(O, "stage_table.csv"), row.names = FALSE)
L <- c("# Recipe ladder (diagnostic, descriptive, exploratory; M3D and EcoMAC are tuning sets; nothing here is a method or a claim)", "",
  "Question: why does MI -> CLR improve direct TF-to-target edges while CLR -> aCLR -> tcaCLR -> tcaCLR2 makes them worse? Same universe, pairs and metrics as the direct-edge diagnostic",
  "(pooled AUPR ratio over the universe pairs of the truth; median per-TF AUROC over TFs with >= 5 targets; precision at k; hub-controlled pooled ratio with the stratifier of the registered operator's stationary mass).",
  "Stage definitions are in the header of analysis/recipe_ladder/01_ladder.R. d_ratio = change of the pooled ratio against the predecessor stage (column pred). S3 and S4_t1 have the same ranking (P off-diagonal = 0.5 A); S5c and S5d have the same ranking by construction.", "")
G <- do.call(rbind, lapply(DS, function(d) rd(sprintf("gate_%s.csv", d)))); L <- c(L, "## Gate (recomputed vs stored pooled ratio of results/direct_edge_diag/gate_direct_edge.csv)", "",
  md(data.frame(dataset = G$dataset, truth = G$truth, method = G$method, stage = G$stage, recomputed = f3(G$recomputed, 6), stored = f3(G$stored, 6), abs_diff = formatC(G$abs_diff, format = "e", digits = 1), pass = G$pass)), "")
for (d in DS) for (tr in c("SC", "all")) { x <- ST[ST$dataset == d & ST$truth == tr, ]
  L <- c(L, sprintf("## 1. Stage table: %s, %s truth (base rate %.4f; two-hop share of non-true universe pairs %.3f)", d, if (tr == "SC") "strong-evidence" else "all-evidence", x$base_rate[1], x$twohop_nontrue_universe[1]), "",
    md(data.frame(stage = x$stage, pred = x$pred, ratio = f3(x$ratio, 3), d_ratio = f3(x$d_ratio, 2), hubctrl_ratio = f3(x$hubctrl_ratio, 2), median_auroc = f3(x$median_auroc, 3), P50 = f3(x$p50, 2), P100 = f3(x$p100, 2), P500 = f3(x$p500, 3), P1000 = f3(x$p1000, 3))), "") }
for (d in DS) for (tr in c("SC", "all")) { x <- ST[ST$dataset == d & ST$truth == tr & ST$stage %in% c("S0_MI", "S1_CLR_unclipped", "S2_CLR"), ]
  L <- c(L, sprintf("## 2. S0 -> S2, %s %s: what the row normalisation removes (hub level = MI row mean; hub5 = the 5 genes with the highest MI row mean)", d, tr), "",
    md(data.frame(stage = x$stage, ratio = f3(x$ratio, 3), hubctrl_ratio = f3(x$hubctrl_ratio, 2), spearman_score_vs_hub_allpairs = f3(x$hub_spearman_allpairs, 3), spearman_score_vs_hub_universe = f3(x$hub_spearman_universe, 3),
      hub5_share_top100 = f3(x$hub5_share_top100, 3), hub5_share_top1000 = f3(x$hub5_share_top1000, 3), hub5_share_universe = f3(x$hub5_share_universe, 3), n_TFs_top100 = x$n_tf_top100, n_TFs_top1000 = x$n_tf_top1000, b1921_share_top100 = f3(x$b1921_share_top100, 2))), "") }
for (d in DS) for (tr in c("SC", "all")) { x <- ST[ST$dataset == d & ST$truth == tr, ]
  L <- c(L, sprintf("## 3. Transitions, %s %s: head composition and pairs entering the top 1000 against the predecessor", d, tr), "",
    md(data.frame(stage = x$stage, d_ratio = f3(x$d_ratio, 2), n_TFs_top100 = x$n_tf_top100, n_TFs_top1000 = x$n_tf_top1000, b1921_share_top100 = f3(x$b1921_share_top100, 2), max_TF_share_top100 = f3(x$max_tf_share_top100, 2), enter_n = x$enter_n,
      enter_frac_true = f3(x$enter_frac_true, 3), enter_frac_nontrue_twohop = f3(x$enter_frac_nontrue_twohop, 3), enter_vsS2_frac_true = f3(x$enter_vsS2_frac_true, 3))), "") }
SM <- do.call(rbind, lapply(DS, function(d) rd(sprintf("softmax_summary_%s.csv", d)))); VI <- do.call(rbind, lapply(DS, function(d) rd(sprintf("variant_info_%s.csv", d))))
L <- c(L, "## 3b. Mass the per-gene softmax gives its partners (operator of the registered CLR, keff 10, cap 50)", "", "Per row: n_pos = positive CLR partners (of which at most 50 are used), eff = exp(entropy) of the softmax weights, max_clr = row maximum CLR score, max_weight = row maximum softmax weight.", "",
  md(data.frame(dataset = SM$dataset, rows = SM$rows, n_rows = SM$n_rows, n_pos_median = SM$n_pos_median, share_rows_le10_pos = f3(SM$share_rows_le10_pos, 3), eff_min = f3(SM$eff_min, 2), eff_median = f3(SM$eff_median, 2), eff_max = f3(SM$eff_max, 2),
    max_clr_q = sprintf("%.1f (min %.1f, max %.1f)", SM$max_clr_median, SM$max_clr_min, SM$max_clr_max), max_clr_sd = f3(SM$max_clr_sd, 2), max_weight_median = f3(SM$max_weight_median, 3), max_weight_sd = f3(SM$max_weight_sd, 3),
    cor_maxclr_maxweight_pearson = f3(SM$cor_maxclr_maxweight_pearson, 3), cor_maxclr_maxweight_spearman = f3(SM$cor_maxclr_maxweight_spearman, 3), spearman_top50mass_vs_stationary = f3(SM$cor_top50mass_vs_stationary_spearman, 3))), "",
  "Global-temperature softmax (V2) and hard top-10 (V1) row statistics:", "", md(data.frame(dataset = VI$dataset, tau_global = f3(VI$tau_global, 3), V2_eff_mean = f3(VI$eff_mean, 2), V2_eff_q10 = f3(VI$eff_q10, 2), V2_eff_median = f3(VI$eff_median, 2), V2_eff_q90 = f3(VI$eff_q90, 2), V2_eff_max = f3(VI$eff_max, 1),
    V2_max_weight_median = f3(VI$max_weight_median_V2, 3), registered_max_weight_median = f3(VI$max_weight_median_registered, 3), V1_max_weight = f3(VI$max_weight_median_V1, 3), V2_cor_maxclr_maxweight_spearman = f3(VI$cor_maxclr_maxweight_V2_spearman, 3))), "")
RT <- list()
for (d in DS) { f <- file.path(O, sprintf("rank_trace_b1921_top30_%s.csv", d)); if (!file.exists(f)) next; a <- utils::read.csv(f); b <- utils::read.csv(file.path(O, sprintf("rank_trace_b1921_targets_%s.csv", d)))
  cols <- grep("^rank_", names(a), value = TRUE); cols <- cols[!grepl("S5a|S5b|S5c|S5x|t2$|t3$|t4$|t6$|t13|t18", cols)]
  sm <- function(z, nm) data.frame(dataset = d, set = nm, n = nrow(z), t(vapply(cols, function(cn) stats::median(z[[cn]]), 0)), check.names = FALSE)
  RT[[length(RT) + 1L]] <- rbind(sm(a, "median universe rank of the 30 highest b1921 pairs of tcaCLR"), sm(b, "median universe rank of the true targets of b1921"))
  utils::write.csv(RT[[length(RT)]], file.path(O, sprintf("rank_trace_summary_%s.csv", d)), row.names = FALSE)
  L <- c(L, sprintf("## 4. Rank trace of b1921 (FliZ), %s, strong-evidence universe (rank among universe pairs; per-pair tables: rank_trace_b1921_top30_%s.csv, rank_trace_b1921_targets_%s.csv)", d, d, d), "",
    md(cbind(set = c("30 highest b1921 pairs in tcaCLR (median rank)", "true targets of b1921 (median rank)"), n = c(nrow(a), nrow(b)), do.call(rbind, lapply(list(a, b), function(z) as.data.frame(as.list(stats::setNames(vapply(cols, function(cn) stats::median(z[[cn]]), 0), sub("^rank_", "", cols)))))))), "",
    "True targets of b1921, rank by stage:", "", md(cbind(target = b$other, two_hop = b$two_hop, b[, cols] |> stats::setNames(sub("^rank_", "", cols)))), "") }
VL <- VR[, c("dataset", "truth", "stage", "ratio", "ratio_tcaCLR", "ratio_CLR", "d_ratio_vs_tcaCLR", "median_auroc", "hubctrl_ratio", "p100", "p1000", "n_tf_top100", "n_tf_top1000", "b1921_share_top100", "enter_frac_true", "enter_frac_nontrue_twohop")]
L <- c(L, "## 5. One-step-out variants of tcaCLR (t = 9). EXPLORATORY, spent truths, not proposed as methods (ledger.csv)", "",
  md(data.frame(dataset = VL$dataset, truth = VL$truth, variant = VL$stage, ratio = f3(VL$ratio, 3), tcaCLR = f3(VL$ratio_tcaCLR, 3), CLR = f3(VL$ratio_CLR, 3), d_vs_tcaCLR = f3(VL$d_ratio_vs_tcaCLR, 2), hubctrl_ratio = f3(VL$hubctrl_ratio, 2), median_auroc = f3(VL$median_auroc, 3),
    P100 = f3(VL$p100, 2), P1000 = f3(VL$p1000, 3), n_TFs_top100 = VL$n_tf_top100, b1921_share_top100 = f3(VL$b1921_share_top100, 2), enter_frac_true = f3(VL$enter_frac_true, 3))), "")
if (nrow(EX)) L <- c(L, "## 6. Extra controls (03_extra_controls.R; exploratory)", "", md(data.frame(dataset = EX$dataset, truth = EX$truth, stage = EX$stage, ratio = f3(EX$ratio, 3), hubctrl_ratio = f3(EX$hubctrl_ratio, 2), median_auroc = f3(EX$median_auroc, 3), P100 = f3(EX$p100, 2), P1000 = f3(EX$p1000, 3), n_TFs_top100 = EX$n_tf_top100, b1921_share_top100 = f3(EX$b1921_share_top100, 2))), "")
rf <- file.path(O, "reading.md"); if (file.exists(rf)) L <- c(L, readLines(rf), "")
writeLines(L, file.path(O, "stage_table.md"))
led <- data.frame(id = c("S0-S6", "V1", "V2", "V3", "V4", "V5", "X1", "X2", "X3"), kind = c("ladder (registered stages and sub-steps)", rep("one-step-out variant of tcaCLR t = 9", 5), rep("control", 3)),
  change = c("none: stages of the registered recipe, S5 sub-steps, depth profile", "hard top-10 weights (1/10 on the 10 strongest positive CLR partners) instead of the per-gene-temperature softmax", "softmax with one global temperature (mean effective partners 10) instead of per-gene temperature",
    "no lazy self-weight (alpha = 1)", "PMI correction of P^9 (columns divided by stationary mass) before the second CLR", "no second CLR: PMI of P^9 z-scored globally, symmetrised, no clip",
    "S2 restricted to pairs inside either gene's top-50 positive partners", "S3 analogue with global temperature", "walk and tcaCLR read-out on the global-temperature operator"),
  datasets = "m3d, ecomac", truths = "strong evidence (SC), all evidence", status = "EXPLORATORY, diagnostic only; tuning sets with spent truths; not a method, not proposed, no claim", script = c(rep("analysis/recipe_ladder/01_ladder.R", 6), rep("analysis/recipe_ladder/03_extra_controls.R", 3)),
  output = c("stage_metrics_<ds>.csv", rep("variants_<ds>.csv", 5), rep("extra_controls_<ds>.csv", 3)))
utils::write.csv(led, file.path(O, "ledger.csv"), row.names = FALSE); cat("written\n")
