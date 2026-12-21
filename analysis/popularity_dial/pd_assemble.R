#!/usr/bin/env Rscript
# Assemble cells, diagnostics, gates, regret, predictions and figure of the popularity dial (docs/plans/popularity_dial_plan.md). DESCRIPTIVE; spent truths. Run from the repo root.
suppressPackageStartupMessages(source("analysis/plot_theme.R"))
OUT <- "results/popularity_dial"; DSN <- c("m3d", "ecomac", "k562", "hepg2"); DSL <- c(m3d = "M3D (E. coli)", ecomac = "EcoMAC (E. coli)", k562 = "K562 (human)", hepg2 = "HepG2 (human)")
wcsv <- function(x, f) utils::write.csv(x, file.path(OUT, f), row.names = FALSE)
rd <- function(stem) do.call(rbind, lapply(DSN, function(d) utils::read.csv(file.path(OUT, sprintf("%s_%s.csv", stem, d)), stringsAsFactors = FALSE)))
CE <- rd("cells"); DG <- rd("diagnostics"); CV <- rd("pi_convergence"); G1 <- rd("gate_g1"); G2 <- rd("gate_g2")
o <- order(match(CE$dataset, DSN), match(CE$attention, c("local", "unit temperature")), CE$alpha, match(CE$clip, c("yes", "no"))); CE <- CE[o, ]; rownames(CE) <- NULL; stopifnot(nrow(CE) == 48L)
G2$criterion_met <- ifelse(G2$pair_set == "union" & G2$attention == "unit temperature", G2$pearson >= 0.99 & G2$spearman >= 0.99, NA)   # the criterion applies to unit temperature; local is descriptive
wcsv(CE, "cells.csv"); wcsv(DG, "diagnostics.csv"); wcsv(CV, "pi_convergence.csv"); wcsv(G1, "gate_g1.csv"); wcsv(G2, "gate_g2.csv")
## ---- regret ------------------------------------------------------------------------------------------------------------------------------------------
pp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); rg <- utils::read.csv("results/sparse_attention_arms/regret_summary.csv", stringsAsFactors = FALSE)
REFID <- rg$id[rg$role == "reference"]; stopifnot(setequal(REFID, c("CLR", "FLAT50", "G_T+0.00", "local", "symlog", "tcaCLR2", "V2")))
CE$Q <- CE$tf_gene * CE$comembership; qa <- list(); qb <- list(); bi <- list()
for (d in DSN) { Qr <- vapply(REFID, function(id) { r <- pp[pp$dataset == d & pp$method_id == id, ]; r$tf_gene_aupr_over_base * r$comembership_aupr_over_base }, 0); qa[[d]] <- max(Qr); bi[[d]] <- REFID[which.max(Qr)]; qb[[d]] <- max(Qr, CE$Q[CE$dataset == d]) }
CE$Q_best_fixed_reference_set <- unlist(qa)[CE$dataset]; CE$best_reference_is <- unlist(bi)[CE$dataset]; CE$Q_best_reference_set_plus_48_cells <- unlist(qb)[CE$dataset]
CE$regret_fixed_reference_set <- 1 - CE$Q / CE$Q_best_fixed_reference_set; CE$regret_reference_set_plus_48_cells <- 1 - CE$Q / CE$Q_best_reference_set_plus_48_cells
RG <- CE[, c("dataset", "attention", "alpha", "clip", "tf_gene", "comembership", "Q", "Q_best_fixed_reference_set", "best_reference_is", "regret_fixed_reference_set", "Q_best_reference_set_plus_48_cells", "regret_reference_set_plus_48_cells")]
wcsv(RG, "regret.csv")
## ---- predictions -------------------------------------------------------------------------------------------------------------------------------------
cv <- function(d, a, al, cl, m) CE[[m]][CE$dataset == d & CE$attention == a & CE$alpha == al & CE$clip == cl]; PR <- list()
add <- function(p, clause, d, cl, detail, held) PR[[length(PR) + 1L]] <<- data.frame(prediction = p, clause = clause, dataset = d, clip = cl, detail = detail, held = held, stringsAsFactors = FALSE)
for (d in c("m3d", "ecomac")) for (cl in c("yes", "no")) { x <- vapply(c(0, 0.5, 1), function(al) cv(d, "unit temperature", al, cl, "comembership"), 0)
  add("P1", "unit temperature co-membership strictly decreases alpha 0 -> 0.5 -> 1", d, cl, sprintf("%.4f, %.4f, %.4f", x[1], x[2], x[3]), x[1] > x[2] && x[2] > x[3]) }
for (d in c("k562", "hepg2")) for (cl in c("yes", "no")) { a0 <- function(m) cv(d, "unit temperature", 0, cl, m); a5 <- function(m) cv(d, "unit temperature", 0.5, cl, m)
  rt <- a5("tf_gene") / a0("tf_gene") - 1; rc <- a5("complexes") / a0("complexes") - 1
  add("P2", "unit temperature alpha 0.5 vs 0: TF-to-gene within 5 percent", d, cl, sprintf("%.4f vs %.4f (%+.2f%%)", a5("tf_gene"), a0("tf_gene"), 100 * rt), abs(rt) <= 0.05)
  add("P2", "unit temperature alpha 0.5 vs 0: complexes within 5 percent", d, cl, sprintf("%.4f vs %.4f (%+.2f%%)", a5("complexes"), a0("complexes"), 100 * rc), abs(rc) <= 0.05)
  add("P2", "unit temperature alpha 0.5 vs 0: co-membership at least as high", d, cl, sprintf("%.4f vs %.4f (%+.2f%%)", a5("comembership"), a0("comembership"), 100 * (a5("comembership") / a0("comembership") - 1)), a5("comembership") >= a0("comembership")) }
# P3: each cell against its clip partner, all available scores
ms <- c("tf_gene", "comembership", "complexes"); CE$max_rel_change_vs_clip_partner <- NA_real_
for (k in seq_len(nrow(CE))) { p <- which(CE$dataset == CE$dataset[k] & CE$attention == CE$attention[k] & CE$alpha == CE$alpha[k] & CE$clip != CE$clip[k]); x <- unlist(CE[k, ms]); y <- unlist(CE[p, ms]); ok <- !is.na(x) & !is.na(y); CE$max_rel_change_vs_clip_partner[k] <- max(abs(x[ok] - y[ok]) / ifelse(CE$clip[k] == "yes", x[ok], y[ok])) }
n3 <- sum(CE$max_rel_change_vs_clip_partner < 0.03); add("P3", "clip yes vs no changes every score by under 3 percent in at least 80 percent of 48 cells", "all", "both", sprintf("%d of 48 cells (%.1f%%)", n3, 100 * n3 / 48), n3 / 48 >= 0.8)
sdp <- function(d) DG$sd_log_pi[DG$dataset == d & DG$attention == "unit temperature"]
add("P4", "sd of log pi (unit temperature): EcoMAC >= M3D", "ecomac,m3d", NA, sprintf("%.4f vs %.4f", sdp("ecomac"), sdp("m3d")), sdp("ecomac") >= sdp("m3d"))
add("P4", "sd of log pi (unit temperature): M3D > K562", "m3d,k562", NA, sprintf("%.4f vs %.4f", sdp("m3d"), sdp("k562")), sdp("m3d") > sdp("k562"))
add("P4", "sd of log pi (unit temperature): M3D > HepG2", "m3d,hepg2", NA, sprintf("%.4f vs %.4f", sdp("m3d"), sdp("hepg2")), sdp("m3d") > sdp("hepg2"))
for (d in DSN) for (cl in c("yes", "no")) { a0 <- cv(d, "local", 0, cl, "tf_gene"); a5 <- cv(d, "local", 0.5, cl, "tf_gene"); rt <- a5 / a0 - 1
  if (d %in% c("m3d", "ecomac")) add("P5", "local TF-to-gene alpha 0.5 above alpha 0", d, cl, sprintf("%.4f vs %.4f (%+.2f%%)", a5, a0, 100 * rt), a5 > a0)
  else add("P5", "local TF-to-gene alpha 0.5 within 5 percent of alpha 0", d, cl, sprintf("%.4f vs %.4f (%+.2f%%)", a5, a0, 100 * rt), abs(rt) <= 0.05) }
PR <- do.call(rbind, PR); wcsv(PR, "predictions.csv"); wcsv(CE[, c("dataset", "attention", "alpha", "clip", "tf_gene", "comembership", "complexes", "unreachable_share", "n_genes_pi_zero", "max_rel_change_vs_clip_partner")], "cells.csv")
## ---- figure ------------------------------------------------------------------------------------------------------------------------------------------
L <- do.call(rbind, lapply(ms, function(m) data.frame(CE[, c("dataset", "attention", "alpha", "clip")], metric = m, value = CE[[m]], stringsAsFactors = FALSE))); L <- L[!is.na(L$value), ]
ML <- c(tf_gene = "Transcription factor to gene", comembership = "Co-membership in a regulon", complexes = "Protein complexes (human only)")
L$dsl <- factor(DSL[L$dataset], levels = DSL); L$mlab <- factor(ML[L$metric], levels = ML); L$grp <- paste(L$attention, L$clip)
ST <- do.call(rbind, lapply(DSN, function(d) { f <- function(id, al, what) { r <- if (id == "G_T+0.00_symlog") utils::read.csv(sprintf("results/symlog_unit_cell/points_%s.csv", d), stringsAsFactors = FALSE) else pp[pp$dataset == d & pp$method_id == id, ]
    data.frame(dataset = d, alpha = al, what = what, tf_gene = r$tf_gene_aupr_over_base, comembership = r$comembership_aupr_over_base, complexes = r$complexes_aupr_over_base, attention = if (grepl("^G_T", id)) "unit temperature" else "local", stringsAsFactors = FALSE) }
  rbind(f("local", 0, "Stored registered read-out (alpha 0, clipped)"), f("G_T+0.00", 0, "Stored registered read-out (alpha 0, clipped)"), f("symlog", 0.5, "Stored symmetrised-log read-out"), f("G_T+0.00_symlog", 0.5, "Stored symmetrised-log read-out")) }))
S <- do.call(rbind, lapply(ms, function(m) data.frame(ST[, c("dataset", "alpha", "what", "attention")], metric = m, value = ST[[m]], stringsAsFactors = FALSE))); S <- S[!is.na(S$value), ]; S$dsl <- factor(DSL[S$dataset], levels = DSL); S$mlab <- factor(ML[S$metric], levels = ML)
acol <- c(local = pal[["blue"]], `unit temperature` = pal[["orange"]]); alab <- c(local = "Registered local attention (10 effective partners per gene)", `unit temperature` = "Unit temperature attention (one global temperature, tau = 1)")
fig <- ggplot(L, aes(alpha, value, colour = attention, linetype = clip, group = grp)) + geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
  geom_point(data = S, aes(alpha, value, shape = what), inherit.aes = FALSE, size = 4.2, stroke = 0.8, colour = ink[["primary"]], fill = NA) +
  facet_grid(mlab ~ dsl, scales = "free_y") + scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_colour_manual(values = acol, labels = alab, name = "Attention rule") +
  scale_linetype_manual(values = c(yes = "solid", no = "dashed"), labels = c(yes = "Solid: negative z-scores set to 0 (registered clipping)", no = "Dashed: no clipping"), name = "Clipping") +
  scale_shape_manual(values = c(`Stored registered read-out (alpha 0, clipped)` = 1, `Stored symmetrised-log read-out` = 5), name = "Stored points (open marks)") +
  labs(x = "Popularity dial alpha (0 = registered read-out; 0.5 = about the symmetrised-log read-out; 1 = exactly symmetric kernel for a reversible walk)", y = "Area under the precision-recall curve relative to random (higher is better)",
       title = "Subtracting alpha x log stationary probability of the target gene from log nine-step walk probability", subtitle = "Descriptive; all truth sets spent. E. coli: RegulonDB strong/confirmed (same-operon pairs dropped from co-membership); human: DoRothEA A-B regulons, CORUM (K562) and HepG2 complex set.",
       caption = "Stationary probability = long-run share of time a random walk with the attention matrix spends on a gene. Panel scales differ.") +
  theme_clr(9) + theme(legend.position = "bottom", legend.box = "vertical", plot.subtitle = element_text(size = rel(0.8)), plot.title = element_text(size = rel(1.0)), axis.title.x = element_text(size = rel(0.85)))
ggsave(file.path(OUT, "popularity_dial.png"), fig, width = 12, height = 8, dpi = 200, bg = "white")
f3 <- function(x, d = 3) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d)); print(CE[, c("dataset", "attention", "alpha", "clip", "tf_gene", "comembership", "complexes", "unreachable_share")], digits = 5, row.names = FALSE)
print(RG[, c("dataset", "attention", "alpha", "clip", "Q", "regret_fixed_reference_set", "regret_reference_set_plus_48_cells")], digits = 4, row.names = FALSE); print(PR, row.names = FALSE); print(DG, digits = 4); print(CV, digits = 4); print(G2[G2$pair_set %in% c("union", "all_pairs"), ], digits = 5); print(G1[, c("dataset", "check", "abs_diff", "pass")], digits = 3)
