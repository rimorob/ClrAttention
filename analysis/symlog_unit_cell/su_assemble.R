#!/usr/bin/env Rscript
# Assemble the 2 x 2 table, regret, predictions and figure of the unit-temperature x symmetrised-log cell (docs/plans/unit_temperature_symlog_cell_plan.md). DESCRIPTIVE.
suppressPackageStartupMessages(source("analysis/plot_theme.R"))
OUT <- "results/symlog_unit_cell"; DSN <- c("m3d", "ecomac", "k562", "hepg2"); DSL <- c(m3d = "M3D (E. coli)", ecomac = "EcoMAC (E. coli)", k562 = "K562 (human)", hepg2 = "HepG2 (human)")
pp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); rg <- utils::read.csv("results/sparse_attention_arms/regret_summary.csv", stringsAsFactors = FALSE)
s2 <- utils::read.csv("results/sparse_attention_arms/stage2_scores.csv", stringsAsFactors = FALSE)
N <- do.call(rbind, lapply(DSN, function(d) utils::read.csv(file.path(OUT, sprintf("points_%s.csv", d)), stringsAsFactors = FALSE))); gl_wcsv <- function(x, f) utils::write.csv(x, f, row.names = FALSE)
REFID <- rg$id[rg$role == "reference"]; stopifnot(setequal(REFID, c("CLR", "FLAT50", "G_T+0.00", "local", "symlog", "tcaCLR2", "V2")))
CELL <- c(local = "Registered local attention, registered read-out", `G_T+0.00` = "Unit temperature attention, registered read-out", symlog = "Registered local attention, symmetrised-log read-out", `G_T+0.00_symlog` = "Unit temperature attention, symmetrised-log read-out")
rows <- list(); reg <- list()
for (ds in DSN) {
  g <- function(id) { if (id == "G_T+0.00_symlog") N[N$dataset == ds, ] else pp[pp$dataset == ds & pp$method_id == id, ] }
  for (id in names(CELL)) { r <- g(id); rows[[length(rows) + 1L]] <- data.frame(dataset = ds, cell = CELL[[id]], method_id = id, tf_gene_aupr_over_base = r$tf_gene_aupr_over_base, comembership_aupr_over_base = r$comembership_aupr_over_base,
    complexes_aupr_over_base = r$complexes_aupr_over_base, stringsAsFactors = FALSE) }
  Qr <- vapply(REFID, function(id) { r <- pp[pp$dataset == ds & pp$method_id == id, ]; r$tf_gene_aupr_over_base * r$comembership_aupr_over_base }, 0)
  n <- N[N$dataset == ds, ]; Q <- n$tf_gene_aupr_over_base * n$comembership_aupr_over_base; qb <- max(Qr, Q); qs <- s2$Q_best_in_reference_set_and_arms[s2$dataset == ds][1]; qa <- max(qs, Q)
  reg[[ds]] <- data.frame(dataset = ds, Q_new = Q, Q_best_reference_set_plus_cell = qb, best_is = if (Q >= max(Qr)) "the new cell" else REFID[which.max(Qr)], regret = 1 - Q / qb, Q_best_with_arms_plus_cell = qa, regret_with_arms = 1 - Q / qa,
                          regret_unit_temperature_registered = 1 - Qr[["G_T+0.00"]] / qb, regret_symlog_local = 1 - Qr[["symlog"]] / qb, stringsAsFactors = FALSE) }
FC <- do.call(rbind, rows); RG <- do.call(rbind, reg); rownames(RG) <- NULL
gl_wcsv(N, file.path(OUT, "points.csv")); gl_wcsv(FC, file.path(OUT, "four_cells.csv")); gl_wcsv(RG, file.path(OUT, "regret.csv"))
## predictions
pr <- list(); for (ds in DSN) { u <- FC[FC$dataset == ds & FC$method_id == "G_T+0.00", ]; n <- FC[FC$dataset == ds & FC$method_id == "G_T+0.00_symlog", ]; h <- ds %in% c("k562", "hepg2")
  pr[[length(pr) + 1L]] <- data.frame(dataset = ds, clause = c("(i) co-membership of new cell >= unit temperature registered", "(ii) TF-to-gene of new cell < unit temperature registered", "(iii) complexes of new cell < unit temperature registered (human only)", "(iv) regret <= 5 percent"),
    new = c(n$comembership_aupr_over_base, n$tf_gene_aupr_over_base, if (h) n$complexes_aupr_over_base else NA, RG$regret[RG$dataset == ds]), comparison = c(u$comembership_aupr_over_base, u$tf_gene_aupr_over_base, if (h) u$complexes_aupr_over_base else NA, 0.05),
    held = c(n$comembership_aupr_over_base >= u$comembership_aupr_over_base, n$tf_gene_aupr_over_base < u$tf_gene_aupr_over_base, if (h) n$complexes_aupr_over_base < u$complexes_aupr_over_base else NA, RG$regret[RG$dataset == ds] <= 0.05), stringsAsFactors = FALSE) }
PR <- do.call(rbind, pr); gl_wcsv(PR, file.path(OUT, "predictions.csv"))
## figure
FC$dsl <- factor(DSL[FC$dataset], levels = DSL); clr <- pp[pp$method_id == "CLR", ]; clr$dsl <- factor(DSL[clr$dataset], levels = DSL)
FC$row <- ifelse(FC$method_id %in% c("local", "symlog"), "Registered local attention (10 effective partners per gene)", "Unit temperature attention (one global temperature, tau = 1)")
FC$col <- ifelse(FC$method_id %in% c("local", "G_T+0.00"), "Registered read-out", "Symmetrised-log read-out")
FC$short <- c(local = "local, registered", symlog = "local, symmetrised-log", `G_T+0.00` = "unit temperature, registered", `G_T+0.00_symlog` = "unit temperature, symmetrised-log")[FC$method_id]
FC$isnew <- FC$method_id == "G_T+0.00_symlog"
cols <- c(`Registered read-out` = pal[["blue"]], `Symmetrised-log read-out` = pal[["red"]]); shp <- c(`Registered local attention (10 effective partners per gene)` = 21, `Unit temperature attention (one global temperature, tau = 1)` = 24)
fig <- ggplot(FC, aes(tf_gene_aupr_over_base, comembership_aupr_over_base)) +
  geom_point(aes(colour = col, shape = row, fill = col), size = 3.2, stroke = 0.9) + geom_point(data = FC[FC$isnew, ], shape = 1, size = 6, stroke = 0.9, colour = ink[["primary"]]) +
  geom_point(data = clr, aes(tf_gene_aupr_over_base, comembership_aupr_over_base), shape = 23, size = 3.6, fill = pal[["orange"]], colour = ink[["primary"]], stroke = 0.6, inherit.aes = FALSE) +
  ggrepel::geom_text_repel(aes(label = short, colour = col), size = 2.3, box.padding = 0.5, min.segment.length = 0.1, segment.size = 0.2, seed = 4, max.overlaps = Inf, show.legend = FALSE) +
  ggrepel::geom_text_repel(data = clr, aes(tf_gene_aupr_over_base, comembership_aupr_over_base, label = "CLR (2007 reference)"), size = 2.3, colour = ink[["primary"]], box.padding = 0.5, min.segment.length = 0.1, segment.size = 0.2, seed = 4, inherit.aes = FALSE) +
  facet_wrap(~dsl, scales = "free", ncol = 2) + scale_colour_manual(values = cols, name = "Read-out (columns of the design)") + scale_fill_manual(values = c(`Registered read-out` = pal[["blue"]], `Symmetrised-log read-out` = pal[["red"]]), guide = "none") +
  scale_shape_manual(values = shp, name = "Attention rule (rows of the design)") + scale_x_continuous(expand = expansion(mult = 0.2)) + scale_y_continuous(expand = expansion(mult = 0.15)) +
  labs(x = "Transcription factor to gene: area under the precision-recall curve relative to random", y = "Co-membership in a regulon: area under the\nprecision-recall curve relative to random",
       title = "Two attention rules by two read-outs: the four cells, per dataset", subtitle = "Ring: the cell added here (unit temperature attention with the symmetrised-log read-out). Orange diamond: CLR. Up and to the right is better on both scores.",
       caption = "Descriptive. Truth sets are spent: E. coli RegulonDB strong/confirmed (same-operon pairs dropped from co-membership), human DoRothEA A-B regulons. Axes differ by panel.") +
  theme_clr(9) + theme(legend.position = "bottom", legend.box = "vertical", plot.subtitle = element_text(size = rel(0.85)))
ggsave(file.path(OUT, "four_cells.png"), fig, width = 9, height = 8, dpi = 200, bg = "white")
f2 <- function(x, d = 3) ifelse(is.na(x), "-", formatC(x, format = "f", digits = d)); cat("\n"); print(FC[, c("dataset", "method_id", "tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base")], digits = 5, row.names = FALSE); print(RG, digits = 4, row.names = FALSE); print(PR, digits = 5, row.names = FALSE)
