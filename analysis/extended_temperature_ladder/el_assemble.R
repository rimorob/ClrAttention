#!/usr/bin/env Rscript
# Extended global-temperature ladder: assemble points table and figure (docs/plans/extended_temperature_ladder_plan.md). DESCRIPTIVE ONLY.
# Reads results/pareto_extended_ladder/points_<ds>.csv (new points; the log2 tau +2 row is the recomputed gate point) and results/pareto/pareto_points.csv
# (stored ladder points G_T-4.00 ... G_T+2.00, CLR, local, FLAT50), mean effective partners of the stored points from results/global_temp_ladder/<ds>/tau_table.csv.
#   Rscript analysis/extended_temperature_ladder/el_assemble.R
suppressPackageStartupMessages(source("analysis/plot_theme.R"))
OUT <- "results/pareto_extended_ladder"; DSN <- c("m3d", "ecomac", "k562", "hepg2")
TITLE <- c(m3d = "M3D: E. coli expression compendium", ecomac = "EcoMAC: E. coli expression compendium (batch-corrected)",
           k562 = "K562: human leukaemia cells (Perturb-seq, pooled)", hepg2 = "HepG2: human liver cancer cells")
TRUTH <- c(m3d = "RegulonDB strong/confirmed", ecomac = "RegulonDB strong/confirmed", k562 = "DoRothEA A-B regulons", hepg2 = "DoRothEA A-B regulons")
pp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE)
rows <- list(); refs <- list()
for (ds in DSN) {
  p <- pp[pp$dataset == ds, ]; tt <- utils::read.csv(sprintf("results/global_temp_ladder/%s/tau_table.csv", ds), stringsAsFactors = FALSE)
  st <- p[grepl("^G_T", p$method_id) & p$method_id != "G_V2", ]; l2 <- round(log2(st$ladder_value), 2)
  rows[[length(rows) + 1L]] <- data.frame(dataset = ds, log2_tau = l2, tf_gene_aupr_over_base = st$tf_gene_aupr_over_base, comembership_aupr_over_base = st$comembership_aupr_over_base,
    effective_partners_mean = tt$eff_mean[match(sprintf("T%+.2f", l2), tt$op)], source = "stored ladder point (results/pareto/pareto_points.csv)", stringsAsFactors = FALSE)
  nw <- utils::read.csv(file.path(OUT, sprintf("points_%s.csv", ds)), stringsAsFactors = FALSE); g2 <- nw[nw$log2_tau == 2, ]; stopifnot(nrow(g2) == 1L)
  stopifnot(abs(g2$tf_gene_aupr_over_base - st$tf_gene_aupr_over_base[l2 == 2]) <= 1e-9, abs(g2$comembership_aupr_over_base - st$comembership_aupr_over_base[l2 == 2]) <= 1e-9)
  nw <- nw[nw$log2_tau > 2, ]
  rows[[length(rows) + 1L]] <- data.frame(dataset = ds, log2_tau = nw$log2_tau, tf_gene_aupr_over_base = nw$tf_gene_aupr_over_base, comembership_aupr_over_base = nw$comembership_aupr_over_base,
    effective_partners_mean = nw$effective_partners_mean, source = "new point (this extension)", stringsAsFactors = FALSE)
  for (id in c("CLR", "local", "FLAT50")) { r <- p[p$method_id == id, ]; refs[[length(refs) + 1L]] <- data.frame(dataset = ds, id = id, x = r$tf_gene_aupr_over_base, y = r$comembership_aupr_over_base, stringsAsFactors = FALSE) }
}
P <- do.call(rbind, rows); R <- do.call(rbind, refs); P <- P[order(match(P$dataset, DSN), P$log2_tau), ]
RN <- c(CLR = "CLR (2007 reference)", local = "Local attention (registered method)", FLAT50 = "Flat attention over the top 50 partners (infinite temperature)")
out <- rbind(P, data.frame(dataset = R$dataset, log2_tau = NA_real_, tf_gene_aupr_over_base = R$x, comembership_aupr_over_base = R$y, effective_partners_mean = NA_real_,
  source = paste("reference, stored:", RN[R$id]), stringsAsFactors = FALSE))
utils::write.csv(out, file.path(OUT, "extended_ladder_points.csv"), row.names = FALSE)

KIND <- c("Ladder points scored earlier (log2 tau -4 to +2)", "New points (log2 tau +3 to +8)"); P$kind <- factor(ifelse(P$log2_tau <= 2, KIND[1], KIND[2]), levels = KIND)
HL <- c("Flat attention over the top 50 partners (infinite temperature)", "CLR (2007 reference)"); LT <- stats::setNames(c("dashed", "dotted"), HL)
xlab <- "log2 of the temperature tau (0 = unit temperature)"
left <- function(ds, yvar, ylab, refcol) {
  d <- P[P$dataset == ds, ]; r <- R[R$dataset == ds, ]; hl <- data.frame(ref = factor(HL, levels = HL), y = c(r[[refcol]][r$id == "FLAT50"], r[[refcol]][r$id == "CLR"]))
  ggplot(d, aes(log2_tau, .data[[yvar]])) + geom_hline(data = hl, aes(yintercept = y, linetype = ref), colour = ink[["secondary"]], linewidth = 0.5) +
    geom_line(colour = pal[["violet"]], linewidth = 0.6) + geom_point(aes(shape = kind, fill = kind), colour = pal[["violet"]], size = 2.2, stroke = 0.8) +
    scale_shape_manual(values = c(21, 21), name = NULL) + scale_fill_manual(values = c(ink[["surface"]], pal[["violet"]]), name = NULL) + scale_linetype_manual(values = LT, name = NULL) +
    scale_x_continuous(breaks = seq(-4, 8, 2), limits = c(-4.3, 8.3)) + labs(x = xlab, y = ylab) + theme_clr(9) }
fig_row <- function(ds) {
  d <- P[P$dataset == ds, ]; r <- R[R$dataset == ds, ]
  a <- left(ds, "tf_gene_aupr_over_base", "Transcription factor to gene:\narea under the precision-recall\ncurve relative to random", "x") + labs(title = TITLE[[ds]], subtitle = paste("Truth sets:", TRUTH[[ds]], "(spent)")) + theme(axis.title.x = element_blank(), axis.text.x = element_blank())
  b <- left(ds, "comembership_aupr_over_base", "Co-membership in a regulon:\narea under the precision-recall\ncurve relative to random", "y")
  # the references on the y panel are on the y axis: the helper reads column x / y
  mk <- data.frame(lab = c("CLR (2007 reference)", "Local attention (registered method)", "Flat attention, top 50 (infinite temperature)"), id = c("CLR", "local", "FLAT50"),
                   x = r$x[match(c("CLR", "local", "FLAT50"), r$id)], y = r$y[match(c("CLR", "local", "FLAT50"), r$id)])
  u <- d[d$log2_tau == 0, ]; lab <- d[d$log2_tau %in% c(-4, -2, 0, 2, 3, 4, 5, 6, 8), ]; lab$txt <- sprintf("%+d", as.integer(lab$log2_tau)); lab$txt[lab$log2_tau == 0] <- "0"
  c1 <- ggplot(d, aes(tf_gene_aupr_over_base, comembership_aupr_over_base)) + geom_path(colour = pal[["violet"]], linewidth = 0.6) +
    geom_point(aes(shape = kind, fill = kind), colour = pal[["violet"]], size = 2.2, stroke = 0.8, show.legend = FALSE) + scale_shape_manual(values = c(21, 21)) + scale_fill_manual(values = c(ink[["surface"]], pal[["violet"]])) +
    ggrepel::geom_text_repel(data = lab, aes(label = txt), size = 2.6, colour = pal[["violet"]], box.padding = 0.25, min.segment.length = 0.1, segment.size = 0.2, seed = 3, max.overlaps = Inf) +
    geom_point(data = u, shape = 1, size = 5.5, stroke = 0.9, colour = ink[["primary"]]) +
    geom_point(data = mk, aes(x, y), shape = c(23, 22, 24)[match(mk$id, c("CLR", "local", "FLAT50"))], size = 3.4, stroke = 0.7, fill = c(pal[["orange"]], ink[["secondary"]], pal[["green"]])[match(mk$id, c("CLR", "local", "FLAT50"))], colour = ink[["primary"]]) +
    ggrepel::geom_text_repel(data = mk, aes(x, y, label = lab), size = 2.4, colour = ink[["primary"]], box.padding = 1.2, point.padding = 0.5, min.segment.length = 0, segment.size = 0.2, seed = 5, max.overlaps = Inf) +
    annotate("text", x = u$tf_gene_aupr_over_base, y = u$comembership_aupr_over_base, label = "  unit temperature", hjust = 0, vjust = 2.2, size = 2.4, colour = ink[["primary"]]) +
    scale_x_continuous(expand = expansion(mult = c(0.12, 0.3))) + labs(x = "Transcription factor to gene: area under the precision-recall curve relative to random", y = "Co-membership: area under the precision-recall\ncurve relative to random",
         title = "Path in the plane of the two scores", subtitle = "Numbers: log2 tau. Ring: unit temperature (log2 tau = 0).") + theme_clr(9)
  (a / b) | c1 }
rows_p <- lapply(DSN, fig_row)
fig <- wrap_plots(rows_p, ncol = 1) + plot_layout(guides = "collect") +
  plot_annotation(title = "How far do the two scores move as the softmax temperature is raised?",
    subtitle = "Attention weights softmax(score / tau) over each gene's top 50 positive partners, walk depth 9, then the second CLR. Weights become uniform over the 50 partners as tau grows (flat attention, dashed line).\nDescriptive only: ladder points chosen in advance, nothing selected; scores are on spent truth sets; no intervals.",
    theme = theme(plot.title = element_text(face = "bold", size = 13), plot.subtitle = element_text(size = 9, colour = ink[["secondary"]]), plot.background = element_rect(fill = ink[["surface"]], colour = NA))) & theme(legend.position = "bottom")
ggsave(file.path(OUT, "extended_ladder.png"), fig, width = 13, height = 19, dpi = 200, bg = ink[["surface"]]); ggsave(file.path(OUT, "extended_ladder.pdf"), fig, width = 13, height = 19, bg = ink[["surface"]])
cat("wrote", file.path(OUT, "extended_ladder.png"), "\n")
