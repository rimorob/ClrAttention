#!/usr/bin/env Rscript
# Pareto-frontier figure (DESCRIPTIVE ONLY; no claim): assembles results/pareto/points_<ds>.csv (pa_ecoli.R, pa_human.R) and draws, per dataset panel,
# x = restricted TF-to-gene AUPR/base vs y = pooled regulon co-membership AUPR/base, with the Pareto frontier (non-dominated points, higher is better on both
# axes, over every plotted point including ladder rungs) as a staircase. Second version: both axes as ratio to CLR of the same panel, log scale.
# Human extension (docs/plans/pareto_human_extension_plan.md): also reads points_<k562|hepg2>_<family>.csv; complexes (human panels) as a table column, not plotted.
# Outputs: results/pareto/pareto_points.csv (tidy, every plotted point and its source file), pareto_frontier.png, pareto_frontier_ratio_to_clr.png (300 dpi).
#   Rscript analysis/pareto/pa_figure.R
source("analysis/plot_theme.R")
OUT <- "results/pareto"
DS <- c(m3d = "M3D (E. coli): RegulonDB strong/confirmed", ecomac = "EcoMAC (E. coli): RegulonDB strong/confirmed",
        k562 = "K562 (human, Perturb-seq bulk): DoRothEA A-B", hepg2 = "HepG2 (human): DoRothEA A-B")
fs <- file.path(OUT, sprintf("points_%s.csv", names(DS))); have <- file.exists(fs); if (!all(have)) message("missing panels: ", paste(names(DS)[!have], collapse = ", "))
# human extension (docs/plans/pareto_human_extension_plan.md): points_<k562|hepg2>_<symlog|flat50|global|local>.csv (analysis/pareto/pa_human_ext.R), written only when their gate passed
fx <- c(file.path(OUT, sprintf("points_%s_%s.csv", rep(c("k562", "hepg2"), each = 4), c("symlog", "flat50", "global", "local"))),
        file.path(OUT, "points_hepg2_baselines.csv")); hx <- file.exists(fx)   # HepG2 GENIE3 / GRNBoost2 / PIDC: analysis/pareto/pa_hepg2_baselines.R
if (!all(hx)) message("missing extension files: ", paste(basename(fx[!hx]), collapse = ", "))
CX <- c("truth_complexes", "complexes_aupr_over_base", "n_pairs_complexes", "n_pos_complexes")   # complexes read-out: human panels only, a table column, not plotted
P <- do.call(rbind, lapply(c(fs[have], fx[hx]), function(f) { d <- utils::read.csv(f, stringsAsFactors = FALSE); for (k in setdiff(CX, names(d))) d[[k]] <- NA; d })); P$ladder[is.na(P$ladder)] <- ""
stopifnot(!anyDuplicated(paste(P$dataset, P$method_id)))
P$panel <- factor(DS[P$dataset], levels = DS[names(DS)[have]])

## ---- frontier (non-dominated: no other point at least as good on both axes and strictly better on one) ------------------------------------------------
nondom <- function(x, y) vapply(seq_along(x), function(k) !any((x >= x[k] & y >= y[k]) & (x > x[k] | y > y[k])), NA)
P <- do.call(rbind, lapply(split(P, P$dataset), function(d) {
  clr <- d[d$method_id == "CLR", ]; stopifnot(nrow(clr) == 1L)
  d$tf_gene_ratio_to_clr <- d$tf_gene_aupr_over_base / clr$tf_gene_aupr_over_base; d$comembership_ratio_to_clr <- d$comembership_aupr_over_base / clr$comembership_aupr_over_base
  d$complexes_ratio_to_clr <- d$complexes_aupr_over_base / clr$complexes_aupr_over_base
  d$on_frontier <- nondom(d$tf_gene_aupr_over_base, d$comembership_aupr_over_base); d }))
P <- P[order(match(P$dataset, names(DS)), P$family != "reference", P$ladder != "", P$method_id), ]; rownames(P) <- NULL
cols <- c("dataset", "panel", "truth_tf_gene", "truth_comembership", "method_id", "method_label", "family", "ladder", "ladder_value", "tf_gene_aupr_over_base", "comembership_aupr_over_base",
          "tf_gene_ratio_to_clr", "comembership_ratio_to_clr", "on_frontier", "truth_complexes", "complexes_aupr_over_base", "complexes_ratio_to_clr",
          "n_pairs_tf_gene", "n_pos_tf_gene", "n_pairs_comembership", "n_pos_comembership", "n_pairs_complexes", "n_pos_complexes", "provenance", "source_file")
gl <- P[, cols]; gl$panel <- as.character(gl$panel); utils::write.csv(gl, file.path(OUT, "pareto_points.csv"), row.names = FALSE)

## ---- drawing ----------------------------------------------------------------------------------------------------------------------------------------
FAM_COL <- c("reference" = pal[["orange"]], "tcaCLR" = pal[["violet"]], "attention variant" = pal[["blue"]], "external baseline" = ink[["secondary"]],
             "global-temperature ladder" = pal[["magenta"]], "local width ladder" = pal[["yellow"]])
FAM_LAB <- c("reference" = "CLR, 2007 reference", "tcaCLR" = "tcaCLR family", "attention variant" = "Other attention constructions", "external baseline" = "External baselines",
             "global-temperature ladder" = "Global-temperature ladder (13 temperatures, walk 9 steps)", "local width ladder" = "Local width ladder (13 widths, walk 9 steps)")
# ladder rungs carrying a text label (plus any rung on the frontier)
LAB_G <- c(-4, -2, 0, 2); LAB_L <- c(2, 8, 32, 128)
lab_of <- function(d) { s <- d$method_label
  g <- d$ladder == "global-temperature ladder"; s[g] <- sprintf("log2 temperature %+g", log2(d$ladder_value[g]))
  l <- d$ladder == "local width ladder"; s[l] <- sprintf("%g effective partners", d$ladder_value[l])
  show <- d$ladder == "" | d$on_frontier | (g & round(log2(d$ladder_value), 3) %in% LAB_G) | (l & d$ladder_value %in% LAB_L)
  ifelse(show, s, "") }

stair <- function(d, xv, yv, lims) {   # staircase through the frontier, extended to the panel edges
  f <- d[d$on_frontier, ]; f <- f[order(f[[xv]], -f[[yv]]), ]; n <- nrow(f)
  xs <- c(lims$x0, rep(f[[xv]], each = 2)); ys <- c(f[[yv]][1], as.vector(rbind(f[[yv]], c(f[[yv]][-1], lims$y0))))
  data.frame(panel = d$panel[1], x = xs, y = ys) }

draw <- function(P, xv, yv, xlab, ylab, title, logs = FALSE, out) {
  P$lab <- ""; for (ds in unique(P$dataset)) { k <- which(P$dataset == ds); P$lab[k] <- lab_of(P[k, ]) }
  P$fam <- ifelse(P$ladder != "", P$ladder, P$family)
  lims <- lapply(split(P, P$panel, drop = TRUE), function(d) { rx <- range(d[[xv]]); ry <- range(d[[yv]])
    if (logs) list(x0 = rx[1] / 1.03, y0 = ry[1] / 1.01) else list(x0 = rx[1] - 0.04 * diff(rx), y0 = ry[1] - 0.04 * diff(ry)) })
  ST <- do.call(rbind, lapply(names(lims), function(p) stair(P[P$panel == p, ], xv, yv, lims[[p]]))); ST$panel <- factor(ST$panel, levels = levels(P$panel))
  LD <- P[P$ladder != "", ]; LD <- LD[order(LD$dataset, LD$ladder, LD$ladder_value), ]
  pts <- P[P$ladder == "" & P$method_id != "CLR", ]; ref <- P[P$method_id == "CLR", ]; fr <- P[P$on_frontier, ]
  p <- ggplot(P, aes(.data[[xv]], .data[[yv]])) +
    { if (logs) list(geom_hline(yintercept = 1, colour = ink[["muted"]], linewidth = 0.3, linetype = "dashed"), geom_vline(xintercept = 1, colour = ink[["muted"]], linewidth = 0.3, linetype = "dashed")) } +
    geom_path(data = ST, aes(x, y), colour = ink[["primary"]], linewidth = 0.45, linetype = "22", inherit.aes = FALSE) +
    geom_path(data = LD, aes(group = interaction(dataset, ladder), colour = fam), linewidth = 0.7, alpha = 0.85) +
    geom_point(data = LD, aes(colour = fam), size = 1.1) +
    geom_point(data = fr, shape = 21, size = 4.6, stroke = 0.7, colour = ink[["primary"]], fill = NA) +
    geom_point(data = pts, aes(colour = fam), size = 2.4) +
    geom_point(data = ref, shape = 23, size = 3.6, fill = pal[["orange"]], colour = ink[["primary"]], stroke = 0.6) +
    ggrepel::geom_label_repel(data = P[P$lab != "", ], aes(label = lab, colour = fam, fontface = ifelse(on_frontier, "bold", "plain")), size = 2.25, max.overlaps = Inf,
                             fill = scales::alpha(ink[["surface"]], 0.85), label.size = 0, linewidth = 0, label.padding = 0.08, label.r = 0,
                             box.padding = 0.32, point.padding = 0.25, min.segment.length = 0, segment.colour = ink[["muted"]], segment.size = 0.25, seed = 7, show.legend = FALSE) +
    facet_wrap(~panel, ncol = 2, scales = "free") +
    scale_colour_manual(values = FAM_COL, labels = FAM_LAB[setdiff(names(FAM_COL), "reference")], breaks = setdiff(names(FAM_COL), "reference"), name = NULL) +
    labs(x = xlab, y = ylab, title = title,
         subtitle = "Each point is one method's score on the two read-outs; circled points are on the Pareto frontier (dotted staircase; higher is better on both axes). Orange diamond = CLR (2007 reference). Descriptive only.",
         caption = paste("Restricted TF-to-gene universe = known regulators x genes with at least one known edge in that truth. Co-membership on E. coli drops same-operon pairs.",
                         "Ladders on all four panels (human rungs rebuilt with the existing code). Complexes (human panels) are a column of results/pareto/pareto_points.csv, not plotted.", sep = "\n")) +
    theme_clr(10) + theme(legend.position = "bottom", plot.subtitle = element_text(size = rel(0.8))) + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 2.5)))
  if (logs) p <- p + scale_x_log10() + scale_y_log10()
  save_fig(p, out, width = 14, height = 11.5, dpi = 300) }

draw(P, "tf_gene_aupr_over_base", "comembership_aupr_over_base",
     "TF-to-gene AUPR / base rate (ratio; restricted universe; 1 = random)", "Pooled regulon co-membership AUPR / base rate (ratio; 1 = random)",
     "Two read-outs of every method: TF-to-gene accuracy against regulon co-membership", FALSE, file.path(OUT, "pareto_frontier.png"))
draw(P, "tf_gene_ratio_to_clr", "comembership_ratio_to_clr",
     "TF-to-gene AUPR / base rate, ratio to CLR of the same panel (log scale)", "Pooled regulon co-membership AUPR / base rate, ratio to CLR (log scale)",
     "Two read-outs of every method, relative to CLR (2007 reference = 1, 1)", TRUE, file.path(OUT, "pareto_frontier_ratio_to_clr.png"))
fr <- P[P$on_frontier, c("dataset", "method_label", "tf_gene_aupr_over_base", "comembership_aupr_over_base")]; print(fr, digits = 4, row.names = FALSE)
