#!/usr/bin/env Rscript
# Figure: Pareto-style scatter (x = TF-to-gene AUPR / base, y = pooled regulon co-membership AUPR / base), four datasets, the existing points of results/pareto/pareto_points.csv
# plus the arms scored in this study (results/sparse_attention_arms/points_<ds>.csv). Style of analysis/pareto/pa_figure.R. Descriptive only.
#   Rscript analysis/sparse_attention_arms/sa_figure.R
suppressPackageStartupMessages({ source("analysis/plot_theme.R"); source("analysis/sparse_attention_arms/sa_lib.R") })
DS <- c(m3d = "M3D (E. coli): RegulonDB strong/confirmed", ecomac = "EcoMAC (E. coli): RegulonDB strong/confirmed", k562 = "K562 (human, Perturb-seq bulk): DoRothEA A-B", hepg2 = "HepG2 (human): DoRothEA A-B")
pp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); pp$ladder[is.na(pp$ladder)] <- ""
old <- data.frame(dataset = pp$dataset, id = pp$method_id, label = pp$method_label, kind = ifelse(pp$ladder != "", "ladder", ifelse(pp$family == "external baseline", "external", "existing")), x = pp$tf_gene_aupr_over_base, y = pp$comembership_aupr_over_base, stringsAsFactors = FALSE)
SHORT <- c(CLR = "CLR (2007 reference)", local = "tcaCLR local (registered)", `G_T+0.00` = "Softmax, unit temperature (UT)", FLAT50 = "Flat attention, top 50", HCU = "Higher-criticism sets", symlog = "Symmetrised-log", tcaCLR2 = "tcaCLR2", V2 = "One global temperature (10 partners)")
old$lab <- ifelse(old$id %in% names(SHORT) & old$kind != "external", SHORT[old$id], "")
new <- do.call(rbind, lapply(names(DS), function(ds) { f <- file.path(SA$out, sprintf("points_%s.csv", ds)); if (!file.exists(f)) return(NULL); d <- utils::read.csv(f, stringsAsFactors = FALSE); d <- d[d$role %in% c("arm", "ladder"), ]; g1 <- utils::read.csv(file.path(SA$out, "stage1_gate.csv"), stringsAsFactors = FALSE)
  d$role[d$id %in% g1$id[g1$role == "arm" & !g1$pass_gate]] <- "ladder"   # tau = 1 rung of an arm that failed the gate
  data.frame(dataset = ds, id = d$id, arm = d$arm, version = d$version, role = d$role, tau = d$tau, x = d$tf_gene_aupr_over_base, y = d$comembership_aupr_over_base, stringsAsFactors = FALSE) }))
ARMLAB <- c(SPARSEMAX = "Sparsemax attention", ENTMAX15 = "1.5-entmax attention", `EB-ASH` = "Empirical Bayes (adaptive shrinkage) weights", `EB-LFDR` = "Empirical Bayes (Efron local false discovery rate) weights", BERKJONES = "Berk-Jones sets")
new$armlab <- ARMLAB[new$arm]; new$ver <- ifelse(new$role == "ladder", "scale ladder (logits s / tau, tau 2 and 4)", ifelse(new$version == "capped", "top 50 candidates", "all positive candidates"))
new$tau[new$role == "ladder" & is.na(new$tau)] <- 1; new$lab <- ifelse(new$role == "ladder", sprintf("tau %g", new$tau), ""); new$lab[new$role == "arm"] <- ifelse(new$version[new$role == "arm"] == "capped", "top 50", "uncapped")
old$panel <- factor(DS[old$dataset], levels = DS); new$panel <- factor(DS[new$dataset], levels = DS)
allp <- rbind(data.frame(dataset = old$dataset, x = old$x, y = old$y, panel = old$panel, id = old$id), data.frame(dataset = new$dataset, x = new$x, y = new$y, panel = new$panel, id = new$id))
nondom <- function(x, y) vapply(seq_along(x), function(k) !any((x >= x[k] & y >= y[k]) & (x > x[k] | y > y[k])), NA)
ST <- do.call(rbind, lapply(split(allp, allp$dataset), function(d) { d$nd <- nondom(d$x, d$y); f <- d[d$nd, ]; f <- f[order(f$x, -f$y), ]; rx <- range(d$x); ry <- range(d$y)
  data.frame(panel = d$panel[1], x = c(rx[1] - 0.04 * diff(rx), rep(f$x, each = 2)), y = c(f$y[1], as.vector(rbind(f$y, c(f$y[-1], ry[1] - 0.04 * diff(ry)))))) })); ST$panel <- factor(ST$panel, levels = DS)
cols <- c(`Sparsemax attention` = pal[["blue"]], `1.5-entmax attention` = pal[["aqua"]], `Empirical Bayes (adaptive shrinkage) weights` = pal[["red"]], `Empirical Bayes (Efron local false discovery rate) weights` = pal[["magenta"]], `Berk-Jones sets` = pal[["green"]])
base <- old[old$kind %in% c("existing") & old$id != "CLR", ]; ladd <- old[old$kind == "ladder", ]; ext <- old[old$kind == "external", ]; clr <- old[old$id == "CLR", ]
newa <- new[new$role == "arm", ]; newl <- new[new$role == "ladder", ]
# scale-ladder path: unit scale (the arm itself, tau 1) -> tau 2 -> tau 4, per arm family, capped
path <- do.call(rbind, lapply(c("SPARSEMAX", "ENTMAX15"), function(a) { u <- new[new$arm == a & new$role == "arm" & new$version == "capped", ]; l <- new[new$arm == a & new$role == "ladder", ]; l <- l[order(l$dataset, l$tau), ]
  if (!nrow(u) && !nrow(l)) return(NULL); if (nrow(u)) u$tau <- 1; rbind(u[, names(l)], l)[order(c(u$dataset, l$dataset), c(u$tau, l$tau)), ] }))
if (!is.null(path)) { path <- path[order(path$dataset, path$arm, path$tau), ]; path$armlab <- ARMLAB[path$arm] }
p <- ggplot(old, aes(x, y)) +
  geom_path(data = ST, aes(x, y), colour = ink[["primary"]], linewidth = 0.4, linetype = "22", inherit.aes = FALSE) +
  geom_point(data = ladd, colour = ink[["grid"]], size = 1.2) + geom_point(data = ext, colour = ink[["muted"]], size = 1.6, alpha = 0.6) + geom_point(data = base, colour = ink[["secondary"]], size = 2.2) +
  { if (!is.null(path)) geom_path(data = path, aes(colour = armlab, group = interaction(dataset, arm)), linewidth = 0.5, linetype = "dotted") } +
  geom_point(data = newl, aes(colour = armlab), shape = 1, size = 2.6, stroke = 0.8) +
  geom_point(data = newa, aes(colour = armlab, shape = ver), size = 3.2, stroke = 0.8) +
  geom_point(data = clr, shape = 23, size = 3.6, fill = pal[["orange"]], colour = ink[["primary"]], stroke = 0.6) +
  ggrepel::geom_label_repel(data = old[old$lab != "", ], aes(label = lab), size = 2.2, colour = ink[["secondary"]], fill = scales::alpha(ink[["surface"]], 0.85), label.size = 0, label.padding = 0.08, label.r = 0, box.padding = 0.3,
                           min.segment.length = 0, segment.colour = ink[["muted"]], segment.size = 0.25, max.overlaps = Inf, seed = 7) +
  ggrepel::geom_text_repel(data = new[new$lab != "", ], aes(label = lab, colour = armlab), size = 2.0, box.padding = 0.2, min.segment.length = 0.1, segment.size = 0.2, max.overlaps = Inf, seed = 7, show.legend = FALSE) +
  facet_wrap(~panel, ncol = 2, scales = "free") +
  scale_colour_manual(values = cols, name = "Arms of this study", drop = TRUE) + scale_shape_manual(values = c(`top 50 candidates` = 16, `all positive candidates` = 17), name = "Support") +
  labs(x = "TF-to-gene AUPR / base rate (ratio; restricted universe; 1 = random)", y = "Pooled regulon co-membership AUPR / base rate (ratio; 1 = random)",
       title = "Can the attention rule choose its own support? Sparse attention, empirical Bayes weights and Berk-Jones sets against the earlier points",
       subtitle = paste("Grey: earlier points (CLR orange diamond; ladders pale; external baselines mid-grey). Coloured: arms of this study (circle = top 50 candidates, triangle = all positive candidates; open circles and dotted path = scale ladder tau 1, 2, 4).",
                        "Dotted staircase = Pareto frontier over all plotted points. Descriptive only; spent truths.", sep = "\n"),
       caption = "Restricted TF-to-gene universe = known regulators x genes with at least one known edge in that truth. Co-membership on E. coli drops same-operon pairs. Arms that failed the truth-free support gate are not plotted.") +
  theme_clr(10) + theme(legend.position = "bottom", plot.subtitle = element_text(size = rel(0.78))) + guides(colour = guide_legend(nrow = 2, override.aes = list(size = 3)), shape = guide_legend(override.aes = list(size = 3)))
save_fig(p, file.path(SA$out, "sparse_attention_pareto.png"), width = 14, height = 11.5, dpi = 300)
