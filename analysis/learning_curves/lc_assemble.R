#!/usr/bin/env Rscript
# Learning curves (docs/plans/learning_curves_plan.md): gates, tables, predictions, figures. DESCRIPTIVE; no thresholds beyond the stated predictions.
#   Rscript analysis/learning_curves/lc_assemble.R [--out results/learning_curves]
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE); OUT <- if (length(args) >= 2 && args[1] == "--out") args[2] else "results/learning_curves"
wcsv <- function(x, f) utils::write.csv(x, file.path(OUT, f), row.names = FALSE)
ARMS <- c("A1", "A2", "A3", "A4", "A5")
LAB <- c(A1 = "A1 primary: unit temperature, unclipped", A2 = "A2 unit temperature, clipped", A3 = "A3 CLR (2007 reference)", A4 = "A4 registered local attention", A5 = "A5 local attention, symmetrised-log read-out")
OI <- c(A1 = "#0072B2", A2 = "#56B4E9", A3 = "#999999", A4 = "#D55E00", A5 = "#E69F00")
DSN <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2"); DSL <- c(yeast = "Yeast (DREAM5 network 4)", kemmeren = "Kemmeren deleteome", m3d = "M3D", ecomac = "EcoMAC", k562 = "K562", hepg2 = "HepG2")
NFULL <- c(yeast = 536L, kemmeren = 1283L, m3d = 466L, ecomac = 2198L, k562 = 707L, hepg2 = 739L)
SIZES <- c(50L, 72L, 104L, 150L, 269L, 400L, 800L, 1500L); R <- 10L
BLOCKED <- c("yeast", "m3d", "ecomac")
## ---- read ---------------------------------------------------------------------------------------------------------------------------------------
fs <- list.files(file.path(OUT, "subsets"), pattern = "\\.csv$", full.names = TRUE); S <- do.call(rbind, lapply(fs, utils::read.csv, stringsAsFactors = FALSE)); S <- S[order(S$dataset, S$kind, S$n, S$rep, S$arm), ]
wcsv(S, "subset_scores.csv")
## ---- gates --------------------------------------------------------------------------------------------------------------------------------------
G <- list(); add <- function(gate, ds, kind, n, ok, detail) G[[length(G) + 1L]] <<- data.frame(gate = gate, dataset = ds, kind = kind, n = n, pass = ok, detail = detail, stringsAsFactors = FALSE)
for (ds in DSN) for (kind in c("random", "blocked")) { if (kind == "blocked" && !ds %in% BLOCKED) next
  sz <- SIZES[SIZES < NFULL[[ds]]]; have <- S[S$dataset == ds & S$kind == kind & S$arm == "A1", ]
  for (n in sz) { h <- have[have$n == n, ]; add("complete: 10 replicates present", ds, kind, n, nrow(h) == R && setequal(h$rep, 1:R), sprintf("%d found", nrow(h)))
    add("right size, no duplicated profile", ds, kind, n, nrow(h) > 0 && all(h$n_distinct == n), sprintf("n_distinct %s", paste(unique(h$n_distinct), collapse = ","))) } }
for (ds in DSN) { h <- S[S$dataset == ds & S$kind == "full" & S$arm == "A1", ]; add("full-size run present with all profiles", ds, "full", NFULL[[ds]], nrow(h) == 1L && h$n_distinct == NFULL[[ds]], sprintf("%d found", nrow(h))) }
add("scores finite and positive", "all", "all", NA, all(is.finite(S$Q) & S$Q > 0), sprintf("%d rows, %d non-finite or non-positive", nrow(S), sum(!(is.finite(S$Q) & S$Q > 0))))
add("no constant gene within a subset", "all", "all", NA, all(S$n_const_genes == 0), sprintf("max constant genes %d", max(S$n_const_genes)))
mx <- 0
for (ds in DSN) { b <- utils::read.csv(sprintf("results/bridging_check/scores_%s.csv", ds), stringsAsFactors = FALSE); f <- S[S$dataset == ds & S$kind == "full", ]
  if (!nrow(f)) { add("full size reproduces bridging check (<= 1e-6)", ds, "full", NFULL[[ds]], FALSE, "missing"); next }
  m <- merge(f, b[b$arm %in% ARMS, ], by = "arm"); d <- max(abs(m$tf_gene_aupr_over_base.x - m$tf_gene_aupr_over_base.y), abs(m$comembership_aupr_over_base.x - m$comembership_aupr_over_base.y)); mx <- max(mx, d)
  add("full size reproduces bridging check (<= 1e-6)", ds, "full", NFULL[[ds]], nrow(m) == 5L && d <= 1e-6, sprintf("max abs diff %.3g", d)) }
GT <- do.call(rbind, G); wcsv(GT, "gates.csv"); cat(sprintf("gates: %d checks, %d failed\n", nrow(GT), sum(!GT$pass))); if (any(!GT$pass)) print(GT[!GT$pass, ], row.names = FALSE)
## ---- wide Q per (dataset, kind, n, rep) -----------------------------------------------------------------------------------------------------------
W <- reshape(S[, c("dataset", "kind", "n", "rep", "arm", "Q")], idvar = c("dataset", "kind", "n", "rep"), timevar = "arm", direction = "wide"); names(W) <- sub("^Q\\.", "", names(W))
Qm <- as.matrix(W[, ARMS]); W$best <- ARMS[max.col(Qm, ties.method = "first")]
for (a in ARMS) W[[paste0("regret_", a)]] <- 1 - W[[a]] / apply(Qm, 1, max)
W$d_A1_A3 <- log(W$A1 / W$A3); W$d_A1_A5 <- log(W$A1 / W$A5)
q3 <- function(x) stats::quantile(x, c(.25, .5, .75), names = FALSE)
grp <- unique(W[W$kind != "full", c("dataset", "kind", "n")]); grp <- grp[order(match(grp$dataset, DSN), grp$kind, grp$n), ]
## full-size rows are attached to both kinds as the last point
fullr <- W[W$kind == "full", ]
curves <- list(); regret <- list(); paired <- list()
one <- function(w, ds, kind, n, isfull) {
  for (a in ARMS) { q <- q3(w[[a]]); curves[[length(curves) + 1L]] <<- data.frame(dataset = ds, kind = kind, n = n, full_size = isfull, arm = a, reps = nrow(w), Q_median = q[2], Q_q25 = q[1], Q_q75 = q[3], logQ_iqr = diff(stats::quantile(log(w[[a]]), c(.25, .75), names = FALSE)), stringsAsFactors = FALSE)
    r <- q3(w[[paste0("regret_", a)]]); regret[[length(regret) + 1L]] <<- data.frame(dataset = ds, kind = kind, n = n, full_size = isfull, arm = a, reps = nrow(w), regret_median = r[2], regret_q25 = r[1], regret_q75 = r[3], share_best = mean(w$best == a), stringsAsFactors = FALSE) }
  for (cmp in c("d_A1_A3", "d_A1_A5")) { d <- q3(w[[cmp]]); paired[[length(paired) + 1L]] <<- data.frame(dataset = ds, kind = kind, n = n, full_size = isfull, comparison = c(d_A1_A3 = "log(Q_A1 / Q_A3): primary vs CLR", d_A1_A5 = "log(Q_A1 / Q_A5): primary vs symmetrised-log local")[[cmp]],
    reps = nrow(w), diff_median = d[2], diff_q25 = d[1], diff_q75 = d[3], share_A1_higher = mean(w[[cmp]] > 0), stringsAsFactors = FALSE) } }
for (k in seq_len(nrow(grp))) { g <- grp[k, ]; one(W[W$dataset == g$dataset & W$kind == g$kind & W$n == g$n, ], g$dataset, g$kind, g$n, FALSE) }
for (ds in DSN) { fr <- fullr[fullr$dataset == ds, ]; if (!nrow(fr)) next; for (kind in c("random", if (ds %in% BLOCKED) "blocked")) one(fr, ds, kind, fr$n, TRUE) }
curves <- do.call(rbind, curves); regret <- do.call(rbind, regret); paired <- do.call(rbind, paired)
wcsv(curves, "curves.csv"); wcsv(regret, "regret.csv"); wcsv(paired, "paired.csv")
## ---- ordering coverage -------------------------------------------------------------------------------------------------------------------------
ord <- list()
for (ds in DSN) for (kind in c("random", if (ds %in% BLOCKED) "blocked")) for (cmp in unique(paired$comparison)) { p <- paired[paired$dataset == ds & paired$kind == kind & paired$comparison == cmp, ]; p <- p[order(p$n), ]; if (!nrow(p)) next
  sg <- sign(p$diff_median); ref <- sg[length(sg)]; nch <- sum(diff(sg) != 0); ok <- sg == ref; st <- which(rev(cumprod(rev(ok))) == 1L); stable <- if (length(st)) p$n[min(st)] else NA
  ord[[length(ord) + 1L]] <- data.frame(dataset = ds, kind = kind, comparison = cmp, sizes = paste(p$n, collapse = " "), sign_of_median_by_size = paste(ifelse(sg > 0, "+", ifelse(sg < 0, "-", "0")), collapse = " "), sign_at_full_size = ifelse(ref > 0, "+", "-"),
    sign_changes_along_n = nch, smallest_n_from_which_sign_equals_full_size_sign = stable, stringsAsFactors = FALSE) }
ord <- do.call(rbind, ord); wcsv(ord, "ordering.csv")
## ---- retention: median Q at n / Q at full size ----------------------------------------------------------------------------------------------------
ret <- list(); for (ds in DSN) for (kind in c("random", if (ds %in% BLOCKED) "blocked")) { cf <- curves[curves$dataset == ds & curves$kind == kind, ]; qf <- cf[cf$full_size, ]
  for (n in c(50L, 104L, 269L)) for (a in ARMS) { x <- cf[!cf$full_size & cf$n == n & cf$arm == a, ]; if (nrow(x) && nrow(qf[qf$arm == a, ])) ret[[length(ret) + 1L]] <- data.frame(dataset = ds, kind = kind, n = n, arm = a, Q_median = x$Q_median, Q_full = qf$Q_median[qf$arm == a], retention = x$Q_median / qf$Q_median[qf$arm == a], stringsAsFactors = FALSE) } }
ret <- do.call(rbind, ret); wcsv(ret, "retention.csv")
## ---- pooled regret ---------------------------------------------------------------------------------------------------------------------------------
pool <- list(); for (kind in c("random", "blocked")) { w <- W[W$kind == kind, ]
  for (n in sort(unique(w$n))) for (a in ARMS) { x <- w[w$n == n, paste0("regret_", a)]; r <- q3(x); pool[[length(pool) + 1L]] <- data.frame(kind = kind, n = n, full_size = FALSE, arm = a, datasets = length(unique(w$dataset[w$n == n])), pooled_replicates = length(x), regret_median = r[2], regret_q25 = r[1], regret_q75 = r[3], stringsAsFactors = FALSE) }
  fr <- W[W$kind == "full" & (kind == "random" | W$dataset %in% BLOCKED), ]
  for (a in ARMS) { x <- fr[[paste0("regret_", a)]]; r <- q3(x); pool[[length(pool) + 1L]] <- data.frame(kind = kind, n = NA, full_size = TRUE, arm = a, datasets = nrow(fr), pooled_replicates = nrow(fr), regret_median = r[2], regret_q25 = r[1], regret_q75 = r[3], stringsAsFactors = FALSE) } }
pool <- do.call(rbind, pool); wcsv(pool, "regret_pooled.csv")
## ---- predictions ------------------------------------------------------------------------------------------------------------------------------------
cr <- curves[curves$kind == "random" & !curves$full_size, ]; cf <- curves[curves$kind == "random" & curves$full_size, ]; P <- list()
pr <- function(id, text, ok, detail) P[[length(P) + 1L]] <<- data.frame(id = id, prediction = text, verdict = ifelse(ok, "held", "failed"), detail = detail, stringsAsFactors = FALSE)
okc <- 0L; fails <- character(0); for (ds in DSN) for (a in ARMS) { x <- cr[cr$dataset == ds & cr$arm == a, ]; x <- x[order(x$n), ]; if (x$Q_median[nrow(x)] > x$Q_median[1]) okc <- okc + 1L else fails <- c(fails, paste(ds, a)) }
pr("P1", "median Q at the largest size below N exceeds that at n = 50, every arm, every dataset", okc == 30L, sprintf("%d of 30 (arm, dataset) pairs%s", okc, if (length(fails)) paste0("; failures: ", paste(fails, collapse = ", ")) else ""))
x <- sapply(DSN, function(ds) { y <- cr[cr$dataset == ds & cr$arm == "A1", ]; y <- y[order(y$n), ]; y$Q_median[nrow(y)] < cf$Q_median[cf$dataset == ds & cf$arm == "A1"] }); pr("P2", "A1 median Q at the largest size below N is below its full-size Q on all six datasets", all(x), sprintf("%d of 6 (%s)", sum(x), paste(DSN[!x], collapse = ", ")))
rt <- ret[ret$kind == "random" & ret$n == 104L, ]; best_ret <- sapply(DSN, function(ds) { y <- rt[rt$dataset == ds, ]; y$arm[which.max(y$retention)] })
pr("P3", "CLR (A3) has the largest retention at n = 104 on at least 4 of 6 datasets", sum(best_ret == "A3") >= 4, sprintf("A3 largest on %d of 6; largest arm by dataset: %s", sum(best_ret == "A3"), paste(sprintf("%s %s", DSN, best_ret), collapse = "; ")))
x <- sapply(DSN, function(ds) rt$retention[rt$dataset == ds & rt$arm == "A5"] > rt$retention[rt$dataset == ds & rt$arm == "A1"]); pr("P4", "A5 retention at n = 104 exceeds A1 retention on at least 4 of 6 datasets", sum(x) >= 4, sprintf("%d of 6 (%s lower)", sum(x), paste(DSN[!x], collapse = ", ")))
pa <- paired[paired$kind == "random" & paired$comparison == unique(paired$comparison)[1], ]
x <- sapply(DSN, function(ds) pa$diff_median[pa$dataset == ds & pa$n == 104L] < pa$diff_median[pa$dataset == ds & pa$full_size]); y <- sapply(DSN, function(ds) pa$diff_median[pa$dataset == ds & pa$n == 50L] <= 0)
pr("P5", "median log(Q_A1/Q_A3) at n = 104 is below the full-size value on at least 4 of 6 datasets, and is at or below 0 at n = 50 on at least one", sum(x) >= 4 && any(y), sprintf("below full size on %d of 6; at or below 0 at n = 50 on %d (%s)", sum(x), sum(y), paste(DSN[y], collapse = ", ")))
pb <- paired[paired$kind == "random" & paired$comparison == unique(paired$comparison)[2], ]
x <- sapply(DSN, function(ds) { s_full <- sign(pb$diff_median[pb$dataset == ds & pb$full_size]); any(sign(pb$diff_median[pb$dataset == ds & !pb$full_size & pb$n <= 104L]) != s_full) })
pr("P6", "sign of median log(Q_A1/Q_A5) at some n <= 104 differs from the sign at full size on at least one dataset", any(x), sprintf("flip on: %s", if (any(x)) paste(DSN[x], collapse = ", ") else "none"))
x <- sapply(DSN, function(ds) { y <- cr[cr$dataset == ds & cr$arm == "A1", ]; y <- y[order(y$n), ]; y$logQ_iqr[1] > y$logQ_iqr[nrow(y)] }); pr("P7", "IQR of log Q of A1 at n = 50 exceeds that at the largest size below N on at least 5 of 6 datasets", sum(x) >= 5, sprintf("%d of 6 (%s not)", sum(x), paste(DSN[!x], collapse = ", ")))
dd <- character(0); okb <- logical(0); for (ds in c("m3d", "ecomac")) { a <- curves[curves$dataset == ds & curves$arm == "A1" & !curves$full_size, ]; r <- a[a$kind == "random", ]; b <- a[a$kind == "blocked", ]; m <- merge(r, b, by = "n"); k <- sum(m$Q_median.y < m$Q_median.x); okb <- c(okb, k >= nrow(m) / 2); dd <- c(dd, sprintf("%s: blocked below random at %d of %d sizes", ds, k, nrow(m))) }
pr("P8", "A1 blocked median Q below random median Q at the same n for at least half of the sizes, on M3D and EcoMAC", all(okb), paste(dd, collapse = "; "))
PR <- do.call(rbind, P); wcsv(PR, "predictions.csv"); print(PR[, c("id", "verdict", "detail")], row.names = FALSE, right = FALSE)
## ---- figures --------------------------------------------------------------------------------------------------------------------------------------
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.text = element_text(face = "bold"))
bs <- c(50, 100, 200, 500, 1000, 2000)
cc <- curves; cc$dataset_f <- factor(DSL[cc$dataset], levels = DSL); cc$arm_f <- factor(cc$arm, ARMS, LAB)
r1 <- cc[cc$kind == "random", ]; b1 <- cc[cc$kind == "blocked", ]; lw <- ifelse(r1$arm == "A1", 0.9, 0.5)
f1 <- ggplot(r1, aes(n, Q_median, colour = arm, fill = arm, group = arm)) + geom_ribbon(aes(ymin = Q_q25, ymax = Q_q75), alpha = 0.15, colour = NA) + geom_line(aes(linewidth = arm == "A1")) + geom_point(data = r1[r1$full_size, ], size = 1.8, shape = 18) +
  geom_line(data = b1, aes(linetype = "experiment- or laboratory-blocked subsets"), linewidth = 0.45) + geom_point(data = b1[!b1$full_size, ], size = 0.9, shape = 1) +
  facet_wrap(~dataset_f, scales = "free_y", ncol = 3) + scale_x_log10(breaks = bs, labels = bs) + scale_y_log10() + scale_colour_manual(values = OI, labels = LAB, name = NULL) + scale_fill_manual(values = OI, labels = LAB, name = NULL) + scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.5), guide = "none") +
  scale_linetype_manual(values = c("experiment- or laboratory-blocked subsets" = "22"), name = NULL) + labs(x = "Number of expression profiles used (log scale; last point of each curve = all profiles)", y = "Q = TF-to-gene x co-membership AUPR/base (log scale)") + th + guides(colour = guide_legend(nrow = 2, order = 1), fill = "none")
ggsave(file.path(OUT, "learning_curves.png"), f1, width = 11, height = 7.2, dpi = 200, bg = "white")
pp <- pool; pp$arm_f <- factor(pp$arm, ARMS, LAB); pn <- pp[!pp$full_size & pp$kind == "random", ]; pb2 <- pp[!pp$full_size & pp$kind == "blocked", ]; pf <- pp[pp$full_size & pp$kind == "random", ]
pn6 <- pn[pn$datasets == 6L, ]; pn_few <- pn[pn$datasets < 6L, ]; pb6 <- pb2[pb2$datasets == 3L, ]
g1 <- ggplot(pn6, aes(n, regret_median, colour = arm, fill = arm)) + geom_ribbon(aes(ymin = regret_q25, ymax = regret_q75), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.8) + geom_point(size = 1.4) + geom_line(data = pb6, linetype = "22", linewidth = 0.45) +
  geom_point(data = pn_few, shape = 1, size = 1.8, alpha = 0.6) +
  scale_x_log10(breaks = SIZES, labels = SIZES) + scale_colour_manual(values = OI, labels = LAB, name = NULL) + scale_fill_manual(values = OI, guide = "none") + labs(x = "Number of profiles used (log scale)", y = "Regret = 1 - Q / best Q of the five arms",
  subtitle = "Random subsets, six datasets pooled (median, interquartile range).\nDashed: blocked subsets (three datasets). Open circles: 800 and 1500 profiles\n(only two and one datasets reach these sizes).") + th + theme(plot.subtitle = element_text(size = 8)) + guides(colour = guide_legend(nrow = 2))
g2 <- ggplot(pf, aes(arm, regret_median, colour = arm)) + geom_pointrange(aes(ymin = regret_q25, ymax = regret_q75), size = 0.5) + scale_colour_manual(values = OI, guide = "none") + labs(x = NULL, y = NULL, subtitle = "All profiles:\nmedian over six datasets") + th + theme(axis.text.x = element_text(size = 8))
ggsave(file.path(OUT, "learning_curves_regret.png"), g1 + g2 + plot_layout(widths = c(3.2, 1), guides = "collect") & theme(legend.position = "bottom"), width = 10, height = 4.6, dpi = 200, bg = "white")
cat(sprintf("done; max |full-size minus bridging check| = %.3g\n", mx))
