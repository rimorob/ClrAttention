#!/usr/bin/env Rscript
# Nested cross-validation of the width (docs/plans/nested_cv_width_plan.md, with its Amendment), stage 3: summary tables, transfer between metrics,
# the fixed reading and the predictions. Run from the repo root.   [--out results/nested_cv_width] [--tag ""]
suppressPackageStartupMessages(source("analysis/tcaclr_depth/grid_lib.R"))
O <- gl_options(commandArgs(TRUE), list(out = "results/nested_cv_width", tag = "")); DS <- c("m3d", "ecomac")
rd <- function(ds, f) file.path(O$out, ds, sprintf("%s%s.csv", f, O$tag))
DS <- DS[file.exists(rd(DS, "repeats"))]; stopifnot(length(DS) > 0)
per <- do.call(rbind, lapply(DS, function(ds) utils::read.csv(rd(ds, "repeats"), stringsAsFactors = FALSE)))
gate <- do.call(rbind, lapply(DS, function(ds) utils::read.csv(rd(ds, "gate"), stringsAsFactors = FALSE)))
long <- do.call(rbind, lapply(DS, function(ds) utils::read.csv(file.path(O$out, ds, sprintf("repeats_long%s.csv.gz", O$tag)), stringsAsFactors = FALSE)))
gl_wcsv(gate, file.path(O$out, sprintf("gate_all%s.csv", O$tag)))

## full-data best grid value (all units) on each evaluation universe
fullbest <- function(ds, metric, grid) { g <- gate[gate$dataset == ds & gate$grid == grid & !gate$id %in% c("L_ref", "G_V2"), ]; v <- if (metric == "tf_edge") g$tf_restricted else g$comem; g$value[which.max(v)] }
key <- unique(per[, c("dataset", "split", "metric", "grid", "f")])
S <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) { z <- merge(key[k, ], per); q <- stats::quantile(z$gain, c(.1, .9))
  data.frame(key[k, ], repeats = nrow(z), median_chosen = stats::median(z$chosen), median_oracle = stats::median(z$oracle), full_data_best = fullbest(key$dataset[k], key$metric[k], key$grid[k]),
             share_within_octave = mean(z$within_octave), median_rel_regret = stats::median(z$rel_regret), median_gain = stats::median(z$gain), gain_p10 = q[[1]], gain_p90 = q[[2]],
             share_gain = mean(z$gain > 0), median_default_test = stats::median(z$default_test), median_chosen_test = stats::median(z$chosen_test), stringsAsFactors = FALSE) }))
S <- S[order(S$split, S$metric, S$dataset, S$grid, S$f), ]; gl_wcsv(S, file.path(O$out, sprintf("summary%s.csv", O$tag)))

## distribution of the chosen value
D <- stats::aggregate(rep ~ dataset + split + metric + grid + f + chosen, data = per, FUN = length); names(D)[names(D) == "rep"] <- "n_repeats"
D <- D[order(D$split, D$metric, D$dataset, D$grid, D$f, D$chosen), ]; gl_wcsv(D, file.path(O$out, sprintf("chosen_distribution%s.csv", O$tag)))

## transfer between metrics (same split, grid, fraction and repeat index; the gene split uses the same gene draw for both metrics)
a <- per[per$metric == "tf_edge", ]; b <- per[per$metric == "comem", ]; m <- merge(a, b, by = c("dataset", "split", "grid", "f", "rep"), suffixes = c("_tf", "_cm"))
LK <- split(long, interaction(long$dataset, long$split, long$metric, long$f, long$rep, long$grid, drop = TRUE))
tv <- function(ds, sp, mt, f, r, grid, value) { x <- LK[[paste(ds, sp, mt, f, r, grid, sep = ".")]]; x <- x[!x$id %in% c("L_ref", "G_V2"), ]; x$test[match(value, x$value)] }
m$tf_choice_on_comem_test <- mapply(tv, m$dataset, m$split, "comem", m$f, m$rep, m$grid, m$chosen_tf)
m$comem_choice_on_tf_test <- mapply(tv, m$dataset, m$split, "tf_edge", m$f, m$rep, m$grid, m$chosen_cm)
m$within_octave_of_each_other <- abs(log2(m$chosen_tf / m$chosen_cm)) <= 1 + 1e-9
m$regret_tf_choice_on_comem <- (m$oracle_test_cm - m$tf_choice_on_comem_test) / m$oracle_test_cm
m$regret_comem_choice_on_tf <- (m$oracle_test_tf - m$comem_choice_on_tf_test) / m$oracle_test_tf
m$gain_tf_choice_on_comem <- m$tf_choice_on_comem_test / m$default_test_cm - 1; m$gain_comem_choice_on_tf <- m$comem_choice_on_tf_test / m$default_test_tf - 1
TK <- unique(m[, c("dataset", "split", "grid", "f")])
TR <- do.call(rbind, lapply(seq_len(nrow(TK)), function(k) { z <- merge(TK[k, ], m)
  data.frame(TK[k, ], median_chosen_tf = stats::median(z$chosen_tf), median_chosen_comem = stats::median(z$chosen_cm), share_within_octave_of_each_other = mean(z$within_octave_of_each_other),
             median_regret_tf_choice_on_comem = stats::median(z$regret_tf_choice_on_comem), median_regret_comem_choice_on_tf = stats::median(z$regret_comem_choice_on_tf),
             median_gain_tf_choice_on_comem = stats::median(z$gain_tf_choice_on_comem), median_gain_comem_choice_on_tf = stats::median(z$gain_comem_choice_on_tf), stringsAsFactors = FALSE) }))
gl_wcsv(TR[order(TR$split, TR$dataset, TR$grid, TR$f), ], file.path(O$out, sprintf("transfer%s.csv", O$tag)))

## fixed reading: at f = 10% on both compendia, median gain >= 5% AND share within one octave >= 80% (per split, metric, grid)
R <- do.call(rbind, lapply(split(S[abs(S$f - 0.10) < 1e-9, ], interaction(S$split[abs(S$f - 0.10) < 1e-9], S$metric[abs(S$f - 0.10) < 1e-9], S$grid[abs(S$f - 0.10) < 1e-9], drop = TRUE)), function(z)
  data.frame(split = z$split[1], metric = z$metric[1], grid = z$grid[1], compendia = paste(z$dataset, collapse = "+"), min_median_gain = min(z$median_gain), min_share_within_octave = min(z$share_within_octave),
             earns_place = length(DS) == 2L && all(z$median_gain >= 0.05) && all(z$share_within_octave >= 0.80), stringsAsFactors = FALSE)))
R$reading <- ifelse(R$earns_place, "CV-chosen value earns a place", "keep the fixed default"); gl_wcsv(R, file.path(O$out, sprintf("reading%s.csv", O$tag)))

## predictions: (1) TF edges, share within one octave below 80% at f = 5%; (2) co-membership, chosen width above 10 and gain over keff 10 under 5% (local grid)
P1 <- S[S$metric == "tf_edge" & abs(S$f - 0.05) < 1e-9, c("dataset", "split", "grid", "share_within_octave")]; P1$prediction <- "TF edges: within-octave share < 80% at f = 5%"; P1$held <- P1$share_within_octave < 0.80
P2 <- S[S$metric == "comem" & S$grid == "local", c("dataset", "split", "f", "median_chosen", "median_gain")]; P2$prediction <- "co-membership: median chosen keff > 10 and median gain over keff 10 < 5%"
P2$held <- P2$median_chosen > 10 & P2$median_gain < 0.05
gl_wcsv(P1, file.path(O$out, sprintf("prediction_tf_edge%s.csv", O$tag))); gl_wcsv(P2, file.path(O$out, sprintf("prediction_comem%s.csv", O$tag)))
print(S[, c("dataset", "split", "metric", "grid", "f", "median_chosen", "median_oracle", "full_data_best", "share_within_octave", "median_rel_regret", "median_gain", "gain_p10", "gain_p90", "share_gain")], row.names = FALSE, digits = 3)
print(R, row.names = FALSE, digits = 3); print(P1, row.names = FALSE, digits = 3); print(P2, row.names = FALSE, digits = 3)
print(TR, row.names = FALSE, digits = 3)
