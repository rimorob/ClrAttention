#!/usr/bin/env Rscript
# Truth alone, no expression: structure counts of one held-out organism's truth files (M. tuberculosis, P. aeruginosa, Arabidopsis), through the loader and structure code of the scoring chain.
# Reproduces docs/plans/heldout_cluster_counts.md and docs/plans/arabidopsis_truth_rule.md as a check of the loaders. Never loads an expression file (run this and any expression step in separate processes).
#   Rscript analysis/heldout/ho_truth_counts.R --org mtb|paer|athal [--out results/heldout/truth_counts]
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(org = "", out = "results/heldout/truth_counts")); stopifnot(O$org %in% c("mtb", "paer", "athal")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
raw <- ho_truth_raw(O$org); genes <- raw$universe; TT <- ho_truth_only(raw, genes); say <- ho_say(file.path(O$out, sprintf("%s.log", O$org)))
# independent re-implementation of the cluster count of analysis/heldout_counts/hc_counts.R, as a check of ho_clusters
hc_clusters_check <- function(T) { G <- T$G; isreg <- logical(G); isreg[T$regs] <- TRUE; tg <- split(T$edges$ti, factor(T$edges$ri, levels = T$regs))
  own <- Map(function(r, t) sort(unique(t[!(isreg[t] & t < r)])), T$regs, tg); J <- ho_jaccard(own, G); max(stats::cutree(stats::hclust(stats::as.dist(1 - J), "average"), h = 0.75)) }
full_clusters <- function(T) { tg <- lapply(split(T$edges$ti, factor(T$edges$ri, levels = T$regs)), function(z) sort(unique(z))); J <- ho_jaccard(tg, T$G); max(stats::cutree(stats::hclust(stats::as.dist(1 - J), "average"), h = 0.75)) }
rows <- lapply(names(TT), function(k) { T <- TT[[k]]; cl <- ho_clusters(T$edges, T$G); cbind(ho_counts(T, cl), clusters_owned_pairs = ho_clusters(T$edges, T$G, convention = "owned_pairs")$counts[["primary"]], clusters_hc_counts_script = hc_clusters_check(T), clusters_full_target_sets = full_clusters(T)) }); tab <- do.call(rbind, rows)
if (O$org == "mtb") { e <- unique(rbind(raw$truths$binding, raw$truths$overexpression)); Tc <- ho_truth("both truths, targets united", e, genes); cl <- ho_clusters(Tc$edges, Tc$G); tab <- rbind(tab, cbind(ho_counts(Tc, cl), clusters_owned_pairs = ho_clusters(Tc$edges, Tc$G, convention = "owned_pairs")$counts[["primary"]], clusters_hc_counts_script = hc_clusters_check(Tc), clusters_full_target_sets = full_clusters(Tc))) }
utils::write.csv(tab, file.path(O$out, sprintf("%s.csv", O$org)), row.names = FALSE); utils::write.csv(raw$hashes, file.path(O$out, sprintf("%s_sources.csv", O$org)), row.names = FALSE)
ref <- switch(O$org, mtb = "documented (heldout_cluster_counts.md): binding 137 regulators, 6319 pairs, 119 clusters, 92 groups; overexpression 179, 8754, 156, 124; both 194, 14479, 178, 152",
  paer = "documented: union 170 regulators, 39347 pairs (39818 earlier), 95 clusters, 143 groups, base rate 5.3%; sensitivity A 116, 31106, 63, 96; sensitivity B 90, 4149, 65, 69",
  athal = "documented (arabidopsis_truth_rule.md): 345 regulators, 14441 known genes, 72404 positives of 4922460 pairs (1.47%), 345 groups; 132 clusters (power input); sensitivity 9767 known genes, 33613 positives")
options(width = 220); print(t(tab), quote = FALSE); say(ref); say("done")
