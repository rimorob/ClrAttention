#!/usr/bin/env Rscript
# Counts for the first freeze (plan section 9, step 2): the structure of each of the three organisms already counted (M. tuberculosis, P. aeruginosa, Arabidopsis) on its MEASURED genes, from labels and
# gene names only. Two separate processes, so that no expression value is ever in the same process as a truth:
#   step "genes":  loads the expression table, writes only the gene names, the profile annotation (id, study, condition) and counts of profiles and genes; the values are not written or kept.
#   step "counts": reads that gene list and the truth files; regulators, regulator clusters, groups, base rate, inclusion verdict, unmatched identifiers, half-sample sizes. No score.
#   Rscript analysis/heldout/ho_freeze_counts.R [--org mtb|paer|athal|all] [--out results/heldout/freeze_counts]      (default all: runs both steps for each organism, each in its own process)
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(org = "all", step = "", out = "results/heldout/freeze_counts")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE); f <- function(o, x) file.path(O$out, paste0(o, "_", x))
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
if (O$step == "genes") {
  e <- ho_expression(O$org); writeLines(rownames(e$X), f(O$org, "genes.txt")); pr <- e$profiles; utils::write.csv(pr, f(O$org, "profiles.csv"), row.names = FALSE)
  utils::write.csv(data.frame(org = O$org, genes = nrow(e$X), profiles = ncol(e$X), constant_genes_dropped = length(e$dropped), duplicated_gene_names = anyDuplicated(rownames(e$X)) > 0L, studies = length(unique(stats::na.omit(pr$group))),
                              conditions = length(unique(stats::na.omit(pr$condition))), exact_duplicate_profiles = sum(duplicated(t(round(e$X, 6))))), f(O$org, "expression_meta.csv"), row.names = FALSE)
} else if (O$step == "counts") {
  genes <- readLines(f(O$org, "genes.txt")); pr <- utils::read.csv(f(O$org, "profiles.csv")); raw <- ho_truth_raw(O$org); np <- nrow(pr)
  mm <- do.call(rbind, lapply(names(raw$truths), function(k) { m <- ho_match_check(raw$truths[[k]], genes, k, limit = 1); data.frame(truth = k, regulators = length(unique(raw$truths[[k]]$regulator)), regulators_unmatched = m$n_reg_unmatched, targets = length(unique(raw$truths[[k]]$target)), targets_unmatched = m$n_tgt_unmatched) }))
  TT <- ho_truth_only(raw, genes); cnt <- do.call(rbind, lapply(TT, ho_counts)); H <- list(genes = genes, truths = TT, truthsets = raw$truthsets, X = matrix(0, 1, np), inclusion_flags = raw$flags)
  inc <- do.call(rbind, lapply(names(raw$truthsets), function(ts) cbind(truthset = ts, ho_inclusion(H, ts)))); hs <- if (any(!is.na(pr$group))) lengths(ho_half_sets(pr, HO$halves, HO$seed + 7L)) / np else NA
  utils::write.csv(cnt, f(O$org, "truth_counts.csv"), row.names = FALSE); utils::write.csv(inc, f(O$org, "inclusion.csv"), row.names = FALSE); utils::write.csv(mm, f(O$org, "unmatched.csv"), row.names = FALSE)
  utils::write.csv(data.frame(org = O$org, half_fraction_min = min(hs), half_fraction_max = max(hs)), f(O$org, "half_sizes.csv"), row.names = FALSE)
} else {
  orgs <- if (O$org == "all") c("mtb", "paer", "athal") else O$org
  for (o in orgs) for (s in c("genes", "counts")) { r <- system2("Rscript", c(shQuote(self), "--org", o, "--step", s, "--out", shQuote(O$out))); if (r != 0L) stop("step ", s, " failed for ", o) }
  rd <- function(x) do.call(rbind, lapply(orgs, function(o) { d <- utils::read.csv(f(o, x)); if (!"org" %in% names(d)) d <- cbind(org = o, d); d }))
  utils::write.csv(rd("expression_meta.csv"), file.path(O$out, "expression_meta.csv"), row.names = FALSE); utils::write.csv(rd("truth_counts.csv"), file.path(O$out, "truth_counts.csv"), row.names = FALSE)
  utils::write.csv(rd("inclusion.csv"), file.path(O$out, "inclusion.csv"), row.names = FALSE); utils::write.csv(rd("unmatched.csv"), file.path(O$out, "unmatched.csv"), row.names = FALSE); utils::write.csv(rd("half_sizes.csv"), file.path(O$out, "half_sizes.csv"), row.names = FALSE)
  cat("Files in", O$out, "\n") }
