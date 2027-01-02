#!/usr/bin/env Rscript
# Test of the first-freeze counts (review item D): runs analysis/heldout/ho_freeze_counts.R (gene names only from the expression, then the truth in a separate process) and checks the expected numbers.
source("analysis/heldout/ho_lib.R"); ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-110s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
out <- "results/heldout/freeze_counts"; r <- system2("Rscript", c("analysis/heldout/ho_freeze_counts.R", "--out", out), stdout = TRUE, stderr = TRUE); chk("the script runs (three organisms, two processes each)", is.null(attr(r, "status")))
src <- readLines("analysis/heldout/ho_freeze_counts.R"); i <- grep('O\\$step == "counts"', src); j <- grep("^} else \\{", src); j <- j[j > i[1]][1]; k <- grep('O\\$step == "genes"', src)[1]
chk("structure: the 'counts' step never calls the expression loader; the 'genes' step never calls the truth loader", !any(grepl("ho_expression|ho_load", src[i[1]:j])) && !any(grepl("ho_truth_raw|ho_truth_only|ho_load", src[k:(i[1] - 1L)])))
em <- utils::read.csv(file.path(out, "expression_meta.csv")); tc <- utils::read.csv(file.path(out, "truth_counts.csv")); inc <- utils::read.csv(file.path(out, "inclusion.csv")); g <- function(o) em[em$org == o, ]
chk("M. tuberculosis: 3,905 measured genes, 647 profiles", g("mtb")$genes == 3905 && g("mtb")$profiles == 647)
m <- inc[inc$org == "mtb" & inc$truthset == "main", ]; chk("M. tuberculosis: 194 regulators (union), 178 clusters", m$regulators == 194 && m$regulator_clusters == 178)
b <- tc[tc$org == "mtb", ]; chk("M. tuberculosis: 6,317 binding and 8,753 overexpression positive pairs on the measured genes", b$positive_pairs[b$truth == "binding"] == 6317 && b$positive_pairs[b$truth == "overexpression"] == 8753)
p <- inc[inc$org == "paer" & inc$truthset == "main", ]; chk("P. aeruginosa: 170 regulators, 95 clusters, 39,347 positive pairs", p$regulators == 170 && p$regulator_clusters == 95 && p$positive_pairs == 39347)
a <- inc[inc$org == "athal" & inc$truthset == "main", ]; chk("Arabidopsis: 345 regulators, 132 clusters, 72,404 positive pairs", a$regulators == 345 && a$regulator_clusters == 132 && a$positive_pairs == 72404)
chk("all three organisms pass inclusion", all(inc$passes[inc$truthset == "main"]))
chk("P. aeruginosa compendium: 26 exact duplicate profiles (expression alone)", g("paer")$exact_duplicate_profiles == 26 && g("mtb")$exact_duplicate_profiles == 0 && g("athal")$exact_duplicate_profiles == 0)
gl <- readLines(file.path(out, "mtb_genes.txt")); chk("the gene file holds names only (3,905 distinct identifiers; no whitespace, no numeric-looking entry)", length(gl) == 3905 && all(nzchar(gl) & !grepl("[[:space:],;\t]", gl) & !grepl("^[0-9.eE+-]+$", gl)) && !anyDuplicated(gl))
cat(sprintf("TEST (freeze counts) %s\n", if (ok) "PASSED" else "FAILED")); if (!ok) quit(status = 1)
