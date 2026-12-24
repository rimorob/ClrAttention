#!/usr/bin/env Rscript
# RMA (background correction, quantile normalisation, median polish, log2) over all 915 AtGenExpress ATH1 arrays in one
# run, then one row per gene. Gene rule as in docs/plans/arabidopsis_truth_rule.md: a gene is measured if at least one
# probe set maps to it and to no other gene (GEO GPL198, column AGI); several such probe sets are averaged.
# Expression and probe annotation only: no truth file is read.   Rscript analysis/arabidopsis_expr/rma.R
suppressPackageStartupMessages(library(affy))
man <- utils::read.delim("data/arabidopsis/cel_manifest.tsv", header = FALSE, col.names = c("series", "gsm", "file", "bytes", "sha256"))
stopifnot(nrow(man) == 915L, !anyDuplicated(man$gsm), !anyDuplicated(man$sha256))
es <- justRMA(filenames = man$file, celfile.path = "data/arabidopsis/cel")
stopifnot(annotation(es) == "ath1121501"); E <- exprs(es); colnames(E) <- man$gsm
ann_file <- list.files("data/arabidopsis/annotation_raw", pattern = "GPL198", full.names = TRUE)
stopifnot(length(ann_file) == 1L)
L <- readLines(ann_file); b <- grep("^!platform_table_begin", L); e <- grep("^!platform_table_end", L)
if (length(b) == 1L) L <- L[(b + 1L):(e - 1L)] else L <- L[!grepl("^[#!^]", L)]
A <- utils::read.delim(text = L, quote = "", stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("ID", "AGI") %in% names(A)))
ids <- regmatches(toupper(A$AGI), gregexpr("AT[1-5CM]G[0-9]{5}", toupper(A$AGI)))
one <- lengths(lapply(ids, unique)) == 1L
gene <- rep(NA_character_, nrow(A)); gene[one] <- vapply(ids[one], `[`, "", 1L)
g <- gene[match(rownames(E), A$ID)]; keep <- !is.na(g)
G <- rowsum(E[keep, , drop = FALSE], g[keep]) / as.vector(table(g[keep])[sort(unique(g[keep]))])
saveRDS(G, "data/arabidopsis/ath1_rma_genes.rds")
cr <- stats::cor(G[order(apply(G, 1, stats::var), decreasing = TRUE)[1:5000], ]); diag(cr) <- NA
utils::write.table(data.frame(gsm = colnames(G), series = man$series, median = apply(G, 2, stats::median), iqr = apply(G, 2, stats::IQR),
                              median_correlation = apply(cr, 1, stats::median, na.rm = TRUE), max_correlation = apply(cr, 1, max, na.rm = TRUE)),
                   "data/arabidopsis/ath1_rma_qc.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
cat("probe sets", nrow(E), "kept", sum(keep), "genes", nrow(G), "arrays", ncol(G), "\n")
cat("array median of medians", stats::median(apply(G, 2, stats::median)), "range", range(apply(G, 2, stats::median)), "\n")
cat("largest correlation between two arrays", max(cr, na.rm = TRUE), "lowest median correlation", min(apply(cr, 1, stats::median, na.rm = TRUE)), "\n")
cat("session: affy", as.character(utils::packageVersion("affy")), "ath1121501cdf", as.character(utils::packageVersion("ath1121501cdf")), "\n")
