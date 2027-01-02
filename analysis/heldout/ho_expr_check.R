#!/usr/bin/env Rscript
# Expression side only: dimensions and annotation of one organism's expression matrix through the loader (no truth file is read in this process).
#   Rscript analysis/heldout/ho_expr_check.R --org mtb|paer|athal
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R"); O <- ho_args(commandArgs(TRUE), list(org = "")); stopifnot(O$org %in% c("mtb", "paer", "athal"))
e <- ho_expression(O$org); g <- e$profiles$group; cat(sprintf("%s: %d genes x %d profiles after dropping %d constant genes; range %.2f to %.2f; %d studies in the record (%s); %d conditions; gene id example %s; profile id example %s; %.1f GB peak\n",
  O$org, nrow(e$X), ncol(e$X), length(e$dropped), min(e$X), max(e$X), length(unique(g[!is.na(g)])), if (all(is.na(g))) "none: random halves" else paste("half-samples by study, sizes", paste(range(table(g)), collapse = " to ")),
  length(unique(e$profiles$condition[!is.na(e$profiles$condition)])), rownames(e$X)[1], e$profiles$id[1], ho_vmhwm_gb())); if (length(e$dropped)) cat("dropped:", paste(utils::head(e$dropped, 10), collapse = ", "), "\n")
cat("sets of half-samples, sizes:", paste(lengths(ho_half_sets(e$profiles, 5, 1)), collapse = ", "), "\n")
