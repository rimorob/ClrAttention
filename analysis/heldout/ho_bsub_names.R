#!/usr/bin/env Rscript
# B. subtilis, names only (review of 1 January 2027, item 5): writes the measured gene names and the number of arrays from the expression table. The values are discarded in this process, and no
# truth file is opened here. Same guards as the counts script: the committed first freeze with the release line, and the committed config (its hash is recorded in meta.csv).
# Genes with no variation are removed by the rule of the scoring code (ho_drop_constant): genes.txt holds the genes that scoring will measure, genes_all.txt all names in the table.
#   Rscript analysis/heldout/ho_bsub_names.R [--config docs/plans/heldout_bsub_config.R] [--out results/heldout/bsub_names]
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(config = HO$bsub_config, out = "results/heldout/bsub_names"))
ho_bsub_release_check(); ho_committed(O$config, ".", "the B. subtilis config"); config_sha <- ho_sha256(O$config); cfg <- source(O$config, local = TRUE)$value; if (is.null(cfg$expr_args)) stop("the config must give 'expr_args'", call. = FALSE)
e <- do.call(ho_bsub_expression, cfg$expr_args); genes <- rownames(e$X); all_genes <- c(genes, e$dropped); n <- ncol(e$X); nd <- length(e$dropped); h <- e$hashes; rm(e); invisible(gc(verbose = FALSE))   # values gone
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); writeLines(genes, file.path(O$out, "genes.txt")); writeLines(all_genes, file.path(O$out, "genes_all.txt"))
utils::write.csv(data.frame(n_arrays = n, n_genes = length(genes), n_constant_genes_dropped = nd, config_sha256 = config_sha, expression_sha256 = h$sha256[1]), file.path(O$out, "meta.csv"), row.names = FALSE)
cat(sprintf("names only: %d genes (%d constant genes removed), %d arrays; config sha256 %s; files in %s\n", length(genes), nd, n, config_sha, O$out))
