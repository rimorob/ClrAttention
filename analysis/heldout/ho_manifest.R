#!/usr/bin/env Rscript
# Writes the manifest of file hashes that scoring checks (plan section 9, step 6): every data file the four loaders read (including the extracted peak files and the tab-separated tables parsed, not only
# the archives), every tracked code file under R/, src/, analysis/heldout/, analysis/battery_power/bpw_sim.R, analysis/heldout_power/scree_plot.R, DESCRIPTION, NAMESPACE, and the R database files and
# shared library of the installed clr package. Columns kind (data or code), path, sha256. Run from the repository root with the code committed and clean, then commit the manifest at the second freeze:
#   Rscript analysis/heldout/ho_manifest.R [--out docs/plans/heldout_manifest.tsv] [--bsub 1]
# --bsub 1 (default) also hashes the B. subtilis files named in docs/plans/heldout_bsub_config.R (this OPENS them for hashing: run only after the release); --bsub 0 leaves B. subtilis out (first freeze).
# Hashing reads bytes only; no value of any file is used.
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(out = HO$manifest_file, bsub = 1L, config = HO$bsub_config))
dirty <- ho_code_dirty(); if (length(dirty)) stop("code paths are not clean in git; commit first: ", paste(utils::head(sub("^.{3}", "", dirty), 10), collapse = ", "), call. = FALSE)
files <- c(ho_data_files("mtb"), ho_data_files("paer"), ho_data_files("athal"))
if (O$bsub == 1L) { if (!file.exists(O$config)) stop("B. subtilis config not found: ", O$config, " (use --bsub 0 for the first freeze)", call. = FALSE); ho_committed(O$config, ".", "the B. subtilis config"); cfg <- source(O$config, local = TRUE)$value
  files <- c(files, O$config, ho_data_files("bsub", bsub = list(regulation_file = cfg$raw_args$regulation_file, operon_file = cfg$raw_args$operon_file, file = cfg$expr_args$file, conditions_file = cfg$expr_args$conditions_file))) }
m <- ho_manifest_build(files); ho_manifest_write(m, O$out); cat(sprintf("manifest written: %s (%d data files, %d code files)\n", O$out, sum(m$kind == "data"), sum(m$kind == "code")))
