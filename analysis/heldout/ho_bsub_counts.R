#!/usr/bin/env Rscript
# B. subtilis, counts only (docs/plans/heldout_plan_DRAFT.md section 9 step 4; section 4 items 5 to 7). Applies the frozen rules to the truth tables and writes the number of regulators,
# regulator clusters, co-membership groups, the base rate, the inclusion verdict and the overlap of the links with the Nicolas study. It reads no expression value and computes no score.
# Written from the plan and repository notes only; every format detail of the SubtiWiki files comes from ONE committed config file, used by this script and by ho_score.R (its hash is recorded here
# and scoring requires the same hash):
#   docs/plans/heldout_bsub_config.R  returns  list(raw_args = list(regulation_file, cols = c(regulator=, target=, type=, source=), sep, quote, comment, tf_types, sigma_types, rna_types, source_sep, nicolas_ids,
#                                                                operon_file, operon_cols = c(gene=, operon=), operon_sep),
#                                                   expr_args = list(file, sep, id_col, orient, transform, conditions_file, conditions_cols = c(array=, condition=), quote, comment),
#   The measured genes and the number of arrays come from the names-only step, analysis/heldout/ho_bsub_names.R (run it first; values are discarded there).
# Needs the committed first freeze docs/plans/heldout_freeze_1.md and a committed line "B. subtilis released: YYYY-MM-DD" in it or in docs/plans/heldout_run_log.md.
#   Rscript analysis/heldout/ho_bsub_counts.R [--config docs/plans/heldout_bsub_config.R] [--out results/heldout/bsub_counts]
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(config = HO$bsub_config, out = "results/heldout/bsub_counts", names = "results/heldout/bsub_names")); NICOLAS_LIMIT <- 0.8   # "more than 80%" (plan section 4 item 7)
ho_bsub_release_check(); ho_committed(O$config, ".", "the B. subtilis config"); config_sha <- ho_sha256(O$config); cfg <- source(O$config, local = TRUE)$value
if (is.null(cfg$raw_args)) stop("the config must give 'raw_args'", call. = FALSE)
nm <- file.path(O$names, c("genes.txt", "meta.csv")); if (!all(file.exists(nm))) stop("REFUSED: run analysis/heldout/ho_bsub_names.R first (", O$names, ")", call. = FALSE)
meta <- utils::read.csv(nm[2]); if (!identical(as.character(meta$config_sha256), config_sha)) stop("REFUSED: the names-only files were made with another config", call. = FALSE)
genes <- readLines(nm[1], warn = FALSE); genes <- genes[nzchar(genes)]; n_profiles <- as.integer(meta$n_arrays); if (!length(genes)) stop("the genes file is empty", call. = FALSE)
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); say <- ho_say(file.path(O$out, "counts.log")); say("B. subtilis counts only: ", length(genes), " measured genes and ", n_profiles, " arrays (names-only step); config sha256 ", config_sha)
raw <- do.call(ho_bsub_raw, cfg$raw_args)
# every truthset is built by the same function as in scoring (ho_assemble): anything that would stop scoring stops here. The expression values are zeros; only the names and the number of arrays are real.
expr <- list(X = matrix(0, length(genes), n_profiles, dimnames = list(genes, NULL)), profiles = data.frame(id = seq_len(n_profiles), group = NA_character_, condition = NA_character_), dropped = character(0), hashes = ho_files_hash(nm), notes = "names only")
H <- withCallingHandlers(ho_assemble("bsub", expr, raw), message = function(m) { say(trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
inc_all <- do.call(rbind, lapply(names(H$truthsets), function(ts) cbind(truthset = ts, ho_inclusion(H, ts)))); inc <- inc_all[inc_all$truthset == "main", ]; inc$truthset <- NULL
x <- raw$links; x <- x[x$regulator %in% genes & x$target %in% genes & x$regulator != x$target, ]   # unique links among the measured genes, as in the analysis
cls <- table(factor(x$class, c("tf", "sigma", "rna", "other"))); tf <- x[x$class == "tf", ]; if (!nrow(tf)) stop("no transcription-factor link among the measured genes", call. = FALSE)
known_src <- !all(is.na(tf$nicolas_only)); n_nic <- if (known_src) sum(tf$nicolas_only) else NA_integer_; n_unt <- if (known_src) sum(tf$untraceable) else NA_integer_
nic_share <- if (known_src) n_nic / nrow(tf) else NA_real_; unt_share <- if (known_src) n_unt / nrow(tf) else NA_real_; leaves <- known_src && nic_share > NICOLAS_LIMIT + 1e-12   # exactly 80% stays in
trace <- if (!known_src) data.frame(measure = "links", value = NA) else data.frame(
  measure = c("transcription-factor links (unique regulator-target pairs, main analysis)", "  of which only source is the Nicolas study", "  of which untraceable (a row with no source, otherwise nothing but the Nicolas study)", "  share Nicolas-only", "  share untraceable",
              "limit for leaving B. subtilis out of the pooled test (more than this share Nicolas-only)", "all unique links (every regulator type)", "  share Nicolas-only", "  share untraceable"),
  value = c(nrow(tf), n_nic, n_unt, nic_share, unt_share, NICOLAS_LIMIT, nrow(x), mean(x$nicolas_only), mean(x$untraceable)))
verdict <- if (!known_src) "NOT DECIDED: no source column, so the Nicolas overlap (item 7) could not be counted" else if (leaves) "EXCLUDED from the pooled test: Nicolas-only links are the vast majority (item 7)" else if (inc$passes) "INCLUDED: counts pass and Nicolas-only links are not the vast majority" else "EXCLUDED: a counts condition fails"
out <- cbind(inc, data.frame(links_tf = cls[["tf"]], links_sigma = cls[["sigma"]], links_rna = cls[["rna"]], links_other = cls[["other"]], nicolas_only_share = nic_share, untraceable_share = unt_share, verdict = verdict, config_sha256 = config_sha, names_only_sha256 = ho_sha256(nm[1])))
utils::write.csv(out, file.path(O$out, "counts.csv"), row.names = FALSE); utils::write.csv(trace, file.path(O$out, "overlap_with_nicolas.csv"), row.names = FALSE)
utils::write.csv(inc_all, file.path(O$out, "counts_variants.csv"), row.names = FALSE)
utils::write.csv(ho_files_hash(c(O$config, nm, cfg$raw_args$regulation_file, cfg$raw_args$operon_file)), file.path(O$out, "sources.csv"), row.names = FALSE)
say(sprintf("regulators %d; regulator clusters %d (at Jaccard %.2f); co-membership groups %d; base rate %.4f; profiles %d", out$regulators, out$regulator_clusters, HO$jaccard, out$groups_5_500, out$base_rate, out$profiles))
say(sprintf("conditions: profiles %s, clusters %s, groups %s, base rate %s; flags: %s", out$ok_profiles, out$ok_clusters, out$ok_groups, out$ok_base_rate, out$flag_rule)); say("links: ", paste(names(cls), cls, sep = " ", collapse = "; "), "; Nicolas-only share ", signif(nic_share, 3), "; untraceable share ", signif(unt_share, 3))
say("VERDICT: ", verdict); say("Files in ", O$out)
