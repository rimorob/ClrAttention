#!/usr/bin/env Rscript
# Scoring entry point of the held-out test: scores ONE organism and writes its files (plan section 9 step 6). Refuses to run on the four held-out organisms unless the second freeze
# (docs/plans/heldout_freeze_2.md) and the manifest of file hashes (docs/plans/heldout_manifest.tsv) are committed, every listed file is unchanged, the code paths are clean in git,
# and the organism is on the freeze's line "Included organisms: a, b". Seed, bootstrap and half-sample numbers, steps and partners cannot be overridden for them. A finished organism
# (DONE present) cannot be scored again; an interrupted run resumes from its checkpoints only under an identical fingerprint (ho_lib.R, ho_score_org).
# Scores are written to files that nobody opens until every included organism has finished; ho_final.R reads them together. Run logs print counts, times and memory only, never a score.
#   OPENBLAS_NUM_THREADS=8 nice -n 19 Rscript analysis/heldout/ho_score.R --org mtb|paer|athal|bsub [--threads 8] [--cores 8] [--expr_variant none|averaged] [--out results/heldout/scores]
# Made-up and development organisms (m3d, synth) run without the freeze and may set --boot --halves --seed --steps --partners.
# B. subtilis: the file formats come from the committed config docs/plans/heldout_bsub_config.R (list(raw_args, expr_args)); its hash must equal the one the counts script recorded, and the measured genes and the
# number of profiles must agree with the names-only step (ho_bsub_names.R).
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
A <- commandArgs(TRUE); given <- sub("^--", "", A[seq(1L, length(A), by = 2L)])
O <- ho_args(A, list(org = "", out = "results/heldout/scores", threads = 8L, cores = 8L, boot = HO$boot, halves = HO$halves, seed = HO$seed, steps = HO$steps, partners = HO$partners, expr_variant = "none", config = ""))
if (!nzchar(O$org)) stop("--org is required")
held <- O$org %in% HO_ORGS
if (held) {                                              # before anything is loaded
  bad <- intersect(given, c("boot", "halves", "seed", "steps", "partners", "config")); if (length(bad)) stop("REFUSED: --", paste(bad, collapse = ", --"), " cannot be set for a held-out organism", call. = FALSE)
  ho_require_frozen_state(O$org) }
dir <- file.path(O$out, paste0(O$org, if (O$expr_variant == "averaged") "_averaged" else ""))
if (file.exists(file.path(dir, "DONE"))) stop("REFUSED: ", file.path(dir, "DONE"), " exists: a finished organism cannot be scored again", call. = FALSE)
HO$steps <- O$steps; HO$partners <- O$partners
cfg <- list(raw_args = list(), expr_args = list()); config_sha <- NULL
if (O$org == "bsub") {
  ho_bsub_release_check(); ho_committed(HO$bsub_config, ".", "the B. subtilis config"); cfg <- source(HO$bsub_config, local = TRUE)$value; config_sha <- ho_sha256(HO$bsub_config)
  cf <- file.path("results/heldout/bsub_counts", "counts.csv"); if (!file.exists(cf)) stop("REFUSED: ", cf, " not found: the counts script must be run first", call. = FALSE)
  rec <- utils::read.csv(cf)$config_sha256; if (!identical(as.character(rec), config_sha)) stop("REFUSED: the config differs from the one the counts script used (sha256 ", config_sha, " against ", rec, ")", call. = FALSE)
} else if (nzchar(O$config)) cfg <- source(O$config, local = TRUE)$value
H <- if (O$org == "m3d") { source("analysis/heldout/tests/ho_dev_m3d.R"); ho_dev_common("m3d") } else if (O$org == "synth") { source("analysis/heldout/tests/ho_synth.R"); ho_synthetic("synth", 3L, two_truths = TRUE) } else ho_load(O$org, cfg$expr_args, cfg$raw_args)
if (!is.null(config_sha)) { H$config_sha256 <- config_sha; ho_bsub_names_check(H, "results/heldout/bsub_names", config_sha) }   # scoring must agree with the names-only step
if (O$expr_variant == "averaged") H <- ho_average_conditions(H) else if (O$expr_variant != "none") stop("--expr_variant must be none or averaged")
dir.create(dir, recursive = TRUE, showWarnings = FALSE)
ho_score_org(H, dir, threads = O$threads, boot = O$boot, halves = O$halves, cores = O$cores, seed = O$seed, say = ho_say(file.path(dir, "run.log")), expr_variant = O$expr_variant)
