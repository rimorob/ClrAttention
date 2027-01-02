#!/usr/bin/env Rscript
# Time and peak memory of the scoring chain on ONE organism's expression, with NO truth loaded (docs/plans/heldout_plan_DRAFT.md section 14). Computes the six methods once and throws every score
# away; the evaluation and bootstrap costs are timed on random stand-in pairs and random groups of the size of the Arabidopsis truth (no truth file is read, so no score is related to any truth).
# Writes only timings and memory. Never load a truth file in this process.
#   OPENBLAS_NUM_THREADS=16 nice -n 19 Rscript analysis/heldout/ho_timing.R --org athal|mtb|paer [--threads 16] [--out results/heldout/timing]
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R")
O <- ho_args(commandArgs(TRUE), list(org = "athal", threads = 16L, out = "results/heldout/timing", n_tf_regs = 345L, n_tf_known = 14441L, n_groups = 345L, group_size = 210L, group_genes = 14374L, reps = 3L))
stopifnot(O$org %in% c("mtb", "paer", "athal")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE); say <- ho_say(file.path(O$out, sprintf("%s.log", O$org)))
expr <- ho_expression(O$org); X <- expr$X; G <- nrow(X); n <- ncol(X); say(sprintf("%s: %d genes x %d profiles (matrix of one G x G double = %.2f GB), %d constant genes dropped; threads %d", O$org, G, n, G^2 * 8 / 1e9, length(expr$dropped), O$threads))
## random stand-ins of the size of the truth: TF-to-gene pairs and co-membership groups (labels random; nothing here touches a truth file)
set.seed(1); ntf <- as.numeric(O$n_tf_regs) * O$n_tf_known; pi <- sample.int(G, O$n_tf_regs); ti <- rep(pi, each = O$n_tf_known); tj <- as.integer(unlist(lapply(pi, function(r) sample(setdiff(seq_len(G), r), O$n_tf_known)))); ti <- ti[seq_along(tj)]
tylab <- as.raw(stats::runif(length(ti)) < 0.0147); gin <- sort(sample.int(G, min(G, O$group_genes))); m <- length(gin); npair <- as.numeric(m) * (m - 1) / 2
members <- lapply(seq_len(O$n_groups), function(k) sort(sample.int(m, O$group_size))); pos_in <- unlist(members); gid <- rep(seq_len(O$n_groups) - 1L, lengths(members)); o <- order(pos_in, gid); gstart <- c(0L, cumsum(tabulate(pos_in, m))); gmem <- gid[o]
colab <- co_labels(gstart, gmem); maskr <- as.raw(rep(1L, npair)); say(sprintf("stand-ins: %d TF pairs, %d genes / %.0f co-membership pairs (%.1f%% positive)", length(ti), m, npair, 100 * mean(colab == as.raw(1L))))
tm <- data.frame(step = character(), seconds = numeric(), peak_rss_gb = numeric()); mark <- function(step, t0) { s <- as.numeric(difftime(Sys.time(), t0, units = "secs")); tm[nrow(tm) + 1L, ] <<- list(step, s, ho_vmhwm_gb()); say(sprintf("%-46s %8.0f s   peak RSS so far %.1f GB", step, s, ho_vmhwm_gb())) }
last <- Sys.time(); t_all <- last; timed_fn <- function(id, S) { mark(paste("method:", id), last)
  t1 <- Sys.time(); v <- S[cbind(ti, tj)]; p <- ho_prep(v); a <- wap_cpp(p$o, p$last, tylab, rep(1, length(ti))); rm(v, p); mark(paste("  evaluation, TF-to-gene axis:", id), t1)
  t1 <- Sys.time(); v <- ut_pack(S, gin); p <- ho_prep(v); a <- wap_cpp(p$o, p$last, colab, as.numeric(maskr)); if (id == "unit_width") PREP <<- p; rm(v); if (id != "unit_width") rm(p); invisible(gc(verbose = FALSE)); mark(paste("  evaluation, co-membership axis:", id), t1); last <<- Sys.time() }
PREP <- NULL; mi_t0 <- Sys.time(); mi <- ho_mi(X, O$threads); mark("mutual information", mi_t0); t_mi <- tm$seconds[1]; last <- Sys.time()
# the same order of methods as ho_methods, with the mutual information already done
M <- mi$M; S <- clr::clr_calibrate(M, combine = "euclidean"); timed_fn("clr_2007", S); rm(S); S <- clr::clr_calibrate(M, combine = "stouffer"); timed_fn("stouffer_signed", S)
R <- clr::attention_unit_width(S); timed_fn("unit_width", R); rm(R); invisible(gc(verbose = FALSE)); last <- Sys.time(); R <- clr::attention_local_width(S, partners = HO$partners); timed_fn("local_width", R); rm(R, S); invisible(gc(verbose = FALSE)); last <- Sys.time()
C <- clr::clr_calibrate(M, combine = "stouffer", clip = TRUE); rm(M); invisible(gc(verbose = FALSE)); last <- Sys.time(); R <- ho_legacy_unit(C); timed_fn("legacy_unit", R); rm(R); invisible(gc(verbose = FALSE)); last <- Sys.time(); R <- ho_legacy_local(C); timed_fn("legacy_local", R); rm(R, C); invisible(gc(verbose = FALSE))
total <- as.numeric(difftime(Sys.time(), t_all, units = "secs")); say(sprintf("one full run (six methods incl. mutual information and random-pair evaluation): %.0f s = %.1f h; peak RSS %.1f GB", total, total / 3600, ho_vmhwm_gb()))
## bootstrap replicate cost on the stand-in structure (weights + six weighted average precisions on each axis), using the unit-width ranking for all six methods (same size)
if (!is.null(PREP)) { cnt <- stats::rpois(O$n_groups, 1); wtf <- rpois(length(ti), 1) * 1; t1 <- Sys.time()
  for (r in seq_len(O$reps)) { w <- co_weights(gstart, gmem, as.numeric(cnt), maskr); b <- wap_cpp(PREP$o, PREP$last, colab, w) }; sec_co_w <- as.numeric(difftime(Sys.time(), t1, units = "secs")) / O$reps
  t1 <- Sys.time(); for (r in seq_len(O$reps)) w <- co_weights(gstart, gmem, as.numeric(cnt), maskr); sec_w <- as.numeric(difftime(Sys.time(), t1, units = "secs")) / O$reps
  mark("bootstrap replicate: one weight vector + one average precision (co-membership)", t1); say(sprintf("per replicate: weights %.1f s; one co-membership average precision %.1f s; six methods -> %.1f s; plus TF axis (small)", sec_w, sec_co_w - sec_w, sec_w + 6 * (sec_co_w - sec_w))); 
  boot_rep <- sec_w + 6 * (sec_co_w - sec_w) } else boot_rep <- NA_real_
t_rest <- total - t_mi; half <- t_mi * 0.5 + t_rest
est <- data.frame(quantity = c("one full run, seconds", "mutual information, seconds", "everything else, seconds", "estimated one half-sample (mutual information scales with the number of profiles), seconds", "estimated 20 half-samples, hours",
  "estimated bootstrap per replicate (six methods, co-membership axis dominates), seconds", "estimated 1000 + 1000 replicates on one core, hours", "peak RSS, GB", "threads"),
  value = c(total, t_mi, t_rest, half, 20 * half / 3600, boot_rep, 2000 * boot_rep / 3600, ho_vmhwm_gb(), O$threads))
utils::write.csv(tm, file.path(O$out, sprintf("%s_steps.csv", O$org)), row.names = FALSE); utils::write.csv(est, file.path(O$out, sprintf("%s_estimates.csv", O$org)), row.names = FALSE); print(est, row.names = FALSE); say("done; no score was kept")
