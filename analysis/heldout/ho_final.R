#!/usr/bin/env Rscript
# Final reading of the held-out test (docs/plans/heldout_plan_DRAFT.md sections 6, 7, 9 step 6): reads the score files of all included organisms together, after checking by file presence, row
# counts and finiteness only that each is complete, then pools, tests, names the outcomes and prints everything that goes beside the result. Writes estimates.csv for analysis/heldout_power/scree_plot.R.
#   Rscript analysis/heldout/ho_final.R [--scores results/heldout/scores] [--out results/heldout/final] [--suffix _averaged] [--plot 1]
# Held-out organisms: the organisms are read ONLY from the line "Included organisms: a, b" of the committed second freeze (after the frozen-state check of ho_frozen.R); --orgs and --not_completed are refused.
# An included organism that is not complete stops the run, with no result printed, unless the committed run log docs/plans/heldout_run_log.md has the line "Not completed: org, reason".
# Made-up organisms (tests only): --orgs a,b,c [--not_completed b] [--averaged_not_completed a,b]. All checks run before anything is written; the report is written in one piece at the end, and never over an existing report.txt.
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_pool.R")
O <- ho_args(commandArgs(TRUE), list(scores = "results/heldout/scores", orgs = "", not_completed = "", averaged_not_completed = "", out = "results/heldout/final", suffix = "_averaged", plot = 1L, title = "Held-out test: pooled score relative to CLR 2007", plan = HO$plan_file))
options(width = 200); rep_file <- file.path(O$out, "report.txt")
NAMES <- c(mtb = "M. tuberculosis", paer = "P. aeruginosa", athal = "Arabidopsis", bsub = "B. subtilis")
## ---- 0. checks, before anything is printed or written --------------------------------------------------------------------------------------------------
held_mode <- !nzchar(O$orgs)
if (held_mode) {
  if (nzchar(O$not_completed) || nzchar(O$averaged_not_completed)) stop("REFUSED: --not_completed and --averaged_not_completed are for made-up organisms only; for the held-out organisms an organism is not completed only if the committed run log says so", call. = FALSE)
  fs <- ho_require_frozen_state(NULL); orgs <- fs$included; listed <- ho_run_log_not_completed(); avg_listed <- ho_run_log_orgs("Averaged run not completed"); rcc <- ho_run_log_entries("Reading code changed")
} else { orgs <- trimws(strsplit(O$orgs, ",")[[1]]); if (any(orgs %in% HO_ORGS)) stop("REFUSED: --orgs cannot name a held-out organism (", paste(intersect(orgs, HO_ORGS), collapse = ", "), "); they are read from the committed freeze", call. = FALSE)
  nc <- trimws(strsplit(O$not_completed, ",")[[1]]); listed <- data.frame(org = nc, reason = rep("made-up test", length(nc))); na <- trimws(strsplit(O$averaged_not_completed, ",")[[1]]); avg_listed <- data.frame(org = na, reason = rep("made-up test", length(na))); rcc <- character(0); fs <- NULL }
if (!length(orgs) || any(!nzchar(orgs))) stop("no organisms"); if (anyDuplicated(orgs)) stop("duplicated organism name: ", paste(unique(orgs[duplicated(orgs)]), collapse = ", "), call. = FALSE)
if (file.exists(rep_file)) stop("REFUSED: ", rep_file, " already exists; the final reading is made once (choose another --out to read again for a test)", call. = FALSE)
if (any(!listed$org %in% orgs)) stop("REFUSED: 'Not completed' names an organism that is not included: ", paste(setdiff(listed$org, orgs), collapse = ", "), call. = FALSE)
if (!file.exists(O$plan)) stop("plan file not found: ", O$plan, call. = FALSE)
plan_section <- function(file, n) { l <- readLines(file, warn = FALSE); i <- grep(sprintf("^## %d\\.", n), l); if (length(i) != 1L) stop("section ", n, " not found (once) in ", file, call. = FALSE); j <- grep("^## ", l); j <- j[j > i]; l[i:(if (length(j)) j[1] - 1L else length(l))] }
S11 <- plan_section(O$plan, 11L)
st <- lapply(orgs, function(o) ho_check_complete(file.path(O$scores, o))); names(st) <- orgs; complete <- vapply(st, `[[`, NA, "complete"); why <- vapply(st, `[[`, "", "why")
unlisted <- orgs[!complete & !orgs %in% listed$org]
if (length(unlisted)) stop("REFUSED: included organism(s) not completed and not named as 'Not completed' in the run log: ", paste0(unlisted, " (", why[unlisted], ")", collapse = "; "), ". No result is printed while an included organism is unfinished.", call. = FALSE)
if (any(complete & orgs %in% listed$org)) stop("REFUSED: organism(s) named as 'Not completed' have complete score files: ", paste(orgs[complete & orgs %in% listed$org], collapse = ", "), call. = FALSE)
done <- orgs[complete]; notdone <- orgs[!complete]; k <- length(done)
rd <- function(o, f) { p <- file.path(O$scores, o, f); if (grepl("\\.gz$", f)) utils::read.csv(gzfile(p)) else utils::read.csv(p) }
D <- lapply(stats::setNames(done, done), function(o) list(point = rd(o, "point.csv"), boot = rd(o, "boot.csv.gz"), halves = rd(o, "halves.csv"), structure = rd(o, "structure.csv"), run = rd(o, "run_info.csv"), inputs = rd(o, "inputs.csv")))
# every run_info check, for the main and the averaged runs: organism and variant of the folder, frozen settings, scoring hash and manifest of the committed state
read_reading_changed <- FALSE
check_run <- function(r, folder, org, variant) {
  if (nrow(r) != 1L || !all(c("org", "expr_variant", "boot", "halves", "seed", "commit") %in% names(r))) stop("REFUSED: run_info.csv of ", folder, " lacks org, expr_variant, boot, halves, seed or commit", call. = FALSE)
  if (!identical(as.character(r$org), org)) stop("REFUSED: run_info.csv in ", folder, " is for organism '", r$org, "', not '", org, "'", call. = FALSE)
  if (!identical(as.character(r$expr_variant), variant)) stop("REFUSED: run_info.csv in ", folder, " is for the '", r$expr_variant, "' run, expected '", variant, "'", call. = FALSE)
  if (held_mode) { chk <- c(boot = HO$boot, halves = HO$halves, seed = HO$seed, steps = HO$steps, partners = HO$partners, cap = HO$cap, jaccard = HO$jaccard)
    bad <- names(chk)[!vapply(names(chk), function(n) n %in% names(r) && isTRUE(all.equal(as.numeric(r[[n]]), as.numeric(chk[[n]]))), NA)]; if (length(bad)) stop("REFUSED: run_info.csv of ", folder, " differs from the frozen settings in: ", paste(bad, collapse = ", "), call. = FALSE)
    if (!"scoring_sha256" %in% names(r) || !identical(as.character(r$scoring_sha256), fs$scoring_sha256)) stop("REFUSED: ", folder, " was scored under other scoring code, data or package than the committed manifest records (scoring hash differs)", call. = FALSE)
    if (!identical(as.character(r$manifest_sha256), fs$manifest_sha256)) read_reading_changed <<- TRUE }
  invisible(TRUE) }
for (o in done) check_run(D[[o]]$run, o, o, "none")
# organisms with a condition record need a complete averaged run (or a committed line 'Averaged run not completed: org, reason')
has_cond <- vapply(done, function(o) { cond <- D[[o]]$inputs$condition; !is.null(cond) && !all(is.na(cond)) }, NA); names(has_cond) <- done
DA <- list(); bad_avg <- character(0)
for (o in done[has_cond]) { d <- file.path(O$scores, paste0(o, O$suffix)); ck <- if (file.exists(file.path(d, "expected_rows.tsv"))) ho_check_complete(d) else list(complete = FALSE, why = "no averaged run found")
  if (ck$complete) { if (o %in% avg_listed$org) stop("REFUSED: '", o, "' is named as 'Averaged run not completed' but has a complete averaged run", call. = FALSE)
    a <- list(point = utils::read.csv(file.path(d, "point.csv")), boot = utils::read.csv(gzfile(file.path(d, "boot.csv.gz"))), halves = utils::read.csv(file.path(d, "halves.csv")), structure = utils::read.csv(file.path(d, "structure.csv")), run = utils::read.csv(file.path(d, "run_info.csv")))
    check_run(a$run, paste0(o, O$suffix), o, "averaged"); DA[[o]] <- a
  } else if (!o %in% avg_listed$org) bad_avg <- c(bad_avg, paste0(o, " (", ck$why, ")")) }
if (length(bad_avg)) stop("REFUSED: organism(s) with a condition record have no complete averaged run and are not named as 'Averaged run not completed' in the run log: ", paste(bad_avg, collapse = "; "), call. = FALSE)
if (any(!avg_listed$org %in% done[has_cond])) stop("REFUSED: 'Averaged run not completed' names an organism that is not included and completed, or has no condition record: ", paste(setdiff(avg_listed$org, done[has_cond]), collapse = ", "), call. = FALSE)
if (read_reading_changed && !length(rcc)) stop("REFUSED: the manifest now committed differs from the one the scores were made under, and the run log has no line 'Reading code changed: reason'", call. = FALSE)
runs <- do.call(rbind, lapply(done, function(o) { r <- D[[o]]$run; data.frame(organism = o, commit = as.character(r$commit), manifest = substr(if ("manifest_sha256" %in% names(r)) as.character(r$manifest_sha256) else NA, 1, 12), scoring = substr(if ("scoring_sha256" %in% names(r)) as.character(r$scoring_sha256) else NA, 1, 12)) }))
## ---- the report is built in memory and written at the end ---------------------------------------------------------------------------------------------------
LOG <- character(0); say <- function(...) LOG <<- c(LOG, paste0(..., collapse = "")); tab <- function(x, digits = 3) { for (l in capture.output(print(x, digits = digits, row.names = FALSE))) say(l); invisible(x) }
OUT <- list()   # files to write at the end: name -> data.frame
say("== Completion check (file presence, row counts and finiteness only) =="); tab(data.frame(organism = orgs, complete = complete, problem = why), 3)
if (length(notdone)) say("Not completed (", if (held_mode) HO$run_log else "--not_completed", "; the rules for the remaining number of organisms apply): ", paste0(notdone, " (", listed$reason[match(notdone, listed$org)], ")", collapse = "; "))
say(""); say("Recorded at scoring (commits may differ between organisms; the scoring hash must not):"); if (k) tab(runs, 3); if (held_mode) say("Committed manifest sha256 ", substr(fs$manifest_sha256, 1, 12), ", scoring hash ", substr(fs$scoring_sha256, 1, 12))
if (length(rcc)) { say("Reading code changed after scoring (committed run-log line", if (length(rcc) > 1L) "s", "):"); for (l in rcc) say("  Reading code changed: ", l) }
lv <- function(df, what) switch(what, Q = log(df$tf_ratio * df$co_ratio), tf = log(df$tf_ratio), co = log(df$co_ratio))
# organism-level log score per method: the mean over the organism's truths (M. tuberculosis: its two truths), for the point, each bootstrap replicate and each half
org_draws <- function(d, ts, what) {
  avg <- function(df, key) { df <- df[df$truthset == ts, ]; df$v <- lv(df, what); tapply(df$v, list(df[[key]], factor(df$method, HO_METHODS)), mean) }
  pt <- avg(transform(d$point, one = 1), "one")[1, ]; b <- d$boot[d$boot$truthset == ts, ]
  list(point = pt, plain = avg(b[b$type == "plain", ], "rep"), cluster = avg(b[b$type == "cluster", ], "rep"), half = avg(d$halves, "half")) }
# the contrast of two methods uses those two methods only
contrast <- function(dr, a, b) { dd <- function(M) M[, a] - M[, b]; est <- dr$point[[a]] - dr$point[[b]]; vp <- stats::var(dd(dr$plain)); vc <- stats::var(dd(dr$cluster)); vh <- stats::var(dd(dr$half))
  r <- c(est = est, v_regulators_plain = vp, v_regulators_cluster = vc, v_profiles = vh, V = vc + vh, V_plain = vp + vh, V_wider = max(vp, vc) + vh)
  if (!all(is.finite(r))) stop("a contrast of ", a, " and ", b, " is not finite (too few bootstrap replicates or half-samples?)", call. = FALSE); r }
TS <- function(o) unique(D[[o]]$structure$truthset); get_dr <- function(o, ts, what) org_draws(D[[o]], if (ts %in% TS(o)) ts else "main", what)
CON <- list(unit_vs_clr = c("unit_width", "clr_2007"), local_vs_clr = c("local_width", "clr_2007"), legacy_unit_vs_clr = c("legacy_unit", "clr_2007"), legacy_local_vs_clr = c("legacy_local", "clr_2007"),
            stouffer_vs_clr = c("stouffer_signed", "clr_2007"), unit_vs_legacy_unit = c("unit_width", "legacy_unit"), unit_vs_legacy_local = c("unit_width", "legacy_local"),
            local_vs_legacy_unit = c("local_width", "legacy_unit"), local_vs_legacy_local = c("local_width", "legacy_local"), unit_vs_local = c("unit_width", "local_width"),
            unit_vs_stouffer = c("unit_width", "stouffer_signed"), local_vs_stouffer = c("local_width", "stouffer_signed"))
per_org <- function(what, ts = "main", con = CON) do.call(rbind, lapply(done, function(o) { dr <- get_dr(o, ts, what); do.call(rbind, lapply(names(con), function(n) data.frame(organism = o, contrast = n, level = what, as.data.frame(t(contrast(dr, con[[n]][1], con[[n]][2])))))) }))
ci <- function(x, vcol = "V") { x$se <- sqrt(x[[vcol]]); x$lo <- x$est - 1.96 * x$se; x$hi <- x$est + 1.96 * x$se; x }
if (k >= 1L) { PO <- per_org("Q"); POtf <- per_org("tf", con = CON[1:2]); POco <- per_org("co", con = CON[1:2]); OUT[["per_organism_contrasts.csv"]] <- rbind(PO, POtf, POco) }
pool_of <- function(po, n, Vcol = "V") { x <- po[po$contrast == n, ]; ho_pool_one(x$est, x[[Vcol]]) }
## ---- 3. the test ------------------------------------------------------------------------------------------------------------------------------------------
say(""); say("== Organisms included: ", paste(ifelse(done %in% names(NAMES), NAMES[done], done), collapse = ", "), " (", k, ") ==")
if (k == 0L) say("No organism completed: the feasibility result only (no estimate, no pooled test).")
if (k >= 1L) {
  e2 <- do.call(cbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) PO$est[PO$contrast == n])); v2 <- do.call(cbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) PO$V[PO$contrast == n]))
  res <- if (k >= 2L) ho_outcomes(e2, v2) else NULL
  say(""); say("== Per-organism log(Q of method / Q of CLR 2007): estimate, standard error (regulators by cluster bootstrap + profiles by half-samples), 95% interval (normal, combined variance), one-sided p that CLR 2007 is better ==")
  x <- PO[PO$contrast %in% c("unit_vs_clr", "local_vs_clr", "legacy_unit_vs_clr", "legacy_local_vs_clr", "stouffer_vs_clr"), ]; x <- ci(x); x$ratio <- exp(x$est); x$p_clr_better <- stats::pnorm(x$est / x$se)
  tab(x[c("organism", "contrast", "est", "se", "lo", "hi", "ratio", "p_clr_better", "v_regulators_cluster", "v_regulators_plain", "v_profiles")], 3)
  say(""); say("== Each organism's two factors of Q against CLR 2007 (log of the TF-to-gene ratio and of the co-membership ratio), with 95% intervals ==")
  fo <- rbind(cbind(factor = "TF-to-gene", ci(POtf)), cbind(factor = "co-membership", ci(POco))); tab(fo[c("organism", "factor", "contrast", "est", "se", "lo", "hi")], 3)
  mt <- do.call(rbind, lapply(done, function(o) { p <- D[[o]]$point; p <- p[p$truthset == "main", ]; if (length(unique(p$truth)) < 2L) return(NULL)
    do.call(rbind, lapply(unique(p$truth), function(tr) { q <- p[p$truth == tr, ]; lq <- stats::setNames(log(q$tf_ratio * q$co_ratio), q$method); data.frame(organism = o, truth = tr, unit_vs_clr = lq[["unit_width"]] - lq[["clr_2007"]], local_vs_clr = lq[["local_width"]] - lq[["clr_2007"]],
      tf_unit_vs_clr = log(q$tf_ratio[q$method == "unit_width"] / q$tf_ratio[q$method == "clr_2007"]), co_unit_vs_clr = log(q$co_ratio[q$method == "unit_width"] / q$co_ratio[q$method == "clr_2007"])) })) }))
  if (!is.null(mt)) { say(""); say("== Organisms with two truths: each truth's own point estimate (the organism's estimate is their mean) =="); tab(mt, 3) }
  say(""); say("== RESULT ==")
  if (k >= 3L) {
    for (j in 1:2) { r <- res$pooled[[j]]; say(sprintf("%s: pooled log ratio to CLR 2007 %+.3f (95%% interval %+.3f to %+.3f; ratio %.3f), t = %.2f on %d degrees of freedom, one-sided p %.4f (better) / %.4f (worse); Holm-adjusted %.4f / %.4f -> %s",
      c("Unit width", "Local width")[j], r$mu, r$lo, r$hi, exp(r$mu), r$t, r$df, r$p_better, r$p_worse, res$p_up[j], res$p_dn[j], toupper(res$outcome[j]))) }
    say(sprintf("Both outcomes together: unit width %s; local width %s.", tolower(res$outcome[1]), tolower(res$outcome[2])))
  } else if (k == 2L) { say("Two organisms: estimates only, no pass or fail."); for (j in 1:2) { r <- res$pooled[[j]]; say(sprintf("%s: pooled %+.3f (%+.3f to %+.3f)", c("Unit width", "Local width")[j], r$mu, r$lo, r$hi)) }
  } else say("One organism: the feasibility result only (the per-organism table above); no pooled test.") }
## ---- 4. printed beside the result ---------------------------------------------------------------------------------------------------------------------------
if (k >= 2L) {
  say(""); say("== Each primary and each other method against CLR 2007, pooled (95% intervals) ==")
  pl <- do.call(rbind, lapply(names(CON), function(n) cbind(contrast = n, pool_of(PO, n)[c("k", "mu", "lo", "hi", "t", "p_better", "tau")]))); tab(pl, 3); OUT[["pooled_contrasts.csv"]] <- pl
  say(""); say("== Organisms in which CLR 2007 is significantly better (combined variance, Holm over the organisms, one-sided 0.05) ==")
  for (n in c("unit_vs_clr", "local_vs_clr")) { x <- PO[PO$contrast == n, ]; cb <- ho_clr_better(x$est, x$V); say(sprintf("%s: %s", n, if (length(cb$flagged)) paste0(x$organism[cb$flagged], " (adjusted p ", signif(cb$adj[cb$flagged], 3), ")", collapse = "; ") else "none")) }
  say(""); say("== Each factor of Q, pooled: log of the TF-to-gene and the co-membership ratio to CLR 2007 ==")
  fl <- do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) rbind(cbind(factor = "TF-to-gene", contrast = n, pool_of(POtf, n)[c("k", "mu", "lo", "hi", "t", "tau")]), cbind(factor = "co-membership", contrast = n, pool_of(POco, n)[c("k", "mu", "lo", "hi", "t", "tau")]))))
  tab(fl, 3)
  say(""); say("== Spread between organisms, prediction interval for a new organism (k - 2 degrees of freedom), equal-weight average, and each organism left out ==")
  sp <- do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) { x <- PO[PO$contrast == n, ]; p <- ho_pool_one(x$est, x$V); ew <- ho_equal_weight(x$est)
    data.frame(contrast = n, spread_tau = p$tau, prediction_lo = p$pi_lo, prediction_hi = p$pi_hi, equal_weight_mean = ew$mu, equal_weight_lo = ew$lo, equal_weight_hi = ew$hi) })); tab(sp, 3)
  if (k >= 3L) { lo <- do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) { x <- PO[PO$contrast == n, ]; do.call(rbind, lapply(seq_len(k), function(i) { p <- ho_pool_one(x$est[-i], x$V[-i]); data.frame(contrast = n, left_out = x$organism[i], k = p$k, mu = p$mu, lo = p$lo, hi = p$hi, t = p$t, p_better = p$p_better) })) })); tab(lo, 3) }
  say(""); say("== Noise: regulator variance by cluster and plain bootstrap, profile variance by half-samples (primary contrasts) ==")
  nz <- PO[PO$contrast %in% c("unit_vs_clr", "local_vs_clr"), c("organism", "contrast", "v_regulators_plain", "v_regulators_cluster", "v_profiles")]; nz$ratio_of_standard_errors_cluster_over_plain <- sqrt(nz$v_regulators_cluster / nz$v_regulators_plain); nz$profile_share_of_total <- nz$v_profiles / (nz$v_profiles + nz$v_regulators_cluster); tab(nz, 3)
  say("The half-sample variance may recover only about 80% of the variance of the full set, so the check on single organisms has a false-alarm rate of about 6 to 7% rather than 5%.")
  ## alternative analyses: each organism's variant truthsets and the plain bootstrap
  say(""); say("== Sensitivity analyses (reported, with no effect on the outcome): unit and local width against CLR 2007 ==")
  alt <- do.call(rbind, lapply(done, function(o) do.call(rbind, lapply(setdiff(TS(o), "main"), function(ts) do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) { dr <- get_dr(o, ts, "Q"); data.frame(organism = o, truthset = ts, contrast = n, as.data.frame(t(contrast(dr, CON[[n]][1], CON[[n]][2])))) }))))))
  pool_alt <- function(ts) { say(sprintf("Pooled with '%s' in place of the main truth for %s:", ts, paste(unique(alt$organism[alt$truthset == ts]), collapse = ", ")))
    say(paste(vapply(c("unit_vs_clr", "local_vs_clr"), function(n) { x <- PO[PO$contrast == n, ]; a <- alt[alt$truthset == ts & alt$contrast == n, ]; for (o in a$organism) { x$est[x$organism == o] <- a$est[a$organism == o]; x$V[x$organism == o] <- a$V[a$organism == o] }
      p <- ho_pool_one(x$est, x$V); sprintf("  %s %+.3f (%+.3f to %+.3f), t = %.2f", n, p$mu, p$lo, p$hi, p$t) }, ""), collapse = "\n")) }
  if (!is.null(alt) && nrow(alt)) { alt <- ci(alt); tab(alt[c("organism", "truthset", "contrast", "est", "se", "lo", "hi")], 3); OUT[["sensitivity_truthsets.csv"]] <- alt; for (ts in unique(alt$truthset)) pool_alt(ts) }
  plainp <- do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) { x <- PO[PO$contrast == n, ]; w <- ho_pool_one(x$est, x$V_plain); data.frame(contrast = n, variance = "plain regulator bootstrap + half-samples", mu = w$mu, lo = w$lo, hi = w$hi, t = w$t, p_better = w$p_better) })); tab(plainp, 3)
  ## averaging per condition (expression sensitivity): results, or the reason why there are none
  say(""); say("== Sensitivity: profiles averaged per condition ==")
  for (o in done) {
    if (!has_cond[[o]]) say(o, ": not available (no condition record)")
    else if (!o %in% names(DA)) say(o, ": NOT RUN (a condition record exists; the run log says: Averaged run not completed, ", avg_listed$reason[match(o, avg_listed$org)], ")")
    else { a <- do.call(rbind, lapply(c("unit_vs_clr", "local_vs_clr"), function(n) data.frame(organism = o, contrast = n, as.data.frame(t(contrast(org_draws(DA[[o]], "main", "Q"), CON[[n]][1], CON[[n]][2])))))); a <- ci(a); say(o, ": averaged per condition"); tab(a[c("organism", "contrast", "est", "se", "lo", "hi")], 3) } }
  ## the pooled result without the Nicolas-only links (plan section 4, item 7)
  say(""); say("== Pooled result without the Nicolas-only links (plan section 4, item 7) ==")
  if (!"bsub" %in% orgs) say("B. subtilis is not included in this reading.")
  else if (!"bsub" %in% done) say("Not available: B. subtilis did not complete.")
  else if (!"without_nicolas_only_links" %in% TS("bsub")) say("Not available: the B. subtilis truth has no source column, so Nicolas-only links could not be identified (no such variant was scored).")
  else pool_alt("without_nicolas_only_links")
  ## scree plot inputs
  five <- c("unit_width", "local_width", "legacy_unit", "legacy_local", "stouffer_signed"); cn <- c(unit_width = "unit_vs_clr", local_width = "local_vs_clr", legacy_unit = "legacy_unit_vs_clr", legacy_local = "legacy_local_vs_clr", stouffer_signed = "stouffer_vs_clr")
  est <- do.call(rbind, lapply(five, function(m) { x <- PO[PO$contrast == cn[[m]], ]; data.frame(method = HO_LABEL[[m]], role = if (m %in% c("unit_width", "local_width")) "primary" else "other", dataset = ifelse(x$organism %in% names(NAMES), NAMES[x$organism], x$organism), est = x$est, var = x$V) }))
  OUT[["estimates.csv"]] <- est; say(""); say("== Scree table of the methods (pooled log ratio to CLR 2007, in rank order) =="); tab(ho_pool_methods(est), 3) }
## ---- disclosures ------------------------------------------------------------------------------------------------------------------------------------------------
say(""); say("== Disclosures: section 11 of the plan (", O$plan, "), verbatim =="); for (l in S11) say(l)
say(""); say("== Notes on the data of this reading ==")
if ("paer" %in% orgs) say("- P. aeruginosa: the compendium has no study record, so its half-samples are random halves of the profiles, not whole studies. Its own interval and its check of whether CLR 2007 is significantly better may therefore be too narrow. Its compendium holds 26 exact duplicate profiles (counted from the expression table alone).")
say("- Organisms in which averaging per condition cannot be done (no condition record) are named in the sensitivity section above.")
say(""); say("Next (plan section 9, step 7): bring docs/truth_inventory.md up to date and summarise which truths are used, which are still unused, and what each is kept for.")
## ---- write, at the end ------------------------------------------------------------------------------------------------------------------------------------------
dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
for (nm in names(OUT)) utils::write.csv(OUT[[nm]], file.path(O$out, nm), row.names = FALSE)
if (O$plot == 1L && "estimates.csv" %in% names(OUT)) { sub <- sprintf("%d organisms pooled by random effects with the Hartung-Knapp interval; one dot per organism", k)
  r <- system2("Rscript", c("analysis/heldout_power/scree_plot.R", shQuote(file.path(O$out, "estimates.csv")), shQuote(file.path(O$out, "scree_methods_heldout")), shQuote(O$title), shQuote(sub)), stdout = FALSE, stderr = FALSE)
  LOG <- append(LOG, paste0("Scree plot: ", if (r == 0L) file.path(O$out, "scree_methods_heldout.png") else "failed"), after = length(LOG) - 3L) }
writeLines(LOG, rep_file); cat(LOG, sep = "\n")
