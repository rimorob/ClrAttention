#!/usr/bin/env Rscript
# Tests of the scoring code (review items 7 to 10 and the log rule of 11) on made-up data: finiteness, half-sample sizes, regulator clusters with inverted heights, completion check,
# checkpoints, resumption after a killed run (files identical to an uninterrupted run), refusal to score twice, fingerprint mismatch, and no score in any run log.
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R"); source("analysis/heldout/tests/ho_synth.R")
ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-112s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
err <- function(expr) { e <- try(expr, silent = TRUE); if (inherits(e, "try-error")) as.character(e) else "" }
base <- file.path(tempdir(), "scoring"); dir.create(base)
cat("7. finiteness\n")
chk("ho_prep stops on a non-finite score (no silent 0)", grepl("non-finite score", err(ho_prep(c(1, NaN, 3)))) && grepl("non-finite score", err(ho_prep(c(1, Inf)))) && !inherits(try(ho_prep(c(1, 2, 2)), silent = TRUE), "try-error"))
H <- ho_synthetic("synth", 3L, two_truths = TRUE); X <- H$X; X[7, 1:40] <- 0; X[9, 1:40] <- 1; cl <- ho_collector(H, FALSE); H2 <- H; H2$X <- X
chk("a half-sample with constant genes still gives finite scores throughout the chain (constant genes score 0 by rule)", err(ho_methods(X[, 1:40], 2, cl$fn)) == "")
d0 <- file.path(base, "s0"); ho_score_org(H, d0, threads = 2, boot = 10, halves = 2, cores = 1, say = function(...) NULL); chk("a tiny run completes", ho_check_complete(d0)$complete)
cc <- function(file, edit) { d <- file.path(base, "cc"); unlink(d, recursive = TRUE); dir.create(d); file.copy(list.files(d0, full.names = TRUE), d); p <- file.path(d, file)
  x <- if (grepl("gz$", file)) utils::read.csv(gzfile(p)) else utils::read.csv(p); x <- edit(x); if (grepl("gz$", file)) { con <- gzfile(p, "w"); utils::write.csv(x, con, row.names = FALSE); close(con) } else utils::write.csv(x, p, row.names = FALSE); ho_check_complete(d) }
for (f in c("point.csv", "boot.csv.gz", "halves.csv")) { r <- cc(f, function(x) { x$tf_ratio[2] <- NA; x }); chk(sprintf("completion check: NA in %s -> incomplete, message names the file only", f), !r$complete && identical(r$why, paste0("missing, non-finite or non-positive ratio in ", f)))
  r <- cc(f, function(x) { x$co_ratio[1] <- 0; x }); chk(sprintf("completion check: ratio 0 in %s -> incomplete", f), !r$complete); r <- cc(f, function(x) { x$co_ratio[1] <- Inf; x }); chk(sprintf("completion check: Inf in %s -> incomplete", f), !r$complete) }
chk("an unchanged copy stays complete", { cc("point.csv", identity)$complete })
pt_orig <- ho_point_table; assign("ho_point_table", function(H, AP) { x <- pt_orig(H, AP); x$tf_ratio[3] <- NaN; x }, globalenv())
d1 <- file.path(base, "s1"); e <- err(ho_score_org(H, d1, threads = 2, boot = 5, halves = 2, cores = 1, say = function(...) NULL)); assign("ho_point_table", pt_orig, globalenv())
chk("a non-finite ratio stops the scoring before DONE is written", grepl("not finishing", e) && !file.exists(file.path(d1, "DONE")) && !file.exists(file.path(d1, "point.csv")))
H3 <- H; H3$config_sha256 <- "abc123"; d3 <- file.path(base, "s3"); ho_score_org(H3, d3, threads = 2, boot = 5, halves = 2, cores = 1, say = function(...) NULL); ri3 <- utils::read.csv(file.path(d3, "run_info.csv"))
chk("run_info.csv records the config hash, the code commit and the code hash", ri3$config_sha256 == "abc123" && "commit" %in% names(ri3) && nzchar(ri3$code_hash) && ri3$boot == 5)
cat("8. half-samples\n")
pr <- data.frame(id = 1:60, group = rep(c(5, 10, 20, 30, 40, 101), each = 10)); hs <- ho_half_sets(pr, 20, 1); chk("numeric study labels: halves hold whole studies and 35% to 65% of the profiles", all(lengths(hs) %in% c(30L)) && all(vapply(hs, function(i) all(table(pr$group[i])[table(pr$group[i]) > 0] == 10L), NA)))
pr2 <- data.frame(id = 1:60, group = rep(c("a", "b", "c", "d", "e"), times = c(1, 1, 1, 1, 56))); chk("studies too unequal for a 35% to 65% half: stops", grepl("outside 35% to 65%", err(ho_half_sets(pr2, 5, 1))))
chk("profiles without a study record: random halves of exactly half", all(lengths(ho_half_sets(data.frame(id = 1:61, group = NA_character_), 10, 1)) == 30L))
cat("9. clusters with inverted heights\n")
inv <- 0; stops <- 0; raw_fail <- 0; for (sd in 1:30) { set.seed(sd); g <- sprintf("gene%04d", 1:800); L <- do.call(rbind, lapply(g[1:60], function(r) data.frame(regulator = sub("^g", "G", r), target = sample(setdiff(g, r), 15)))); u <- sort(unique(c(L$regulator, L$target))); T <- ho_truth("x", L, u)
  h <- stats::hclust(stats::as.dist(1 - ho_jaccard(split(T$edges$ti, T$edges$ri), T$G)), "average"); if (is.unsorted(h$height)) { inv <- inv + 1L; raw_fail <- raw_fail + inherits(try(stats::cutree(h, h = 0.75), silent = TRUE), "try-error") }
  z <- try(ho_clusters(T$edges, T$G), silent = TRUE); if (inherits(z, "try-error")) stops <- stops + 1L }
chk(sprintf("made-up truths whose average-linkage heights are inverted by rounding occur (%d of 30; cutree alone fails on %d of them) and ho_clusters stops on none (%d)", inv, raw_fail, stops), inv > 0 && raw_fail == inv && stops == 0)
cat("10. checkpoints, resumption, refusal to score twice, fingerprint\n")
run <- function(out, extra = character(0), wait = TRUE) system2("Rscript", c("analysis/heldout/ho_score.R", "--org", "synth", "--boot", "30", "--halves", "12", "--threads", "2", "--cores", "1", "--out", shQuote(out), extra), stdout = if (wait) TRUE else FALSE, stderr = if (wait) TRUE else FALSE, wait = wait)
killrun <- function(o) { pat <- shQuote(paste0("[o]ut ", o));   # the bracket keeps the shell that runs pgrep from matching itself
  system2("pkill", c("-9", "-f", pat), stdout = FALSE, stderr = FALSE); for (i in 1:50) { if (system2("pgrep", c("-f", pat), stdout = FALSE, stderr = FALSE) != 0L) return(invisible(TRUE)); Sys.sleep(0.1) }; stop("the scoring process could not be killed") }
oa <- file.path(base, "uninterrupted"); ra <- suppressWarnings(run(oa)); chk("uninterrupted run completes", ho_check_complete(file.path(oa, "synth"))$complete && !dir.exists(file.path(oa, "synth", "checkpoints")))
ob <- file.path(base, "killed"); dirb <- file.path(ob, "synth"); run(ob, wait = FALSE); killed <- FALSE
for (i in 1:6000) { Sys.sleep(0.02); f <- list.files(file.path(dirb, "checkpoints"), pattern = "^half_004_"); if (length(f)) { killrun(ob); killed <- TRUE; break }; if (file.exists(file.path(dirb, "DONE"))) break }
ck <- list.files(file.path(dirb, "checkpoints")); chk(sprintf("a run killed (signal 9) in the middle left checkpoints (%d files), no DONE, no final files", length(ck)), killed && length(ck) >= 3L && length(ck) < 13L && !file.exists(file.path(dirb, "DONE")) && !file.exists(file.path(dirb, "halves.csv")))
rb <- suppressWarnings(run(ob)); if (!file.exists(file.path(dirb, "DONE"))) cat(utils::tail(rb, 6), sep = "\n"); chk("the resumed run completes and says it resumed from checkpoints", ho_check_complete(dirb)$complete && any(grepl("resuming from", rb)) && any(grepl("read from checkpoint", rb)) && utils::read.csv(file.path(dirb, "run_info.csv"))$resumed)
same <- vapply(c("point.csv", "halves.csv", "structure.csv", "inputs.csv"), function(f) identical(utils::read.csv(file.path(oa, "synth", f)), utils::read.csv(file.path(dirb, f))), NA) & TRUE
sb <- identical(utils::read.csv(gzfile(file.path(oa, "synth", "boot.csv.gz"))), utils::read.csv(gzfile(file.path(dirb, "boot.csv.gz")))); chk("files of the resumed run are identical to those of the uninterrupted run (point, boot, halves, structure, inputs)", all(same) && sb)
rc <- suppressWarnings(run(ob)); chk("a finished organism cannot be scored again (DONE present): refused", any(grepl("cannot be scored again", rc)) && !is.null(attr(rc, "status")))
oc <- file.path(base, "fingerprint"); run(oc, wait = FALSE); for (i in 1:6000) { Sys.sleep(0.02); if (length(list.files(file.path(oc, "synth", "checkpoints"), pattern = "^half_002_"))) { killrun(oc); break } }; 
before <- list.files(file.path(oc, "synth", "checkpoints")); r1 <- suppressWarnings(run(oc, c("--seed", "5"))); chk("resuming with another seed: stops, checkpoints untouched", any(grepl("different run", r1)) && identical(before, list.files(file.path(oc, "synth", "checkpoints"))) && !file.exists(file.path(oc, "synth", "DONE")))
r2 <- suppressWarnings(system2("Rscript", c("analysis/heldout/ho_score.R", "--org", "synth", "--boot", "31", "--halves", "12", "--threads", "2", "--cores", "1", "--out", shQuote(oc)), stdout = TRUE, stderr = TRUE)); chk("resuming with another number of bootstrap replicates: stops", any(grepl("different run", r2)))
cat("2. fingerprint: no commit in it; the scoring hash (held-out) or the code hash (others) is\n")
Hs <- ho_synthetic("synth", seed = 1, G = 60L, n = 20L, n_reg = 10L, strength = 0.5); Hh <- Hs; Hh$org <- "mtb"; fp <- function(H, ...) ho_fingerprint(H, 30, 12, 1, "main", ...)
chk("a development organism's fingerprint is the same in two calls (the code hash, no commit)", identical(fp(Hs), fp(Hs)) && !grepl("commit", paste(deparse(body(ho_fingerprint)), collapse = " ")))
chk("a held-out name: the same scoring hash gives the same fingerprint, another scoring hash another", identical(fp(Hh, scoring_sha = "aa"), fp(Hh, scoring_sha = "aa")) && !identical(fp(Hh, scoring_sha = "aa"), fp(Hh, scoring_sha = "bb")))
chk("the averaged run has a fingerprint of its own", !identical(fp(Hh, scoring_sha = "aa"), fp(Hh, scoring_sha = "aa", expr_variant = "averaged")))
cat("11. run logs show no score\n")
lg <- readLines(file.path(oa, "synth", "run.log")); nums <- unlist(regmatches(lg, gregexpr("[0-9]+\\.[0-9]+", lg))); p <- utils::read.csv(file.path(oa, "synth", "point.csv")); sv <- c(p$tf_ratio, p$co_ratio, p$Q)
chk("no number with three or more decimals in the run log", !any(nchar(sub("^[0-9]+\\.", "", nums)) >= 3L))
chk("no score value (rounded to the digits printed) appears in the run log", !any(vapply(nums, function(x) { d <- nchar(sub("^[0-9]+\\.", "", x)); any(round(sv, d) == as.numeric(x)) && d >= 2L }, NA)))
cat(sprintf("TEST (scoring) %s\n", if (ok) "PASSED" else "FAILED")); if (!ok) quit(status = 1)
