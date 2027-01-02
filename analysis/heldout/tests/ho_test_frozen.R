#!/usr/bin/env Rscript
# Tests of the frozen-state checks and of ho_final.R under them (review items 1 to 6, 11, 12). Everything runs in throw-away git repositories with made-up data and made-up score files;
# no freeze file is created in the real repository and no held-out file is opened.
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/tests/ho_fake.R"); source("analysis/heldout/tests/ho_repo.R")
ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-110s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
refused <- function(r, pat = "REFUSED") any(grepl(pat, r)) && !is.null(attr(r, "status")); ran <- function(r) is.null(attr(r, "status"))
base <- file.path(tempdir(), "frz"); dir.create(base)
## ---- the fixture: a repository whose second freeze includes mtb, paer, athal; made-up score files written under its results/ --------------------------------------------------------------
rp <- ho_make_repo(file.path(base, "r1"), c("mtb", "paer", "athal"))
chk("real repository: no freeze file, no manifest were created", !file.exists(HO$freeze_file) && !file.exists(HO$manifest_file))
head1 <- ho_git_head(rp); msha <- ho_sha256(file.path(rp, HO$manifest_file)); sc <- file.path(rp, "results/heldout/scores")
ssha <- ho_check_manifest(rp)$scoring_sha256
mk <- function(o, i, variant = "none", ...) ho_fake_scores(file.path(sc, if (variant == "averaged") paste0(o, "_averaged") else o), list(a = c(unit_width = 0.25, local_width = 0.25, legacy_unit = 0.1, legacy_local = 0.1, stouffer_signed = 0.02)), B = 1000L, nh = 20L, sd_reg = 0.05, sd_half = 0.05, seed = 300 + i,
  shift = c(0.04, -0.04, 0.02)[i], commit = head1, manifest_sha256 = msha, scoring_sha256 = ssha, org = o, variant = variant, ...)
cnd <- rep(paste0("c", 1:50), each = 2); mk("mtb", 1, condition = cnd); mk("mtb", 1, "averaged", condition = cnd); mk("paer", 2); mk("athal", 3)
rc <- function(expr_fn) { e <- try(expr_fn(), silent = TRUE); if (inherits(e, "try-error")) as.character(e) else "" }
fin <- function(rp, args = "", out = "results/out") ho_sh(rp, paste("Rscript analysis/heldout/ho_final.R --plot 0 --out", out, args))
cat("1. organisms from the committed freeze only\n")
r <- fin(rp, "", "results/o1"); chk("runs: three organisms read from the 'Included organisms' line, RESULT printed", ran(r) && any(grepl("== RESULT ==", r)) && any(grepl("Organisms included: M. tuberculosis, P. aeruginosa, Arabidopsis \\(3\\)", r)))
rep1 <- readLines(file.path(rp, "results/o1/report.txt")); chk("the report file has the same text as the printed output", identical(trimws(rep1[nzchar(rep1)]), trimws(r[nzchar(r)])))
r <- fin(rp, "--orgs mtb,paer", "results/o2"); chk("--orgs naming held-out organisms is refused", refused(r, "REFUSED: --orgs cannot name") && !dir.exists(file.path(rp, "results/o2")))
r <- fin(rp, "--not_completed mtb", "results/o3"); chk("--not_completed is refused for the held-out organisms", refused(r, "REFUSED: --not_completed") && !dir.exists(file.path(rp, "results/o3")))
for (bad in list(c("mtb", "mtb"), c("mtb", "foo"))) { rb <- ho_make_repo(file.path(base, "rb"), bad, manifest = FALSE); e <- try(ho_require_frozen_state(root = rb), silent = TRUE)
  chk(sprintf("freeze line '%s': stops (%s)", paste(bad, collapse = ", "), if (bad[2] == "mtb") "duplicated" else "unknown"), inherits(e, "try-error") && grepl(if (bad[2] == "mtb") "duplicated" else "unknown organism", as.character(e))) }
## ---- 3. report exists ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------
r <- fin(rp, "", "results/o1"); chk("3. refuses to run when report.txt already exists in --out", refused(r, "already exists") && identical(readLines(file.path(rp, "results/o1/report.txt")), rep1))
## ---- 2. incomplete organisms --------------------------------------------------------------------------------------------------------------------------------------------------------------
unlink(file.path(sc, "athal/DONE")); r <- fin(rp, "", "results/o4"); chk("2. an incomplete included organism stops the run: no result, no output directory", refused(r, "not completed and not named") && !any(grepl("RESULT", r)) && !dir.exists(file.path(rp, "results/o4")))
writeLines(c("# run log", "Not completed: athal, ran out of disk"), file.path(rp, "docs/plans/heldout_run_log.md")); r <- fin(rp, "", "results/o5"); chk("   the run log uncommitted does not count (REFUSED)", refused(r, "not committed|does not exist") && !dir.exists(file.path(rp, "results/o5")))
ho_git_in(rp, "add", "docs/plans/heldout_run_log.md"); ho_git_in(rp, "commit", "-q", "-m", "log"); r <- fin(rp, "", "results/o5")
chk("   committed 'Not completed: athal, reason': reported as not completed with its reason, rules for two organisms apply", ran(r) && any(grepl("Not completed.*athal \\(ran out of disk\\)", r)) && any(grepl("Two organisms: estimates only", r)))
writeLines("x", file.path(sc, "athal/DONE")); r <- fin(rp, "", "results/o6"); chk("   an organism named in the log that has complete files is refused", refused(r, "named as 'Not completed' have complete"))
unlink(file.path(rp, "docs/plans/heldout_run_log.md")); ho_git_in(rp, "commit", "-q", "-a", "-m", "no log")
## ---- 4. run_info and commits --------------------------------------------------------------------------------------------------------------------------------------------------------------------
ri <- file.path(sc, "paer/run_info.csv"); d <- utils::read.csv(ri); d2 <- d; d2$boot <- 500L; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o7"); chk("4. run_info with boot 500 instead of the frozen 1000 is refused", refused(r, "differs from the frozen settings in: boot"))
d2 <- d; d2$seed <- 1L; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o8"); chk("   run_info with another seed is refused", refused(r, "frozen settings in: seed"))
d2 <- d; d2$commit <- strrep("a", 40); utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o9"); chk("1. an organism scored at another (unrelated) commit does not block the reading; every recorded commit is printed", ran(r) && any(grepl(strrep("a", 40), r)) && any(grepl(head1, r)))
d2 <- d; d2$scoring_sha256 <- "0"; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o10"); chk("4. scored under another scoring hash: refused", refused(r, "scoring hash differs"))
d2 <- d; d2$manifest_sha256 <- "0"; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o10b"); chk("4. same scoring hash but another full manifest hash and no 'Reading code changed' line: refused", refused(r, "Reading code changed") && !dir.exists(file.path(rp, "results/o10b")))
writeLines(c("# run log", "Reading code changed: repaired the report layout"), file.path(rp, "docs/plans/heldout_run_log.md")); ho_git_in(rp, "add", "docs/plans/heldout_run_log.md"); ho_git_in(rp, "commit", "-q", "-m", "reading code changed"); r <- fin(rp, "", "results/o10c")
chk("4. with the committed line 'Reading code changed: reason' the reading runs and the report prints that line", ran(r) && any(grepl("Reading code changed: repaired the report layout", r)))
unlink(file.path(rp, "docs/plans/heldout_run_log.md")); ho_git_in(rp, "commit", "-q", "-a", "-m", "no log")
d2 <- d; d2$org <- "athal"; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o10d"); chk("8. run_info.csv of another organism in the folder: refused", refused(r, "is for organism 'athal', not 'paer'"))
d2 <- d; d2$expr_variant <- "averaged"; utils::write.csv(d2, ri, row.names = FALSE); r <- fin(rp, "", "results/o10e"); chk("8. run_info.csv of the wrong variant in the folder: refused", refused(r, "expected 'none'"))
utils::write.csv(d, ri, row.names = FALSE)
## ---- 5. non-finite and missing values ---------------------------------------------------------------------------------------------------------------------------------------------------
hp <- file.path(sc, "athal/halves.csv"); h <- utils::read.csv(hp); h2 <- h; h2$tf_ratio[h2$method == "stouffer_signed" & h2$half == 3] <- NA; utils::write.csv(h2, hp, row.names = FALSE)
r <- fin(rp, "", "results/o11"); chk("5. a missing ratio in a half-sample makes the organism incomplete and stops the run (no NA-times-zero contrast is ever formed)", refused(r, "non-finite or non-positive ratio in halves.csv") && !any(grepl("RESULT", r)))
h2 <- h; h2$co_ratio[5] <- 0; utils::write.csv(h2, hp, row.names = FALSE); r <- fin(rp, "", "results/o12");
 chk("   a ratio of 0 does too", refused(r, "non-finite or non-positive"))
utils::write.csv(h, hp, row.names = FALSE)
## ---- 6, 7: averaged runs ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------
ari <- file.path(sc, "mtb_averaged/run_info.csv"); da <- utils::read.csv(ari); d2 <- da; d2$boot <- 500L; utils::write.csv(d2, ari, row.names = FALSE); r <- fin(rp, "", "results/o14"); chk("6. an averaged run with the wrong settings is refused (every run_info check applies)", refused(r, "mtb_averaged differs from the frozen settings in: boot"))
d2 <- da; d2$scoring_sha256 <- "0"; utils::write.csv(d2, ari, row.names = FALSE); r <- fin(rp, "", "results/o15"); chk("6. an averaged run under another scoring hash is refused", refused(r, "mtb_averaged was scored under other scoring code"))
d2 <- da; d2$org <- "paer"; utils::write.csv(d2, ari, row.names = FALSE); r <- fin(rp, "", "results/o16"); chk("8. an averaged run_info of another organism is refused", refused(r, "not 'mtb'"))
d2 <- da; d2$expr_variant <- "none"; utils::write.csv(d2, ari, row.names = FALSE); r <- fin(rp, "", "results/o17"); chk("6. an averaged folder whose run_info says 'none' is refused (variant recorded and checked)", refused(r, "expected 'averaged'")); utils::write.csv(da, ari, row.names = FALSE)
r <- fin(rp, "", "results/o18"); chk("   with the averaged run complete: the reading runs and prints the averaged estimate", ran(r) && any(grepl("mtb: averaged per condition", r)))
av <- file.path(sc, "mtb_averaged"); file.rename(av, paste0(av, "_off")); r <- fin(rp, "", "results/o19"); chk("7. an organism with a condition record and no complete averaged run stops the reading (no output)", refused(r, "no complete averaged run") && !dir.exists(file.path(rp, "results/o19")))
writeLines(c("# run log", "Averaged run not completed: mtb, ran out of time"), file.path(rp, "docs/plans/heldout_run_log.md")); ho_git_in(rp, "add", "docs/plans/heldout_run_log.md"); ho_git_in(rp, "commit", "-q", "-m", "averaged log"); r <- fin(rp, "", "results/o20")
chk("7. a committed 'Averaged run not completed: mtb, reason' lets the reading run; the report says NOT RUN with the reason", ran(r) && any(grepl("mtb: NOT RUN.*ran out of time", r)))
file.rename(paste0(av, "_off"), av); r <- fin(rp, "", "results/o21"); chk("7. a listed organism that has a complete averaged run is refused", refused(r, "has a complete averaged run"))
unlink(file.path(rp, "docs/plans/heldout_run_log.md")); ho_git_in(rp, "commit", "-q", "-a", "-m", "no log")
## ---- 9: the plan file ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
mp <- utils::read.delim(file.path(rp, HO$manifest_file), stringsAsFactors = FALSE); chk("9. the plan file is in the manifest as kind code", any(mp$kind == "code" & mp$path == HO$plan_file))
pf <- file.path(rp, HO$plan_file); po <- readLines(pf); writeLines(c(po, "An uncommitted edit."), pf); chk("9. an uncommitted edit of the plan file: refused (not clean)", grepl("not clean in git", rc(function() ho_check_manifest(rp))) && grepl("heldout_plan_DRAFT", rc(function() ho_check_manifest(rp))))
ho_git_in(rp, "commit", "-q", "-a", "-m", "plan edited"); chk("9. the edited plan committed but not in the manifest: refused (differs from the manifest)", grepl(paste0("differ from the manifest: ", HO$plan_file), rc(function() ho_check_manifest(rp)))); writeLines(po, pf); ho_git_in(rp, "commit", "-q", "-a", "-m", "plan restored"); chk("   plan restored: allowed", rc(function() ho_check_manifest(rp)) == "")
## ---- 6. what is printed --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
ok6 <- function(pat) any(grepl(pat, rep1)); plan <- readLines(HO$plan_file); i <- grep("^## 11\\.", plan); j <- grep("^## ", plan); j <- j[j > i][1]; S11 <- plan[i:(j - 1L)]
chk("6. per-organism estimates with 95% intervals (columns lo, hi)", ok6("organism +contrast +est +se +lo +hi +ratio"))
chk("   each organism's two factors with intervals", ok6("Each organism's two factors of Q") && ok6("TF-to-gene +unit_vs_clr") && ok6("co-membership +local_vs_clr"))
chk("   averaging per condition: 'not available (no condition record)' for the organisms without a record, and the averaged estimate for mtb", sum(grepl("not available \\(no condition record\\)", rep1)) == 2L && sum(grepl("mtb: averaged per condition", rep1)) == 1L)
chk("   the result without Nicolas-only links: an explicit line saying B. subtilis is not included", ok6("without the Nicolas-only links") && ok6("B. subtilis is not included in this reading"))
chk("   section 11 of the plan verbatim (every line)", all(trimws(S11[nzchar(S11)]) %in% trimws(rep1)))
chk("   the P. aeruginosa note: random profiles, interval too narrow, 26 duplicate profiles", ok6("random halves of the profiles") && ok6("26 exact duplicate profiles"))
ko <- file.path(base, "r0"); ro <- ho_make_repo(ko, c("mtb"), run_log = "Not completed: mtb, test"); ho_git_in(ro, "add", "-f", "docs"); ho_git_in(ro, "commit", "-q", "-m", "log")
r <- ho_sh(ro, "Rscript analysis/heldout/ho_final.R --plot 0 --out results/o0"); chk("   no organism completed: the feasibility line is printed, no pooled test", ran(r) && any(grepl("No organism completed: the feasibility result only", r)))
## ---- 12. manifest ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
chk("12. the committed manifest and unchanged files pass", !inherits(try(ho_require_frozen_state("mtb", rp), silent = TRUE), "try-error"))
chk("    an organism not on the included line is refused", grepl("not on the 'Included organisms' line", rc(function() ho_require_frozen_state("bsub", rp))))
f <- file.path(rp, "analysis/heldout/ho_pool.R"); orig <- readLines(f); writeLines(c(orig, "# edit"), f); chk("    a code file edited but not committed: refused (not clean)", grepl("not clean in git", rc(function() ho_check_manifest(rp))))
ho_git_in(rp, "commit", "-q", "-a", "-m", "edit code"); chk("    the edit committed but the manifest not regenerated: refused (differs from the manifest)", grepl("differ from the manifest: analysis/heldout/ho_pool.R", rc(function() ho_check_manifest(rp))))
writeLines(orig, f); ho_git_in(rp, "commit", "-q", "-a", "-m", "restore"); chk("    the file restored: allowed again", rc(function() ho_check_manifest(rp)) == "")
writeLines("new", file.path(rp, "analysis/heldout/ho_new.R")); ho_git_in(rp, "add", "-A"); ho_git_in(rp, "commit", "-q", "-m", "new file"); chk("    a tracked code file not in the manifest: refused", grepl("not in the manifest: analysis/heldout/ho_new.R", rc(function() ho_check_manifest(rp))))
ho_git_in(rp, "rm", "-q", "-f", "analysis/heldout/ho_new.R"); ho_git_in(rp, "commit", "-q", "-m", "remove"); writeLines("edited data", file.path(rp, "data/heldout/made_up_a.txt")); chk("    a data file that differs: refused", grepl("differ from the manifest: data/heldout/made_up_a.txt", rc(function() ho_check_manifest(rp))))
writeLines("a", file.path(rp, "data/heldout/made_up_a.txt")); unlink(file.path(rp, "data/heldout/made_up_b.txt")); chk("    a data file that is missing: refused", grepl("missing: data/heldout/made_up_b.txt", rc(function() ho_check_manifest(rp)))); writeLines("b", file.path(rp, "data/heldout/made_up_b.txt"))
chk("    data files restored: allowed", rc(function() ho_check_manifest(rp)) == "")
mf <- file.path(rp, HO$manifest_file); mm <- readLines(mf); writeLines(c(mm, "data\tdata/heldout/made_up_c.txt\t00"), mf); chk("    a manifest edited after its commit: refused", grepl("not committed", rc(function() ho_check_manifest(rp)))); ho_git_in(rp, "checkout", "-q", "--", HO$manifest_file)
pk0 <- ho_pkg_dir(); pk1 <- file.path(base, "clr_copy"); dir.create(pk1); invisible(file.copy(list.files(pk0, full.names = TRUE), pk1, recursive = TRUE)); tm <- ho_manifest_build(c("data/heldout/made_up_a.txt", "data/heldout/made_up_b.txt"), rp, pkg_dir = pk1)
ho_manifest_write(tm, mf); ho_git_in(rp, "commit", "-q", "-a", "-m", "manifest for the copy"); chk("    the installed package (copy) matches its own manifest", rc(function() ho_check_manifest(rp, pkg_dir = pk1)) == "")
so <- list.files(file.path(pk1, "libs"), full.names = TRUE)[1]; cat("x", file = so, append = TRUE); chk("    a changed shared library of the installed package: refused", grepl("differ from the manifest: installed:clr/libs/", rc(function() ho_check_manifest(rp, pkg_dir = pk1))))
rdb <- list.files(file.path(pk1, "R"), pattern = "rdb$", full.names = TRUE)[1]; so_txt <- readBin(so, "raw", file.size(so)); writeBin(so_txt[-length(so_txt)], so); cat("x", file = rdb, append = TRUE); chk("    a changed R database file of the installed package: refused", grepl("installed:clr/R/", rc(function() ho_check_manifest(rp, pkg_dir = pk1))))
chk("    ho_files_hash stops on a missing file", grepl("missing file", rc(function() ho_files_hash("data/nope.txt", rp))))
## ---- 11. scoring entry point: settings cannot be overridden, organism must be included, finished organisms cannot be scored again ----------------------------------------------------------
rq <- ho_make_repo(file.path(base, "r2"), c("mtb", "paer")); sh <- function(a) ho_sh(rq, paste("Rscript analysis/heldout/ho_score.R", a))
for (o in c("--boot 5", "--halves 2", "--seed 1", "--steps 3", "--partners 5", "--config x.R")) chk(sprintf("11. ho_score.R --org mtb %s: refused before anything is loaded", o), refused(sh(paste("--org mtb", o)), "cannot be set for a held-out organism"))
chk("    an organism not on the included line (athal) is refused", refused(sh("--org athal"), "not on the 'Included organisms' line"))
r <- sh("--org mtb"); chk("    an included organism passes every check and fails only at the first data file (absent from this made-up repository)", !any(grepl("REFUSED", r)) && any(grepl("cannot open|No such file|missing file", r)))
dir.create(file.path(rq, "results/heldout/scores/mtb"), recursive = TRUE); writeLines("x", file.path(rq, "results/heldout/scores/mtb/DONE")); chk("    DONE present: a finished organism cannot be scored again", refused(sh("--org mtb"), "cannot be scored again"))
chk("    frozen settings are checked inside ho_score_org too (boot 5 for an object named mtb)", grepl("differ from the frozen values", rc(function() ho_check_frozen_settings(5L, 20L, HO$seed))))
cat(sprintf("TEST (frozen state) %s\n", if (ok) "PASSED" else "FAILED")); if (!ok) quit(status = 1)
