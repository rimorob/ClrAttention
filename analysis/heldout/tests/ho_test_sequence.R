#!/usr/bin/env Rscript
# Test (second review of 1 January 2027): the whole real sequence on made-up data under the four real organism names, in a throw-away repository. Nothing real is read and nothing is written in the
# real repository. The real scripts run as they would at the second freeze: names-only step, counts, manifest, scoring (boot 1000, half-samples 20, the frozen settings), the averaged runs, the final
# reading. Only the LOADERS of M. tuberculosis, P. aeruginosa and Arabidopsis are replaced (in the throw-away copy, committed before the freeze) by a reader of a made-up table, so that their data files
# can be empty stand-ins; the B. subtilis loader, its config, the names-only step and the counts script are the real ones on made-up files in the real formats.
# Cases: a run killed and resumed after an unrelated commit; unrelated commits between organisms; the final reading across different commits; the averaged run missing, listed, completed; a partial
# "Not completed" commit; a scoring-code change that blocks a resume and the reading; a repaired reading script (allowed only with the run-log line).
#   nice -n 19 Rscript analysis/heldout/tests/ho_test_sequence.R        (about 20 to 30 minutes)
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R"); source("analysis/heldout/tests/ho_synth.R"); source("analysis/heldout/tests/ho_repo.R")
ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-125s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
has <- function(r, pat) any(grepl(pat, r)); failed <- function(r) !is.null(attr(r, "status"))
rp <- normalizePath(file.path(tempdir(), "seq"), mustWork = FALSE); t00 <- Sys.time()
cat("set-up: throw-away repository with the code, the plan and made-up data under the four names\n")
rp <- ho_make_repo(rp, "mtb", data = c("data/placeholder.txt" = "x\n"), freeze = FALSE, manifest = FALSE)
## replace the three loaders by a reader of a made-up table (in the copy; committed with the code)
stub <- c("", "## made-up stand-ins (test repository only)",
  "ho_data_files_real <- ho_data_files; ho_load_real <- ho_load",
  "ho_data_files <- function(org, part = c('all', 'truth', 'expr'), ...) { p <- match.arg(part); f <- ho_data_files_real(org, p, ...); if (org != 'bsub' && p != 'truth') c(f, file.path('data/heldout', paste0(org, '_madeup.rds'))) else f }",
  "ho_load <- function(org, expr_args = list(), raw_args = list()) { if (org == 'bsub') return(ho_load_real(org, expr_args, raw_args)); ho_require_frozen_state(org)",
  "  f <- file.path('data/heldout', paste0(org, '_madeup.rds')); H <- readRDS(f); H$hashes <- ho_files_hash(ho_data_files(org)); H }")
cat(stub, file = file.path(rp, "analysis/heldout/ho_loaders.R"), sep = "\n", append = TRUE)
git <- function(...) ho_git_in(rp, ...); sh <- function(cmd) ho_sh(rp, cmd); head_sha <- function() trimws(sh("git rev-parse --short HEAD")[1])
commit <- function(msg) { git("add", "-A", "-f", "docs"); git("add", "-A", "analysis"); git("commit", "-q", "-m", msg) }
unrelated <- function(tag) { cat(sprintf("note %s\n", tag), file = file.path(rp, "docs/STATUS.md"), append = TRUE); commit(paste("status update", tag)) }
git("add", "-A", "analysis"); git("commit", "-q", "-m", "stand-in loaders for the test")
mk <- function(path, txt = "made-up\n") { f <- file.path(rp, path); dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); writeLines(sub("\n$", "", txt), f) }
for (o in c("mtb", "paer", "athal")) for (f in ho_data_files(o)) if (!grepl("_madeup.rds$", f) && !grepl("narrowPeak$", f)) mk(f, paste("made-up", basename(f), "\n"))
## paer: the loader listing needs peak files in both series directories
for (d in c("paer_GSE241603", "paer_GSE271817")) for (i in 1:3) mk(sprintf("data/heldout/%s/x/peak%d.narrowPeak", d, i), sprintf("made-up peak %s %d\n", d, i))
H0 <- list(mtb = ho_synthetic("mtb", 11L, G = 150L, n = 60L, n_reg = 30L, strength = 0.8, two_truths = TRUE), paer = ho_synthetic("paer", 12L, G = 150L, n = 60L, n_reg = 30L, strength = 0.5),
           athal = ho_synthetic("athal", 13L, G = 150L, n = 60L, n_reg = 30L, strength = 0.65, with_operon = FALSE))
H0$paer$profiles$condition <- NA_character_; H0$athal$profiles$condition <- NA_character_   # only M. tuberculosis and B. subtilis have a condition record
for (o in names(H0)) saveRDS(H0[[o]], file.path(rp, "data/heldout", paste0(o, "_madeup.rds")))
## B. subtilis: made-up files in the real formats, the real config, names-only step and counts
set.seed(21); G <- 300L; genes <- sprintf("BSU%04d", seq_len(G)); tfs <- genes[1:40]; sg <- genes[41:43]; rn <- genes[44:46]
lk <- function(regs, type, n) do.call(rbind, lapply(regs, function(r) data.frame(regulator = r, gene = sample(setdiff(genes, r), n), kind = type, stringsAsFactors = FALSE)))
L <- rbind(lk(tfs, "protein", 10), lk(sg, "sigma", 20), lk(rn, "RNA", 4)); L$refs <- "P1"; L$refs[sample(nrow(L), 100)] <- "NIC"
dd <- file.path(rp, "data/heldout/bsub"); dir.create(dd, recursive = TRUE); tsv <- function(x, f) utils::write.table(x, file.path(dd, f), sep = "\t", quote = FALSE, row.names = FALSE)
tsv(L, "reg.tsv"); tsv(data.frame(gene = genes[1:150], op = rep(sprintf("op%03d", 1:50), each = 3)), "op.tsv")
nb <- 16L; fac <- matrix(rnorm(4 * nb), 4, nb); Xb <- matrix(rnorm(G * nb), G, nb) + matrix(runif(G * 4, 0, 0.8), G, 4) %*% fac; Xb[G, ] <- 2; dimnames(Xb) <- list(genes, sprintf("arr%02d", seq_len(nb)))
tsv(data.frame(gene = genes, Xb, check.names = FALSE), "expr.tsv"); tsv(data.frame(array = colnames(Xb), cond = rep(sprintf("c%d", 1:8), each = 2)), "cond.tsv")
cfg <- 'list(raw_args = list(regulation_file = "data/heldout/bsub/reg.tsv", cols = c(regulator = "regulator", target = "gene", type = "kind", source = "refs"), sep = "\\t", quote = "", comment = "", tf_types = "protein", sigma_types = "sigma", rna_types = "RNA", source_sep = ";", nicolas_ids = "NIC", operon_file = "data/heldout/bsub/op.tsv", operon_cols = c(gene = "gene", operon = "op"), operon_sep = "\\t"),
  expr_args = list(file = "data/heldout/bsub/expr.tsv", sep = "\\t", id_col = "gene", orient = "genes_by_arrays", transform = "none", conditions_file = "data/heldout/bsub/cond.tsv", conditions_cols = c(array = "array", condition = "cond"), quote = "", comment = ""))'
dir.create(file.path(rp, "docs/plans"), recursive = TRUE, showWarnings = FALSE); writeLines("First freeze (made-up)", file.path(rp, HO$freeze1_file)); writeLines(c("# run log (made-up)", "B. subtilis released: 2027-01-15"), file.path(rp, HO$run_log))
writeLines(cfg, file.path(rp, HO$bsub_config)); commit("first freeze, release line, config")
R <- function(cmd) sh(paste("OPENBLAS_NUM_THREADS=2 nice -n 19 Rscript", cmd))
r <- R("analysis/heldout/ho_bsub_names.R"); chk("B. subtilis names-only step (release line and config committed)", !failed(r) && file.exists(file.path(rp, "results/heldout/bsub_names/meta.csv")))
r <- R("analysis/heldout/ho_bsub_counts.R"); chk("B. subtilis counts (built through the scoring function)", !failed(r) && file.exists(file.path(rp, "results/heldout/bsub_counts/counts.csv")))
writeLines("Second freeze (made-up)\nIncluded organisms: mtb, paer, athal, bsub", file.path(rp, HO$freeze_file))
r <- R("analysis/heldout/ho_manifest.R"); chk("manifest built by ho_manifest.R (plan file among the code rows)", !failed(r) && has(utils::read.delim(file.path(rp, HO$manifest_file))$path, "^docs/plans/heldout_plan_DRAFT.md$"))
commit("second freeze and manifest"); t_set <- Sys.time()
## scoring helpers
scorer <- function(org, variant = "none") sprintf("analysis/heldout/ho_score.R --org %s --threads 2 --cores 1 --expr_variant %s", org, variant)
score <- function(org, variant = "none") R(scorer(org, variant))
dirs <- function(org, variant = "none") file.path(rp, "results/heldout/scores", paste0(org, if (variant == "averaged") "_averaged" else ""))
done_ <- function(org, variant = "none") file.exists(file.path(dirs(org, variant), "DONE"))
bg <- function(org, variant = "none") system2("bash", c("-c", shQuote(sprintf("cd %s && OPENBLAS_NUM_THREADS=2 nice -n 19 Rscript %s > /dev/null 2>&1", shQuote(rp), scorer(org, variant)))), wait = FALSE, stdout = FALSE, stderr = FALSE)
kill_after <- function(org, variant, half) { ck <- file.path(dirs(org, variant), "checkpoints"); pat <- shQuote(sprintf("[h]o_score.R --args --org %s ", org)); bg(org, variant)
  for (i in 1:60000) { Sys.sleep(0.05); if (length(list.files(ck, pattern = sprintf("^half_%03d_", half)))) { system2("pkill", c("-9", "-f", pat), stdout = FALSE, stderr = FALSE); break }; if (done_(org, variant)) return(FALSE) }
  for (i in 1:100) { if (system2("pgrep", c("-f", pat), stdout = FALSE, stderr = FALSE) != 0L) return(TRUE); Sys.sleep(0.1) }; stop("could not kill the scoring process") }
info <- function(org, variant = "none") utils::read.csv(file.path(dirs(org, variant), "run_info.csv"))
cat("1/2. a killed run resumes after an unrelated commit (M. tuberculosis)\n")
k <- kill_after("mtb", "none", 4L); chk("mtb: killed (signal 9) in the middle: checkpoints, no DONE", k && !done_("mtb") && length(list.files(file.path(dirs("mtb"), "checkpoints"))) >= 3L)
c_kill <- head_sha(); unrelated("one"); chk("an unrelated commit was made (HEAD moved)", head_sha() != c_kill)
r <- score("mtb"); chk("mtb: resumed from the checkpoints at the later commit and completed", !failed(r) && done_("mtb") && has(readLines(file.path(dirs("mtb"), "run.log")), "resuming from") && info("mtb")$commit != c_kill)
cat("1. unrelated commits between organisms\n")
unrelated("two"); r <- score("paer"); chk("paer scored after another unrelated commit", !failed(r) && done_("paer"))
unrelated("three"); r <- score("athal"); chk("athal scored after another unrelated commit", !failed(r) && done_("athal"))
unrelated("four"); r <- score("bsub"); if (failed(r)) cat(utils::tail(r, 6), sep = "\n"); chk("bsub scored (names-only step, counts and config checked) after another unrelated commit", !failed(r) && done_("bsub"))
unrelated("five"); r <- score("mtb", "averaged"); chk("mtb averaged run completed (run_info records expr_variant averaged)", !failed(r) && done_("mtb", "averaged") && info("mtb", "averaged")$expr_variant == "averaged" && info("mtb")$expr_variant == "none")
cm <- vapply(c("mtb", "paer", "athal", "bsub"), function(o) as.character(info(o)$commit), ""); chk("the four organisms were scored at four different commits", length(unique(cm)) == 4L)
cat("7. an organism with a condition record and no complete averaged run\n")
k <- kill_after("bsub", "averaged", 4L); chk("bsub averaged: killed in the middle", k && !done_("bsub", "averaged"))
fin <- function(tag) R(sprintf("analysis/heldout/ho_final.R --plot 0 --out results/heldout/final_%s", tag))
r <- fin("a"); chk("final stops: bsub has a condition record but no complete averaged run, and none is listed; nothing written", failed(r) && has(r, "bsub") && has(r, "[Aa]veraged run") && !dir.exists(file.path(rp, "results/heldout/final_a")))
writeLines(c(readLines(file.path(rp, HO$run_log)), "Averaged run not completed: bsub, made-up reason for the test"), file.path(rp, HO$run_log)); commit("run log: averaged run not completed")
r <- fin("b"); chk("with the committed line 'Averaged run not completed: bsub, reason' the reading runs, and says the averaged run was not done", !failed(r) && has(r, "RESULT|Unit width") && has(r, "made-up reason"))
writeLines(readLines(file.path(rp, HO$run_log))[1:2], file.path(rp, HO$run_log)); commit("run log: line removed")
cat("2. a scoring-code change blocks the resume and the reading; reverting it allows both\n")
lib <- file.path(rp, "analysis/heldout/ho_lib.R"); lib0 <- readLines(lib); writeLines(c(lib0, "# scoring code edited (test)"), lib); commit("scoring code edited")
r <- score("bsub", "averaged"); chk("resume after a scoring-code commit without a new manifest: refused (manifest differs)", failed(r) && has(r, "REFUSED") && !done_("bsub", "averaged"))
r <- R("analysis/heldout/ho_manifest.R"); commit("manifest regenerated")
r <- score("bsub", "averaged"); chk("resume after the scoring code and manifest changed together: refused (different fingerprint), checkpoints kept", failed(r) && has(r, "different run|different fingerprint") && length(list.files(file.path(dirs("bsub", "averaged"), "checkpoints"))) >= 3L)
r <- fin("c"); chk("final: organisms scored under another scoring hash are refused", failed(r) && has(r, "scoring hash"))
writeLines(lib0, lib); commit("scoring code reverted"); r <- R("analysis/heldout/ho_manifest.R"); commit("manifest regenerated again")
unrelated("six"); r <- score("bsub", "averaged"); chk("after the revert, and yet another unrelated commit, the same run resumes and completes", !failed(r) && done_("bsub", "averaged") && has(readLines(file.path(dirs("bsub", "averaged"), "run.log")), "resuming from"))
cat("1. the final reading across different commits\n")
r <- fin("d"); if (failed(r)) cat(utils::tail(r, 8), sep = "\n"); chk("reading runs although the organisms were scored at different commits", !failed(r) && has(r, "RESULT|Unit width"))
chk("every organism's recorded commit is printed", all(vapply(cm, function(x) has(r, substr(x, 1, 7)), NA)))
chk("averaged sensitivity section present for both organisms with a condition record", sum(grepl("averaged", r, ignore.case = TRUE)) >= 2L && !has(r, "NOT RUN"))
cat("partial 'Not completed' commit\n")
for (o in c("athal", "paer")) file.rename(file.path(dirs(o), "DONE"), file.path(dirs(o), "DONE.off"))
r <- fin("e"); chk("two incomplete organisms and no log line: stops naming both", failed(r) && has(r, "athal") && has(r, "paer"))
writeLines(c(readLines(file.path(rp, HO$run_log)), "Not completed: athal, made-up reason"), file.path(rp, HO$run_log)); commit("run log: athal not completed")
r <- fin("f"); chk("a commit naming only athal: the reading stops and names paer (not athal)", failed(r) && has(r, "REFUSED") && has(r, "paer") && !has(r, "paer.*athal|athal \\(DONE"))
writeLines(c(readLines(file.path(rp, HO$run_log)), "Not completed: paer, made-up reason"), file.path(rp, HO$run_log)); commit("run log: paer not completed")
r <- fin("g"); chk("both named: the reading runs with two organisms (estimates only) and gives the reasons", !failed(r) && has(r, "made-up reason") && has(r, "Two organisms"))
for (o in c("athal", "paer")) file.rename(file.path(dirs(o), "DONE.off"), file.path(dirs(o), "DONE")); writeLines(readLines(file.path(rp, HO$run_log))[1:2], file.path(rp, HO$run_log)); commit("run log: reset")
cat("4. a repaired reading script\n")
fl <- file.path(rp, "analysis/heldout/ho_final.R"); fl0 <- readLines(fl); writeLines(c(fl0, "# repaired after scoring (test)"), fl); commit("reading script repaired"); r <- R("analysis/heldout/ho_manifest.R"); commit("manifest with the repaired reading script")
r <- fin("h"); chk("reading code changed, no 'Reading code changed' line: stops", failed(r) && has(r, "Reading code changed"))
writeLines(c(readLines(file.path(rp, HO$run_log)), "Reading code changed: repaired a table heading (made-up reason)"), file.path(rp, HO$run_log)); commit("run log: reading code changed")
r <- fin("i"); chk("with the committed line the reading runs and prints the reason", !failed(r) && has(r, "repaired a table heading"))
chk("scoring is unchanged by a reading-code repair: all four organisms and the averaged runs still accepted (scoring hash equal)", !has(r, "scoring hash differs"))
cat(sprintf("TEST (whole sequence on made-up data, four organisms) %s  (%.0f min)\n", if (ok) "PASSED" else "FAILED", as.numeric(difftime(Sys.time(), t00, units = "mins")))); if (!ok) quit(status = 1)
