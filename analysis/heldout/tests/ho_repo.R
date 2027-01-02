# Helpers for the tests: a throw-away git repository that holds a copy of the code, a made-up freeze, run log and manifest, so that the frozen-state checks run as they would at the second freeze
# without creating any freeze file in the real repository. Nothing here touches a held-out organism's files or scores.
ho_sh <- function(dir, cmd) suppressWarnings(system2("bash", c("-c", shQuote(paste0("cd ", shQuote(dir), " && ", cmd))), stdout = TRUE, stderr = TRUE))
ho_git_in <- function(rp, ...) system2("git", c("-C", shQuote(rp), shQuote(c(...))), stdout = FALSE, stderr = FALSE)
# included: the organisms on the freeze line; data: named character vector of made-up data files (path = content); returns the repository path
ho_make_repo <- function(rp, included = c("mtb", "paer"), data = c("data/heldout/made_up_a.txt" = "a\n", "data/heldout/made_up_b.txt" = "b\n"), freeze = TRUE, manifest = TRUE, run_log = NULL, extra_code = NULL) {
  unlink(rp, recursive = TRUE); dir.create(rp, recursive = TRUE); cp <- function(from, to = from) { dir.create(dirname(file.path(rp, to)), recursive = TRUE, showWarnings = FALSE); file.copy(from, file.path(rp, to), recursive = TRUE) }
  for (f in system2("git", c("ls-files", "R", "src", "DESCRIPTION", "NAMESPACE", "analysis/battery_power/bpw_sim.R", "analysis/heldout_power/scree_plot.R"), stdout = TRUE)) if (!grepl("\\.(o|so)$", f)) cp(f)
  for (f in list.files("analysis/heldout", recursive = TRUE)) if (!grepl("__pycache__|\\.(o|so)$", f)) cp(file.path("analysis/heldout", f)); cp("docs/plans/heldout_plan_DRAFT.md"); cp("results/heldout_power/scree_spent_inputs.csv")
  for (p in names(data)) { dir.create(dirname(file.path(rp, p)), recursive = TRUE, showWarnings = FALSE); writeLines(sub("\n$", "", data[[p]]), file.path(rp, p)) }
  writeLines("data\nresults", file.path(rp, ".gitignore"))
  ho_git_in(rp, "init", "-q"); ho_git_in(rp, "config", "user.email", "t@example.org"); ho_git_in(rp, "config", "user.name", "t"); ho_git_in(rp, "add", "-A"); ho_git_in(rp, "commit", "-q", "-m", "code")
  dir.create(file.path(rp, "docs/plans"), recursive = TRUE, showWarnings = FALSE)
  if (freeze) writeLines(c("Second freeze (made-up)", paste0("Included organisms: ", paste(included, collapse = ", "))), file.path(rp, "docs/plans/heldout_freeze_2.md"))
  if (!is.null(run_log)) writeLines(run_log, file.path(rp, "docs/plans/heldout_run_log.md"))
  if (manifest) { out <- ho_sh(rp, paste("Rscript -e", shQuote(sprintf("source('analysis/heldout/ho_lib.R'); m <- ho_manifest_build(c(%s)); ho_manifest_write(m, HO$manifest_file)", paste(sprintf("'%s'", names(data)), collapse = ",")))))
    if (!file.exists(file.path(rp, "docs/plans/heldout_manifest.tsv"))) stop("manifest not written: ", paste(utils::tail(out, 5), collapse = " | ")) }
  ho_git_in(rp, "add", "-A", "-f", "docs"); ho_git_in(rp, "commit", "-q", "-m", "second freeze"); rp }
