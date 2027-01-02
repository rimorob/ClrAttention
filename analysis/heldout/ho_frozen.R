# Frozen state of the held-out test (docs/plans/heldout_plan_DRAFT.md section 9): one function, ho_require_frozen_state(), used by ho_score.R, ho_score_org() and ho_final.R.
# Scoring and the final reading stop unless (1) the second freeze file is committed, (2) the manifest of file hashes docs/plans/heldout_manifest.tsv is committed and
# every data file, script and the installed package named in it is present and unchanged, (3) the code paths are clean in git, and (4) the organism is on the freeze's
# line "Included organisms: a, b". Sourced by ho_lib.R (HO, HO_ORGS, ho_sha256 are defined there). Every function takes root = "." so that the tests can use a throw-away repository.
HO$manifest_file <- "docs/plans/heldout_manifest.tsv"; HO$run_log <- "docs/plans/heldout_run_log.md"; HO$freeze1_file <- "docs/plans/heldout_freeze_1.md"
HO$bsub_config <- "docs/plans/heldout_bsub_config.R"; HO$plan_file <- "docs/plans/heldout_plan_DRAFT.md"
HO$code_paths <- c("R", "src", "analysis/heldout", "analysis/battery_power/bpw_sim.R", "analysis/heldout_power/scree_plot.R", "DESCRIPTION", "NAMESPACE", HO$plan_file)   # the plan file is part of the frozen state
# code that only READS the scores (repairable after scoring, with a committed run-log line): everything else in the manifest is the "scoring" part
HO$reading_code <- c("analysis/heldout/ho_final.R", "analysis/heldout/ho_pool.R", "analysis/heldout_power/scree_plot.R", "analysis/battery_power/bpw_sim.R"); HO$reading_prefix <- "analysis/heldout/tests/"

ho_sha256_str <- function(s) { f <- tempfile(); on.exit(unlink(f)); writeBin(charToRaw(paste(s, collapse = "\n")), f); ho_sha256(f) }
ho_git <- function(root, ...) suppressWarnings(system2("git", c("-C", shQuote(root), ...), stdout = TRUE, stderr = TRUE))
ho_git_ok <- function(root, ...) suppressWarnings(system2("git", c("-C", shQuote(root), ...), stdout = FALSE, stderr = FALSE)) == 0L
ho_git_head <- function(root = ".") { h <- tryCatch(ho_git(root, "rev-parse", "HEAD"), error = function(e) character(0)); if (length(h) == 1L && grepl("^[0-9a-f]{40}$", h)) h else NA_character_ }

## a file that must be committed and unmodified since its last commit; returns the last commit that touched it
ho_committed <- function(file, root = ".", what = file) {
  f <- file.path(root, file)
  if (!file.exists(f)) stop("REFUSED: ", what, " does not exist (", file, ").", call. = FALSE)
  tracked <- ho_git_ok(root, "ls-files", "--error-unmatch", shQuote(file)); last <- if (tracked) ho_git(root, "log", "-1", "--format=%H", "--", shQuote(file)) else character(0)
  dirty <- !ho_git_ok(root, "diff", "--quiet", "HEAD", "--", shQuote(file))
  if (!tracked || !length(last) || !nzchar(last[1]) || dirty)
    stop("REFUSED: ", file, " exists but is not committed (tracked: ", tracked, ", modified since the last commit: ", dirty, ").", call. = FALSE)
  invisible(last[1]) }
ho_require_freeze <- function(root = ".", file = HO$freeze_file) {
  f <- file.path(root, file)
  if (!file.exists(f)) stop("REFUSED: ", file, " does not exist. The four held-out organisms are scored only after the second freeze (plan section 9, step 5) is committed.", call. = FALSE)
  ho_committed(file, root) }

## the organisms on the freeze's single line "Included organisms: a, b"; stops on a missing or repeated line, an unknown or duplicated name
ho_included <- function(root = ".", file = HO$freeze_file) {
  l <- grep("^Included organisms:", readLines(file.path(root, file), warn = FALSE), value = TRUE)
  if (length(l) != 1L) stop("REFUSED: ", file, " must have exactly one line 'Included organisms: a, b' (found ", length(l), ").", call. = FALSE)
  o <- trimws(strsplit(sub("^Included organisms:", "", l), ",")[[1]])
  if (!length(o) || any(!nzchar(o))) stop("REFUSED: empty organism name on the 'Included organisms' line.", call. = FALSE)
  if (anyDuplicated(o)) stop("REFUSED: duplicated organism on the 'Included organisms' line: ", paste(unique(o[duplicated(o)]), collapse = ", "), call. = FALSE)
  if (any(!o %in% HO_ORGS)) stop("REFUSED: unknown organism on the 'Included organisms' line: ", paste(setdiff(o, HO_ORGS), collapse = ", "), " (known: ", paste(HO_ORGS, collapse = ", "), ").", call. = FALSE)
  o }

## ---- the manifest -------------------------------------------------------------------------------------------------------------------------------------------
ho_pkg_dir <- function(pkg = "clr") system.file(package = pkg)
ho_pkg_files <- function(pkg_dir = ho_pkg_dir()) {   # R database files and shared library of the installed package
  if (!nzchar(pkg_dir)) stop("package clr is not installed", call. = FALSE)
  f <- c(list.files(file.path(pkg_dir, "R"), full.names = TRUE), list.files(file.path(pkg_dir, "libs"), recursive = TRUE, full.names = TRUE), file.path(pkg_dir, c("DESCRIPTION", "NAMESPACE")))
  f <- f[file.exists(f) & !dir.exists(f)]; if (!any(grepl("\\.rdb$", f)) || !any(grepl("\\.so$|\\.dll$|\\.dylib$", f))) stop("installed clr: no R database or shared library found under ", pkg_dir, call. = FALSE)
  stats::setNames(f, paste0("installed:clr/", substring(f, nchar(pkg_dir) + 2L))) }
# tracked files of the code paths (git ls-files), without caches
ho_code_files <- function(root = ".", code_paths = HO$code_paths) {
  f <- ho_git(root, "ls-files", "--", shQuote(code_paths)); if (!is.null(attr(f, "status")) && attr(f, "status") != 0L) stop("git ls-files failed in ", root, call. = FALSE)
  f <- f[nzchar(f) & !grepl("(^|/)__pycache__/|\\.(o|so|pyc)$", f)]; sort(unique(f)) }
ho_code_dirty <- function(root = ".", code_paths = HO$code_paths) {
  s <- ho_git(root, "status", "--porcelain", "--untracked-files=all", "--", shQuote(code_paths)); s <- s[nzchar(s)]; s[!grepl("__pycache__/|\\.(o|so|pyc)$", s)] }
ho_files_hash <- function(files, root = ".") {   # stops on a missing file
  p <- ifelse(startsWith(files, "/"), files, file.path(root, files)); miss <- files[!file.exists(p)]; if (length(miss)) stop("missing file(s): ", paste(miss, collapse = ", "), call. = FALSE)
  data.frame(file = files, bytes = file.size(p), sha256 = vapply(p, ho_sha256, ""), row.names = NULL) }
# data_files: relative paths of every data file read (see ho_data_files in ho_loaders.R). Returns data.frame(kind, path, sha256)
ho_manifest_build <- function(data_files, root = ".", code_paths = HO$code_paths, pkg_dir = ho_pkg_dir()) {
  d <- ho_files_hash(sort(unique(data_files)), root); cf <- ho_code_files(root, code_paths); if (!length(cf)) stop("no tracked code file under ", paste(code_paths, collapse = ", "), call. = FALSE)
  c1 <- ho_files_hash(cf, root); pk <- ho_pkg_files(pkg_dir); c2 <- data.frame(file = names(pk), sha256 = vapply(pk, ho_sha256, ""), row.names = NULL)
  rbind(data.frame(kind = "data", path = d$file, sha256 = d$sha256), data.frame(kind = "code", path = c1$file, sha256 = c1$sha256), data.frame(kind = "code", path = c2$file, sha256 = c2$sha256)) }
# hash of the manifest rows that matter for scoring: all rows except the code that only reads the scores
ho_scoring_sha <- function(m) { k <- !(m$path %in% HO$reading_code | startsWith(m$path, HO$reading_prefix)); m <- m[k, , drop = FALSE]; m <- m[order(m$path), ]; ho_sha256_str(paste(m$kind, m$path, m$sha256, sep = "\t")) }
ho_manifest_write <- function(m, file) { tmp <- paste0(file, ".tmp"); utils::write.table(m, tmp, sep = "\t", quote = FALSE, row.names = FALSE); file.rename(tmp, file) }
# Compares the committed manifest with the files now on disk. Reports file names only.
ho_check_manifest <- function(root = ".", manifest = HO$manifest_file, code_paths = HO$code_paths, pkg_dir = ho_pkg_dir()) {
  ho_committed(manifest, root, "the manifest of file hashes (plan section 9, step 6)")
  m <- utils::read.delim(file.path(root, manifest), stringsAsFactors = FALSE, quote = ""); if (!identical(names(m), c("kind", "path", "sha256")) || !all(m$kind %in% c("data", "code")) || !nrow(m)) stop("REFUSED: ", manifest, " must have the columns kind, path, sha256 (kind = data or code).", call. = FALSE)
  if (anyDuplicated(m$path)) stop("REFUSED: duplicated path in ", manifest, call. = FALSE)
  dirty <- ho_code_dirty(root, code_paths); if (length(dirty)) stop("REFUSED: code paths are not clean in git: ", paste(utils::head(sub("^.{3}", "", dirty), 10), collapse = ", "), call. = FALSE)
  pk <- ho_pkg_files(pkg_dir); loc <- function(p) ifelse(startsWith(p, "installed:clr/"), pk[p], file.path(root, p)); lp <- unname(loc(m$path)); lp[is.na(lp)] <- ""
  miss <- !nzchar(lp) | !file.exists(lp); if (any(miss)) stop("REFUSED: file(s) in the manifest are missing: ", paste(utils::head(m$path[miss], 10), collapse = ", "), call. = FALSE)
  now <- vapply(lp, ho_sha256, ""); bad <- now != m$sha256; if (any(bad)) stop("REFUSED: file(s) differ from the manifest: ", paste(utils::head(m$path[bad], 10), collapse = ", "), call. = FALSE)
  cf <- ho_code_files(root, code_paths); extra <- setdiff(cf, m$path[m$kind == "code"]); if (length(extra)) stop("REFUSED: tracked code file(s) not in the manifest: ", paste(utils::head(extra, 10), collapse = ", "), call. = FALSE)
  gone <- setdiff(m$path[m$kind == "code" & !startsWith(m$path, "installed:")], cf); if (length(gone)) stop("REFUSED: manifest lists code file(s) that are not tracked: ", paste(utils::head(gone, 10), collapse = ", "), call. = FALSE)
  installed_gone <- setdiff(names(pk), m$path); if (length(installed_gone)) stop("REFUSED: installed clr file(s) not in the manifest: ", paste(utils::head(installed_gone, 10), collapse = ", "), call. = FALSE)
  list(commit = ho_git_head(root), manifest_sha256 = ho_sha256(file.path(root, manifest)), scoring_sha256 = ho_scoring_sha(m), n_data = sum(m$kind == "data"), n_code = sum(m$kind == "code")) }

## the one check: second freeze, manifest, clean code, organism on the included line. org = NULL: no organism (final reading).
ho_require_frozen_state <- function(org = NULL, root = ".", ...) {
  ho_require_freeze(root); inc <- ho_included(root)
  if (!is.null(org) && !org %in% inc) stop("REFUSED: '", org, "' is not on the 'Included organisms' line of ", HO$freeze_file, " (", paste(inc, collapse = ", "), ").", call. = FALSE)
  c(list(included = inc), ho_check_manifest(root, ...)) }
# settings that cannot be overridden for the held-out organisms
ho_frozen_settings <- list(seed = 20270101L, boot = 1000L, halves = 20L, steps = 9L, partners = 10, cap = 50L, jaccard = 0.25)
ho_check_frozen_settings <- function(boot, halves, seed) {
  cur <- list(seed = seed, boot = boot, halves = halves, steps = HO$steps, partners = HO$partners, cap = HO$cap, jaccard = HO$jaccard)
  bad <- names(ho_frozen_settings)[!mapply(function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b))), ho_frozen_settings, cur[names(ho_frozen_settings)])]
  if (length(bad)) stop("REFUSED: setting(s) differ from the frozen values for a held-out organism: ", paste(bad, collapse = ", "), call. = FALSE) }

## B. subtilis: first freeze committed and a committed line "B. subtilis released: YYYY-MM-DD" in it or in the run log
ho_bsub_release_check <- function(root = ".") {
  ho_committed(HO$freeze1_file, root, "the first freeze"); ok <- function(f) file.exists(file.path(root, f)) && any(grepl("^B\\. subtilis released: [0-9]{4}-[0-9]{2}-[0-9]{2}\\s*$", readLines(file.path(root, f), warn = FALSE)))
  in1 <- ok(HO$freeze1_file); in2 <- FALSE; if (!in1 && file.exists(file.path(root, HO$run_log))) { ho_committed(HO$run_log, root, "the run log"); in2 <- ok(HO$run_log) }
  if (!in1 && !in2) stop("REFUSED: no committed line 'B. subtilis released: YYYY-MM-DD' in ", HO$freeze1_file, " or ", HO$run_log, call. = FALSE)
  invisible(TRUE) }
# fingerprint of a scoring run (checkpoints are resumed only under an identical fingerprint)
ho_code_hash <- function(root = ".", pkg_dir = ho_pkg_dir()) { f <- list.files(file.path(root, "analysis/heldout"), pattern = "\\.(R|cpp)$", full.names = TRUE); ho_sha256_str(c(vapply(f, ho_sha256, ""), vapply(ho_pkg_files(pkg_dir), ho_sha256, ""))) }   # no commit: an unrelated commit must not change it

## lines of the committed run log (plan section 9, step 6); none if the log does not exist. prefix without the colon, e.g. "Not completed".
ho_run_log_entries <- function(prefix, root = ".") {
  if (!file.exists(file.path(root, HO$run_log))) return(character(0))
  ho_committed(HO$run_log, root, "the run log"); l <- grep(paste0("^", prefix, ":"), readLines(file.path(root, HO$run_log), warn = FALSE), value = TRUE); trimws(sub(paste0("^", prefix, ":\\s*"), "", l)) }
ho_run_log_orgs <- function(prefix, root = ".") {   # lines "<prefix>: org, reason"
  x <- ho_run_log_entries(prefix, root); org <- trimws(sub(",.*$", "", x)); reason <- trimws(sub("^[^,]*,", "", x)); reason[!grepl(",", x)] <- ""
  if (any(!nzchar(reason))) stop("REFUSED: a '", prefix, ":' line of ", HO$run_log, " gives no reason (format: '", prefix, ": org, reason').", call. = FALSE)
  data.frame(org = org, reason = reason) }
ho_run_log_not_completed <- function(root = ".") ho_run_log_orgs("Not completed", root)
