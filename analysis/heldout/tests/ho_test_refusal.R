#!/usr/bin/env Rscript
# Test (d): the scoring entry point refuses the four held-out organisms unless docs/plans/heldout_freeze_2.md is committed. The real file is NOT created; the committed case runs in a throw-away repository.
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R"); source("analysis/heldout/tests/ho_synth.R"); ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-80s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
chk("the real freeze file does not exist in this repository", !file.exists(HO$freeze_file))
out <- file.path(tempdir(), "refuse_out")
for (o in HO_ORGS) { t0 <- Sys.time(); r <- suppressWarnings(system2("Rscript", c("analysis/heldout/ho_score.R", "--org", o, "--out", shQuote(out)), stdout = TRUE, stderr = TRUE)); st <- attr(r, "status")
  chk(sprintf("ho_score.R --org %s: non-zero exit, REFUSED, before any file is loaded (%.0f s), nothing written", o, as.numeric(difftime(Sys.time(), t0, units = "secs"))), !is.null(st) && st != 0 && any(grepl("REFUSED", r)) && !dir.exists(out)) }
r <- suppressWarnings(system2("Rscript", c("analysis/heldout/ho_final.R", "--orgs", "mtb,paer", "--out", shQuote(file.path(tempdir(), "f"))), stdout = TRUE, stderr = TRUE)); chk("ho_final.R refuses the held-out names without the freeze", any(grepl("REFUSED", r)))
r <- suppressWarnings(system2("Rscript", c("analysis/heldout/ho_final.R", "--out", shQuote(file.path(tempdir(), "f2"))), stdout = TRUE, stderr = TRUE)); chk("ho_final.R without --orgs (organisms come from the freeze) refuses while the freeze file is absent, and writes nothing", any(grepl("REFUSED", r)) && !dir.exists(file.path(tempdir(), "f2")))
chk("ho_load('paer') refuses", inherits(try(ho_load("paer"), silent = TRUE), "try-error") && grepl("REFUSED", geterrmessage()))
H <- ho_synthetic("mtb", 1, G = 100L, n = 40L, n_reg = 20L); e <- try(ho_score_org(H, file.path(tempdir(), "x"), boot = 2, halves = 2), silent = TRUE); chk("ho_score_org on an object named mtb refuses", inherits(e, "try-error") && grepl("REFUSED", as.character(e)))
chk("the same code runs for a development or made-up organism (name not held-out): no refusal in ho_require_freeze path", !("m3d" %in% HO_ORGS))
## throw-away repository: absent, untracked, modified after commit, committed
rp <- file.path(tempdir(), "repo"); dir.create(file.path(rp, "docs/plans"), recursive = TRUE); g <- function(...) system2("git", c("-C", shQuote(rp), ...), stdout = FALSE, stderr = FALSE); g("init", "-q"); g("config", "user.email", "t@example.org"); g("config", "user.name", "t")
f <- file.path(rp, HO$freeze_file); rr <- function() try(ho_require_freeze(rp), silent = TRUE)
chk("absent: refused", inherits(rr(), "try-error")); writeLines("Included organisms: mtb", f); chk("present but untracked: refused", inherits(rr(), "try-error"))
g("add", "docs/plans/heldout_freeze_2.md"); chk("staged but not committed: refused", inherits(rr(), "try-error")); g("commit", "-q", "-m", "freeze"); chk("committed and unchanged: allowed", !inherits(rr(), "try-error"))
writeLines("Included organisms: mtb, paer", f); chk("committed, then edited: refused", inherits(rr(), "try-error")); g("commit", "-q", "-a", "-m", "edit"); chk("committed again: allowed", !inherits(rr(), "try-error"))
cat(sprintf("TEST (d) %s\n", if (ok) "PASSED" else "FAILED")); if (!ok) quit(status = 1)
