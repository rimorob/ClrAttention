#!/usr/bin/env Rscript
# Loader tests. (1) B. subtilis loader on made-up files: reading, the explicit-argument stops, assembly, half-samples by whole condition, averaging per condition, a tiny scoring run.
# (2) The truth loaders of the three opened organisms reproduce the documented counts (truth files only; no expression file is read in this process).
source("analysis/heldout/ho_lib.R"); source("analysis/heldout/ho_loaders.R"); ok <- TRUE; chk <- function(name, cond) { cat(sprintf("  %-86s %s\n", name, if (isTRUE(cond)) "ok" else "FAILED")); if (!isTRUE(cond)) ok <<- FALSE }
d <- file.path(tempdir(), "loaders"); dir.create(d); set.seed(3); G <- 160; n <- 60; genes <- sprintf("BSU%05d", seq_len(G)); tfs <- genes[1:30]
L <- do.call(rbind, lapply(tfs, function(r) data.frame(regulator = r, gene = sample(setdiff(genes, r), 15), kind = "protein", refs = sample(c("NIC", "P1", "P2"), 15, TRUE)))); L <- rbind(L, data.frame(regulator = "sigA", gene = genes[31:50], kind = "sigma", refs = "P3"))
write.table(L, file.path(d, "reg.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
X <- matrix(rnorm(G * n), G, n, dimnames = list(genes, sprintf("arr%02d", 1:n))); X <- X + matrix(rnorm(8 * n), 8, n)[sample(8, G, TRUE), ] * 0.7; write.table(data.frame(gene = genes, X, check.names = FALSE), file.path(d, "expr.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(array = colnames(X), cond = rep(sprintf("c%02d", 1:20), each = 3)), file.path(d, "cond.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("(1) B. subtilis loader on made-up files\n")
e1 <- try(ho_bsub_raw(file.path(d, "reg.tsv")), silent = TRUE); chk("missing arguments stop with a message naming the argument", inherits(e1, "try-error") && grepl("must be given", as.character(e1)))
e2 <- try(ho_bsub_raw(file.path(d, "reg.tsv"), c(regulator = "nope", target = "gene", type = "kind"), "\t", "protein", "sigma", "RNA", quote = ""), silent = TRUE); chk("a wrong column name stops and lists the columns found", inherits(e2, "try-error") && grepl("found: regulator", as.character(e2)))
raw <- ho_bsub_raw(file.path(d, "reg.tsv"), c(regulator = "regulator", target = "gene", type = "kind", source = "refs"), "\t", "protein", "sigma", "RNA", source_sep = ";", nicolas_ids = "NIC", quote = "")
chk("truths: transcription factors only, and with sigma factors added", nrow(raw$truths$tf) == nrow(unique(L[L$kind == "protein", 1:2])) && nrow(raw$truths$with_sigma_and_rna) == nrow(L))
chk("a truthset without the Nicolas-only links exists and is smaller", nrow(raw$truths$tf_without_nicolas_only) < nrow(raw$truths$tf) && "without_nicolas_only_links" %in% names(raw$truthsets))
ex <- ho_bsub_expression(file.path(d, "expr.tsv"), "\t", "gene", "genes_by_arrays", "none", file.path(d, "cond.tsv"), c(array = "array", condition = "cond"), quote = ""); chk("expression read: genes x arrays, conditions attached", all(dim(ex$X) == c(G, n)) && length(unique(ex$profiles$condition)) == 20)
e3 <- try(ho_bsub_expression(file.path(d, "expr.tsv"), "\t", "gene", "genes_by_arrays", NULL, quote = ""), silent = TRUE); chk("a missing 'transform' stops", inherits(e3, "try-error"))
H <- ho_assemble("bsub_madeup", ex, raw); chk("assembled structure has the fields of the common structure", all(c("X", "truths", "truthsets", "profiles", "hashes", "notes") %in% names(H)) && nrow(H$truthsets$main$clusters) == 30)
hs <- ho_half_sets(H$profiles, 5, 1); cond <- H$profiles$condition; chk("half-samples contain whole conditions only", all(vapply(hs, function(i) all(table(cond[i])[table(cond[i]) > 0] == 3L) && !any(cond[-i] %in% cond[i]), NA)) && all(abs(lengths(hs) - n / 2) <= 3))
Ha <- ho_average_conditions(H); chk("averaging per condition gives 20 profiles", ncol(Ha$X) == 20 && abs(Ha$X[1, 1] - mean(H$X[1, 1:3])) < 1e-12)
out <- file.path(d, "score"); r <- ho_score_org(H, out, threads = 2, boot = 5, halves = 2, cores = 1, say = function(...) NULL); chk("a tiny scoring run completes and passes the completion check", ho_check_complete(out)$complete)
chk("source hashes recorded", file.exists(file.path(out, "sources.csv")) && nrow(utils::read.csv(file.path(out, "sources.csv"))) >= 2)
cat("(2) truth loaders against the documented counts (truth files only)\n")
doc <- list(mtb = list(regulators = c(137, 179, 194), positive_pairs = c(6319, 8754, 14479), known_genes = c(2477, 2725, 3405), regulator_clusters = c(119, 156, 178), groups_5_500 = c(92, 124, 152)),
            paer = list(regulators = c(170, 90, 116), positive_pairs = c(39347, 4149, 31106), known_genes = c(4439, 1318, 4303), regulator_clusters = c(95, 65, 63), groups_5_500 = c(143, 69, 96)),
            athal = list(regulators = c(345, 345), positive_pairs = c(72404, 33613), known_genes = c(14441, 9767), regulator_clusters = c(132, NA), groups_5_500 = c(345, 345)))
for (o in names(doc)) { system2("Rscript", c("analysis/heldout/ho_truth_counts.R", "--org", o, "--out", shQuote(file.path(d, "tc"))), stdout = FALSE, stderr = FALSE); tc <- utils::read.csv(file.path(d, "tc", paste0(o, ".csv")))
  for (f in names(doc[[o]])) { x <- doc[[o]][[f]]; v <- tc[[f]][seq_along(x)]; chk(sprintf("%s: %s = %s", o, f, paste(x, collapse = ", ")), all(is.na(x) | v == x)) } }
cat("(3) inclusion flags (plan section 4, item 6)\n")
source("analysis/heldout/tests/ho_synth.R"); Hs <- ho_synthetic("s", 1, G = 400L, n = 120L, n_reg = 60L, n_groups = 8L); Ts <- Hs$truths$a; cls <- ho_clusters(Ts$edges, Ts$G); tr <- list(no_overlap = TRUE, not_inferred = TRUE)
pass <- function(fl, n = 150L) ho_inclusion_row(Ts, list(counts = c(primary = 60L, loose = 60L, strict = 60L), table = cls$table), n, fl)$passes
chk("both flags TRUE and counts fine: included", isTRUE(pass(tr)))
chk("a flag NA blocks inclusion (unverified counts as failed)", !pass(list(no_overlap = NA, not_inferred = TRUE)) && !pass(list(no_overlap = TRUE, not_inferred = NA)) && !pass(NULL))
chk("a flag FALSE blocks inclusion", !pass(list(no_overlap = FALSE, not_inferred = TRUE)))
chk("B. subtilis (item 7): both flags NA still included when the counts pass, and the rule is stated in the output", isTRUE(pass(list(no_overlap = NA, not_inferred = NA, item7 = TRUE))) && grepl("item 7", ho_inclusion_row(Ts, list(counts = c(primary = 60L, loose = 60L, strict = 60L), table = cls$table), 150L, list(item7 = TRUE))$flag_rule))
chk("   item 7 does not rescue failed counts (fewer than 100 profiles)", !pass(list(item7 = TRUE), 99L))
rm_ <- ho_mtb_raw()$flags; rp_ <- ho_paer_raw()$flags; chk("M. tuberculosis and P. aeruginosa: no expression from the truth's experiments TRUE (verified 1 January 2027); athal likewise", isTRUE(rm_$no_overlap) && isTRUE(rp_$no_overlap) && isTRUE(ho_athal_raw()$flags$no_overlap))
cat(sprintf("TEST (loaders) %s\n", if (ok) "PASSED" else "FAILED")); if (!ok) quit(status = 1)
