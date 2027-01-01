#!/usr/bin/env Rscript
# LABEL-ONLY structure counts of the M. tuberculosis and P. aeruginosa truths (docs/plans/heldout_cluster_counts.md).
# No expression value is read or used; only gene identifiers of the two compendia. No score is computed.
# Truth rules are those of docs/plans/heldout_battery_DRAFT.md section 2a / heldout_plan_DRAFT.md section 4.
# Cluster rules are those of analysis/battery_overlap/bo_overlap.R (copied: jac() and the cluster / eigenvalue / partner statistics are identical).
#   Jaccard index of target sets, average linkage, merge at 0.25 or above (cuts 0.10 and 0.50 as sensitivity), eigenvalue count, share with a partner at 0.25.
#   As in bo_structure.R, a pair of two regulators is owned by the first (lower gene index) regulator, so target sets are "owned" partners; the
#   full target sets (every target of the regulator) are also clustered as a sensitivity.
# Run from the repository root: Rscript analysis/heldout_counts/hc_counts.R
suppressPackageStartupMessages(library(Matrix))
D <- "data/heldout"; OUT <- "results/heldout_counts"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
THR <- c(primary = 0.25, loose = 0.10, strict = 0.50)
jac <- function(sets, ngene) {
  n <- length(sets); M <- sparseMatrix(i = rep(seq_len(n), lengths(sets)), j = unlist(sets), x = 1, dims = c(n, ngene)); M@x[] <- 1
  I <- as.matrix(tcrossprod(M)); s <- diag(I); U <- outer(s, s, "+") - I; J <- ifelse(U > 0, I / U, 0); diag(J) <- 1; J }
clus_stats <- function(J) {
  n <- nrow(J); ev <- eigen(J, symmetric = TRUE, only.values = TRUE)$values
  cl <- lapply(THR, function(t) cutree(hclust(as.dist(1 - J), "average"), h = 1 - t)); mx <- apply(J - diag(n), 1, max)
  list(stats = data.frame(N = n, clusters_J0.25 = max(cl$primary), clusters_J0.10 = max(cl$loose), clusters_J0.50 = max(cl$strict),
       eigenvalue_count = sum(ev)^2 / sum(ev^2), design_effect_count = n^2 / sum(J), share_with_partner_J0.25 = mean(mx >= 0.25),
       mean_pairwise_jaccard = mean(J[upper.tri(J)]), largest_cluster_J0.25 = max(table(cl$primary))), cl = cl) }
## ---- builds the universe statistics from regulator -> target lists (gene indices into `genes`) -------------------------------------------------
build <- function(label, tg, genes, extra = list()) {    # tg: named list regulator(locus) -> character targets; only compendium genes kept, self dropped, >= 1 target
  tg <- lapply(names(tg), function(r) { t <- setdiff(intersect(unique(tg[[r]]), genes), r); t }) |> setNames(names(tg))
  regs <- names(tg)[lengths(tg) >= 1]; tg <- tg[regs]
  reg_idx <- match(regs, genes); has_idx <- !is.na(reg_idx)
  known <- sort(unique(c(regs, unlist(tg))))
  # unordered positive pairs
  a <- rep(regs, lengths(tg)); b <- unlist(tg); ia <- match(a, genes); ib <- match(b, genes)
  key <- ifelse(is.na(ia) | ia < ib, paste(a, b), paste(b, a)); key <- unique(ifelse(is.na(ia), paste(a, b), ifelse(ia < ib, paste(a, b), paste(b, a))))
  R <- length(regs); Rin <- sum(regs %in% known); K <- length(known)
  universe <- R * K - R - choose(sum(regs %in% known), 2)         # unordered pairs regulator x known gene, self pairs removed, regulator-regulator pairs once
  # owned target sets: a pair of two regulators belongs to the lower-indexed one
  isreg <- setNames(rep(FALSE, length(genes)), genes); isreg[regs] <- TRUE
  own <- lapply(regs, function(r) { t <- tg[[r]]; keep <- !(isreg[t] & match(t, genes) < match(r, genes)); sort(match(t[keep], genes)) }); names(own) <- regs
  full <- lapply(tg, function(t) sort(match(t, genes)))
  sz <- lengths(tg); grp <- names(tg)[sz >= 5 & sz <= 500]
  cs <- clus_stats(jac(own, length(genes))); cf <- clus_stats(jac(full, length(genes)))
  base <- data.frame(truth = label, regulators = R, known_genes = K, positive_pairs = length(key), universe_pairs = universe, base_rate = length(key) / universe,
                     median_targets = median(sz), comembership_groups_5_500 = length(grp), genes_in_groups = length(unique(unlist(tg[grp]))))
  cl <- data.frame(regulator = regs, n_targets = sz, cluster_J0.25 = cs$cl$primary, cluster_J0.10 = cs$cl$loose, cluster_J0.50 = cs$cl$strict)
  write.csv(cl, file.path(OUT, sprintf("clusters_%s.csv", gsub("[^A-Za-z0-9]+", "_", label))), row.names = FALSE)
  list(row = cbind(base, cs$stats[, -1, drop = FALSE], data.frame(clusters_J0.25_full_target_sets = cf$stats$clusters_J0.25)), tg = tg) }
res <- list()
## ==== M. tuberculosis ======================================================================================================================
gi <- read.csv(file.path(D, "mtb_genes/gene_info.csv")); mg <- gi$locus_tag; stopifnot(length(mg) == 3906)
rd <- function(f) strsplit(readLines(f), "\t", fixed = TRUE)
# binding (Minch et al. 2015, Supplementary Data 3)
b <- rd(file.path(D, "mtb_minch/tsv/s3_Sheet1.tsv")); b <- b[vapply(b, function(z) length(z) >= 2 && grepl("^Rv", z[1]) && grepl("^Rv", z[2]), NA)]
bind <- split(vapply(b, `[`, "", 2), vapply(b, `[`, "", 1))
# overexpression (Rustad et al. 2014, Table S2): |log2 fold change| > 1 and adjusted p < 0.01
s <- rd(file.path(D, "mtb_rustad/tsv/af1_SupplementaryTableS2.tsv")); hdr <- s[[9]]; g <- s[-(1:10)]; g <- g[vapply(g, function(z) length(z) >= 1 && grepl("^Rv", z[1]), NA)]
pad <- function(z, n) c(z, rep("", max(0, n - length(z))))[seq_len(n)]
g <- lapply(g, pad, n = 416); gid <- vapply(g, `[`, "", 1); FC <- suppressWarnings(matrix(as.numeric(unlist(lapply(g, `[`, 5:210))), nrow = length(g), byrow = TRUE))
AP <- suppressWarnings(matrix(as.numeric(unlist(lapply(g, `[`, 211:416))), nrow = length(g), byrow = TRUE)); tfc <- hdr[5:210]; stopifnot(length(tfc) == 206, !anyDuplicated(tfc))
over <- setNames(lapply(seq_along(tfc), function(k) gid[!is.na(FC[, k]) & !is.na(AP[, k]) & abs(FC[, k]) > 1 & AP[, k] < 0.01]), tfc)
cat(sprintf("M. tuberculosis: binding file %d rows, %d regulators; overexpression table %d genes, %d regulator columns\n", length(b), length(bind), length(gid), length(tfc)))
res$mb <- build("M. tuberculosis binding (Minch)", bind, mg); res$mo <- build("M. tuberculosis overexpression (Rustad)", over, mg)
comb <- { r <- union(names(res$mb$tg), names(res$mo$tg)); setNames(lapply(r, function(x) union(res$mb$tg[[x]], res$mo$tg[[x]])), r) }
res$mc <- build("M. tuberculosis combined (union of targets)", comb, mg)
both <- intersect(names(res$mb$tg), names(res$mo$tg))
shared_edges <- sum(vapply(both, function(r) length(intersect(res$mb$tg[[r]], res$mo$tg[[r]])), 0L))
## ==== P. aeruginosa ========================================================================================================================
pg <- readLines(file.path(D, "paer_genes/PAcompendium_geneIDs.txt")); stopifnot(length(pg) == 5549)
gff <- readLines(gzfile(file.path(D, "paer_annot/GCF_000006765.1_ASM676v1_genomic.gff.gz"))); gff <- strsplit(gff[!grepl("^#", gff)], "\t", fixed = TRUE)
gff <- gff[vapply(gff, function(z) length(z) >= 9 && z[3] %in% c("gene", "pseudogene"), NA)]
ga <- data.frame(id = sub(".*locus_tag=([^;]+).*", "\\1", vapply(gff, `[`, "", 9)), start = as.integer(vapply(gff, `[`, "", 4)), end = as.integer(vapply(gff, `[`, "", 5)), strand = vapply(gff, `[`, "", 7))
ga <- ga[grepl("^PA[0-9]+$", ga$id), ]
cat(sprintf("P. aeruginosa: %d annotated genes, %d in compendium\n", nrow(ga), sum(ga$id %in% pg)))
peaks <- function(dir) { f <- list.files(dir, pattern = "narrowPeak$", full.names = TRUE)
  do.call(rbind, lapply(f, function(x) { p <- read.delim(x, header = FALSE, stringsAsFactors = FALSE); data.frame(factor = sub("_peaks.*", "", basename(x)), summit = p$V2 + p$V10 + 1L) })) }
P1 <- peaks(file.path(D, "paer_GSE241603/x")); P2 <- peaks(file.path(D, "paer_GSE271817/x"))
cat(sprintf("peaks: series 1 %d peaks, %d factors; series 2 %d peaks, %d factors; both series %d; either %d\n", nrow(P1), length(unique(P1$factor)), nrow(P2), length(unique(P2$factor)),
            length(intersect(P1$factor, P2$factor)), length(union(P1$factor, P2$factor))))
targets_of <- function(P) { P <- P[!is.na(P$summit), ]; out <- list()
  for (f in unique(P$factor)) { s <- P$summit[P$factor == f]
    hit <- vapply(seq_len(nrow(ga)), function(k) { rel <- if (ga$strand[k] == "+") s - ga$start[k] else ga$end[k] - s; any(rel >= -150 & rel <= 70) }, NA)
    out[[f]] <- ga$id[hit] }
  out }
T1 <- targets_of(P1); T2 <- targets_of(P2)
fs <- union(names(T1), names(T2))
main <- setNames(lapply(fs, function(f) union(T1[[f]], T2[[f]])), fs)
both_reg <- setNames(lapply(fs, function(f) if (length(setdiff(intersect(T1[[f]], pg), f)) && length(setdiff(intersect(T2[[f]], pg), f))) union(T1[[f]], T2[[f]]) else character(0)), fs); both_reg <- both_reg[lengths(both_reg) > 0]
both_gene <- setNames(lapply(fs, function(f) intersect(T1[[f]], T2[[f]])), fs)
res$pm <- build("P. aeruginosa main (union of series)", main, pg)
res$pr <- build("P. aeruginosa sensitivity A (factor needs a target in each series; union of targets)", both_reg, pg)
res$pg <- build("P. aeruginosa sensitivity B (target gene needed in both series)", both_gene, pg)
## ---- outputs -------------------------------------------------------------------------------------------------------------------------------
tab <- do.call(rbind, lapply(res, function(r) r$row)); rownames(tab) <- NULL
write.csv(tab, file.path(OUT, "counts_summary.csv"), row.names = FALSE)
# reproduction of the earlier verified counts
repro <- data.frame(item = c("M. tuberculosis binding regulators", "M. tuberculosis binding positive pairs", "M. tuberculosis overexpression regulators", "M. tuberculosis overexpression positive pairs",
  "M. tuberculosis regulators in either", "P. aeruginosa regulators (main)", "P. aeruginosa positive pairs (main)", "P. aeruginosa regulators, target in each series", "M. tuberculosis binding known genes", "M. tuberculosis overexpression known genes", "P. aeruginosa known genes (main)"),
  earlier = c(137, 6319, 179, 8754, 194, 170, 39818, 140, 2477, 2725, 4483),
  here = c(tab$regulators[1], tab$positive_pairs[1], tab$regulators[2], tab$positive_pairs[2], tab$regulators[3], tab$regulators[4], tab$positive_pairs[4], tab$regulators[5], tab$known_genes[1], tab$known_genes[2], tab$known_genes[4]))
repro$difference <- repro$here - repro$earlier; write.csv(repro, file.path(OUT, "reproduction_check.csv"), row.names = FALSE)
cat(sprintf("M. tuberculosis: regulators in both truths %d; edges shared %d\n", length(both), shared_edges))
print(t(tab), quote = FALSE); print(repro, row.names = FALSE)
write.csv(data.frame(mtb_regulators_in_both = length(both), mtb_edges_shared = shared_edges, paer_factors_series1 = length(unique(P1$factor)), paer_factors_series2 = length(unique(P2$factor)),
   paer_factors_both_series = length(intersect(P1$factor, P2$factor)), paer_peaks_total = nrow(P1) + nrow(P2)), file.path(OUT, "extra_counts.csv"), row.names = FALSE)
## ---- diagnostic for the sensitivity count (reported, not adopted): factors with a hit in each series under looser readings -------------------------
h <- function(T, f, filt) length(if (filt) setdiff(intersect(T[[f]], pg), f) else T[[f]])
diag <- data.frame(reading = c("target among compendium genes, self dropped (used)", "any annotated gene, self kept", "any annotated gene, self dropped"),
  factors_with_hit_in_each_series = c(sum(vapply(fs, function(f) h(T1, f, TRUE) > 0 && h(T2, f, TRUE) > 0, NA)), sum(vapply(fs, function(f) h(T1, f, FALSE) > 0 && h(T2, f, FALSE) > 0, NA)),
    sum(vapply(fs, function(f) length(setdiff(T1[[f]], f)) > 0 && length(setdiff(T2[[f]], f)) > 0, NA))))
write.csv(diag, file.path(OUT, "paer_sensitivity_count_diagnostic.csv"), row.names = FALSE); print(diag)
# regulators of the main rule whose own gene is absent from the compendium, and targets outside the annotation
cat("main-rule regulators not in compendium gene list:", sum(!names(res$pm$tg) %in% pg), "\n")
