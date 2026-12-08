#!/usr/bin/env Rscript
# D1, D2 and E1 of docs/plans/direct_edge_defect_diagnostics_plan.md (EXPLORATORY, DESCRIPTIVE; M3D and EcoMAC truths are spent). Run from the repo root:
#   nice -n 19 Rscript analysis/direct_edge_defect/01_d1_d2_e1.R --ds m3d|ecomac
# Arms (all TF-to-gene scores on the edge universe pairs): CLR = cached plain CLR; local = cached registered tcaCLR (P^9, per-gene temperature); V2 = one global temperature (mean 10 effective
# partners), rebuilt here; S5x = recipe-ladder stage S5x (row z of the symmetrised log P^9, Stouffer; 01_ladder.R lines 75-79), rebuilt here from the local P^9.
# Gate first (stops on failure): CLR and local reproduce the lead's values (3 decimals), the rebuilt local equals the cache, V2 and S5x equal the recipe-ladder stored values.
source("analysis/direct_edge_defect/lib.R")
O <- dd_args(list(ds = "", out = DD$out)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac")); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- dd_say(file.path(O$out, sprintf("d1_d2_e1_%s.log", ds))); W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf("%s_%s.csv", f, ds)), row.names = FALSE); T0 <- Sys.time()
K <- load_cache(ds); G <- K$G; genes <- K$genes; S <- K$S; U <- K$U; NN <- G
## ---- gate part 1: lead's numbers -------------------------------------------------------------------------------------------------------------------
g1 <- do.call(rbind, lapply(c("CLR", "tcaCLR"), function(m) data.frame(dataset = ds, check = paste(m, "TF-to-gene AUPR/base, strong/confirmed"), recomputed = orig_ratio(S[[m]], U$SC), expected = DD$gate[[ds]][[m]], stringsAsFactors = FALSE)))
g1$abs_diff <- abs(g1$recomputed - g1$expected); g1$pass <- round(g1$recomputed, 3) == g1$expected; print(g1, digits = 7, row.names = FALSE)
if (!all(g1$pass)) { W(g1, "gate_FAILED"); say("GATE FAILED (CLR / local do not reproduce the lead's values)"); quit(status = 1) }
## ---- rebuild: operator, local P^9, S5x, V2, isolation -----------------------------------------------------------------------------------------------
C <- S$CLR; A <- rz_operator(C); P <- rz_lazy_P(A); rm(A); Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm); say(sprintf("%s: G = %d; V2 tau %.8f", ds, G, tau2))
S5x <- NULL; iso <- NULL; chk_loc <- NA_real_
gl_walk(P, 9L, function(t, Pt) {
  chk_loc <<- max(abs(sk_a3r(Pt) - S$tcaCLR))
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
  Zs <- gl_zmat(exp(a)); S5x <<- (Zs + t(Zs)) / sqrt(2); diag(S5x) <<- 0; rm(Zs, a)
  ok <- !is.na(Tm$idx); m <- matrix(0, G, ncol(Tm$idx)); m[ok] <- Pt[cbind(row(Tm$idx)[ok], Tm$idx[ok])]; tot <- rowSums(Pt) - diag(Pt)      # off-diagonal row mass of P^9 and the part on the row's own candidates
  iso <<- ifelse(tot > 1e-12, rowSums(m) / tot, NA_real_); rm(m) })
rm(P); invisible(gc(verbose = FALSE)); say(sprintf("local P^9 read-out vs cache: max abs diff %.3g; genes without a defined isolation (no candidates): %d", chk_loc, sum(is.na(iso))))
SV2 <- NULL; gl_walk(gt_make_P(Tm, tau2), 9L, function(t, Pt) { Z <- gl_zmat(Pt); SV2 <<- (pmax(Z, 0) + pmax(t(Z), 0)) / sqrt(2); diag(SV2) <<- 0 }); invisible(gc(verbose = FALSE))
ARM <- list(CLR = S$CLR, local = S$tcaCLR, V2 = SV2, S5x = S5x); rm(SV2, S5x); ARM <- lapply(ARM, function(x) { x[!is.finite(x)] <- 0; x })
## ---- gate part 2: rebuilt arms against stored tables ---------------------------------------------------------------------------------------------------
vv <- utils::read.csv(sprintf("results/recipe_ladder/variants_%s.csv", ds), stringsAsFactors = FALSE); vv <- vv[vv$stage == "V2_global_temp", ]; vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds))
sm <- utils::read.csv(sprintf("results/recipe_ladder/stage_metrics_%s.csv", ds), stringsAsFactors = FALSE); sm <- sm[sm$stage == "S5x_symlog_rowz", ]
g2 <- rbind(data.frame(check = "rebuilt local equals cached tcaCLR (max abs diff of the matrix)", recomputed = chk_loc, expected = 0),
  data.frame(check = "V2 tau equals variant_info", recomputed = tau2, expected = vi$tau_global),
  do.call(rbind, lapply(c("SC", "all"), function(tr) data.frame(check = c(paste("V2 AUPR/base", tr, "equals recipe_ladder variants"), paste("S5x AUPR/base", tr, "equals recipe_ladder stage_metrics")),
    recomputed = c(orig_ratio(ARM$V2, U[[tr]]), orig_ratio(ARM$S5x, U[[tr]])), expected = c(vv$ratio[vv$truth == tr], sm$ratio[sm$truth == tr])))))
g2$abs_diff <- abs(g2$recomputed - g2$expected); g2$pass <- g2$abs_diff <= 1e-9; g2$dataset <- ds; print(g2, digits = 9, row.names = FALSE); W(rbind(g1[, c("dataset", "check", "recomputed", "expected", "abs_diff", "pass")], g2[, c("dataset", "check", "recomputed", "expected", "abs_diff", "pass")]), "gate")
if (!all(g2$pass)) { say("GATE FAILED (rebuilt arms differ from stored)"); quit(status = 1) }; say("GATE PASSED")
## ---- D1 and E1 -----------------------------------------------------------------------------------------------------------------------------------------------
CMP <- list(c("local", "CLR"), c("V2", "CLR"), c("S5x", "CLR"), c("S5x", "local")); AV <- list(); RR <- list()
for (tr in names(U)) { u <- U[[tr]]; vs <- lapply(ARM, function(x) x[cbind(u$i, u$j)]); same <- dd_same_operon(genes, u$i, u$j)
  say(sprintf("%s: %d TFs, %d universe pairs, %d positives; same-operon TF-target pairs dropped in the sensitivity: %d (%d positive)", tr, length(u$tfs), length(u$label), sum(u$label), sum(same), sum(same & u$label == 1)))
  for (variant in c("main", "same_operon_dropped")) { w0 <- if (variant == "main") rep(1, length(u$label)) else as.numeric(!same); t1 <- Sys.time()
    B <- dd_blocks(u, vs, w0); stopifnot(variant != "main" || max(abs(B$full - vapply(vs, function(v) ap_fast(v, u$label) / mean(u$label), 0))) < 1e-9)
    AV[[length(AV) + 1L]] <- data.frame(dataset = ds, truth = tr, variant = variant, arm = names(vs), aupr_over_base = unname(B$full), n_tfs = B$n_tfs, n_pairs = B$n_pairs, n_pos = B$n_pos, stringsAsFactors = FALSE)
    for (cp in CMP) RR[[length(RR) + 1L]] <- dd_ratio_rows(B, cp[1], cp[2], data.frame(dataset = ds, truth = tr, variant = variant, stringsAsFactors = FALSE))
    say(sprintf("  %s %s: %s (%.0f s)", tr, variant, paste(sprintf("%s %.3f", names(vs), B$full), collapse = ", "), as.numeric(difftime(Sys.time(), t1, units = "secs")))) } }
W(do.call(rbind, AV), "d1_arm_values"); W(do.call(rbind, RR), "d1_ratios"); rm(ARM); invisible(gc(verbose = FALSE))
## ---- D2 ----------------------------------------------------------------------------------------------------------------------------------------------------------
maxloc <- apply(S$tcaCLR, 1, max); maxclr <- apply(S$CLR, 1, max); okg <- !is.na(iso)
pct <- rank(iso, na.last = "keep") / sum(okg)
cors <- data.frame(dataset = ds, n_genes = sum(okg), spearman_iso_maxlocal = stats::cor(iso[okg], maxloc[okg], method = "spearman"), spearman_iso_maxclr = stats::cor(iso[okg], maxclr[okg], method = "spearman"),
                   spearman_maxlocal_maxclr = stats::cor(maxloc[okg], maxclr[okg], method = "spearman"), pearson_iso_maxlocal = stats::cor(iso[okg], maxloc[okg]), pearson_iso_maxclr = stats::cor(iso[okg], maxclr[okg]),
                   iso_median = stats::median(iso[okg]), iso_q10 = unname(stats::quantile(iso[okg], .1)), iso_q90 = unname(stats::quantile(iso[okg], .9)), stringsAsFactors = FALSE); print(cors, digits = 4, row.names = FALSE); W(cors, "d2_correlations")
W(data.frame(dataset = ds, gene = genes, isolation = iso, isolation_percentile = pct, max_local = maxloc, max_clr = maxclr), "d2_gene")
to_bn <- make_bnumber_mapper("analysis/ecoli_k12_genes.tsv"); rtab <- build_regulon_table("data/RegulonDBExtract", to_bn)
REG <- list(SC = make_regulons(rtab, genes, conf_keep = c("C", "S")), all = make_regulons(rtab, genes)); NAMED <- c("TF:FlhDC", "sigma:sigma28")   # FliA = the sigma-28 factor
RT <- list(); NM <- list()
for (lv in names(REG)) { r <- REG[[lv]]; mem <- r$members
  tab <- data.frame(dataset = ds, regulon_set = lv, regulon = names(mem), class = unname(r$class[names(mem)]), size = lengths(mem), n_defined = vapply(mem, function(m) sum(okg[m]), 0L),
                    mean_isolation = vapply(mem, function(m) mean(iso[m], na.rm = TRUE), 0), median_isolation = vapply(mem, function(m) stats::median(iso[m], na.rm = TRUE), 0),
                    median_percentile = vapply(mem, function(m) stats::median(pct[m], na.rm = TRUE), 0), mean_percentile = vapply(mem, function(m) mean(pct[m], na.rm = TRUE), 0), stringsAsFactors = FALSE)
  tab$rank_by_mean_isolation <- rank(-tab$mean_isolation, ties.method = "min"); tab$n_regulons <- nrow(tab); tab$named_in_advance <- tab$regulon %in% NAMED; RT[[lv]] <- tab
  have <- NAMED[NAMED %in% names(mem)]; un <- sort(unique(unlist(mem[have])))
  NM[[lv]] <- data.frame(dataset = ds, regulon_set = lv, named_regulons_present = paste(have, collapse = "+"), n_genes_union = length(un), median_percentile_union = stats::median(pct[un], na.rm = TRUE), mean_percentile_union = mean(pct[un], na.rm = TRUE),
                         share_union_above_0.90 = mean(pct[un] >= 0.9, na.rm = TRUE), stringsAsFactors = FALSE) }
W(do.call(rbind, RT), "d2_regulons"); W(do.call(rbind, NM), "d2_named"); print(do.call(rbind, NM), digits = 4, row.names = FALSE); print(do.call(rbind, RT)[do.call(rbind, RT)$named_in_advance, ], digits = 4, row.names = FALSE)
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
