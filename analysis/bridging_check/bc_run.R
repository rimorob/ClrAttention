#!/usr/bin/env Rscript
# Bridging check (docs/plans/bridging_check_plan.md). DESCRIPTIVE; spent truths; nothing selected; B. subtilis not touched.
# One dataset: truths (restricted TF-to-gene universe, pooled co-membership, and the truth groups as blocks), the five fixed arms and the descriptive extras through the EXISTING operator
# and read-out code (analysis/popularity_dial/pd_run.R and analysis/symlog_unit_cell/su_run.R paths; flat-50 as analysis/sparse_attention_arms/sa_score.R), reuse gates, point scores,
# and a cache of the pair scores of the two axes for the bootstrap (bc_boot.R).
#   Rscript analysis/bridging_check/bc_run.R --ds m3d|ecomac|k562|hepg2|yeast|kemmeren [--mode full|smoke] [--threads 8] [--out results/bridging_check]
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R"); source("analysis/human_truths.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", mode = "full", threads = 8L, out = "results/bridging_check")); ds <- O$ds
stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2", "yeast", "kemmeren"), O$mode %in% c("full", "smoke")); full <- O$mode == "full"
dir.create(O$out, recursive = TRUE, showWarnings = FALSE); T0 <- Sys.time(); human <- ds %in% c("k562", "hepg2"); ecoli <- ds %in% c("m3d", "ecomac")
sfx <- if (full) "" else "_smoke"
say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, sfx)))
none <- stats::setNames(character(0), character(0))
## ---- truths: TF-to-gene (restricted universe), pooled co-membership, truth groups ------------------------------------------------------------------
if (ecoli) {
  D <- hc_data(ds, 0L, FALSE); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; u <- D$edge$SC; pl <- D$pooled$SC; genes <- D$genes
  rs <- pa_restrict(u, G); E <- list(i = u$i[rs], j = u$j[rs], label = u$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- u$tfs
  Ec <- sb_load_ecoli(ds); stopifnot(identical(Ec$genes, genes)); reg <- Ec$bench$SC$reg; grp <- reg$members; cp <- comembership_pairs(reg, Ec$bench$SC$operon, genes); rm(Ec)
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label), NA_real_); cxp <- NULL; cmname <- "RegulonDB regulons (strong, confirmed), same-operon pairs removed"; tfname <- "RegulonDB strong and confirmed"
} else if (human) {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes; TR <- pa_human_truths(ds, D, say); E <- TR$e; pl <- TR$pl; tfs <- TR$un$tfs
  reg <- dorothea_sets(genes, c("A", "B")); grp <- reg$members; cp <- comembership_pairs(reg, none, genes)
  pt <- function(v) pa_pt_vec(v, TR); cmname <- "DoRothEA A-B regulons"; tfname <- "DoRothEA A-B"
} else {
  D <- wl_load(ds); X <- D$X; D$X <- NULL; G <- D$G; U <- D$U; genes <- D$genes
  un <- v2e_universe("DREAM5_net4", genes); rs <- un$primary; E <- list(i = un$i[rs], j = un$j[rs], label = un$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- un$tfs; pl <- D$pooled$complexes_main
  spec <- GT[[WLD[[ds]]$gt]]
  if (ds == "yeast") { dd <- "docs/complex_confirm_selections"; tc_hash_guard(file.path(dd, "yeast_complexes.sha256"), c("yeast_complexes_members.tsv", "yeast_complexes_excluded_pairs.tsv"))
    tr <- tc_read_truth(file.path(dd, "yeast_complexes_members.tsv"), file.path(dd, "yeast_complexes_excluded_pairs.tsv")); Tm0 <- tc_build_truths(tr, genes, "net4")$main
  } else { tc_hash_guard(file.path(spec$dir, spec$sha), c(spec$members, spec$excluded)); tr <- tc_read_truth(file.path(spec$dir, spec$members), file.path(spec$dir, spec$excluded)); Tm0 <- tc_build_truths(tr, genes, "plan")$main }
  grp <- Tm0$sets; cp <- Tm0; rm(Tm0, tr)
  pt <- function(v) c(pa_ratio(v[E$pidx], E$label), pa_ratio(v[pl$pidx], pl$label), NA_real_)
  cmname <- if (ds == "yeast") "Complex Portal yeast complexes (merged)" else "CYC2008 complexes"; tfname <- "DREAM5 network 4 gold standard"
}
## the rebuilt pair table of the groups must equal the stored pair table (same pairs, same labels)
k1 <- pa_pidx(pmin(cp$i, cp$j), pmax(cp$i, cp$j)); mm <- match(pl$pidx, k1)
stopifnot(length(k1) == length(pl$pidx), !anyNA(mm), all(as.integer(cp$label[mm]) == as.integer(pl$label)))
say(sprintf("%s: %d genes, mode %s; TF-to-gene (%s) %d pairs, %d positive, %d regulator blocks; co-membership (%s) %d pairs, %d positive, %d groups; rebuilt group pair table = stored table",
  ds, G, O$mode, tfname, length(E$label), sum(E$label), length(tfs), cmname, length(pl$label), sum(pl$label), length(grp)))
## blocks: TF-to-gene owner of every pair (as v2e_blocks), group structure of the co-membership pairs (positive rows -> groups containing both genes; genes -> groups)
isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[E$i], E$i, E$j); ownpos <- match(own, tfs); stopifnot(!anyNA(ownpos))
n_reg_pos <- length(unique(ownpos[E$label == 1L]))
pos_rows <- which(pl$label == 1L); rr <- vector("list", length(grp)); gg <- vector("list", length(grp))
for (g in seq_along(grp)) { m <- sort(unique(grp[[g]])); if (length(m) < 2L) next; ix <- which(upper.tri(matrix(TRUE, length(m), length(m))), arr.ind = TRUE)
  key <- pa_pidx(m[ix[, 1]], m[ix[, 2]]); r <- match(key, pl$pidx); ok <- !is.na(r); rr[[g]] <- r[ok]; gg[[g]] <- rep.int(g, sum(ok)) }
rr <- unlist(rr); gg <- unlist(gg); stopifnot(all(pl$label[rr] == 1L), all(pos_rows %in% rr)); o <- order(rr); rr <- rr[o]; gg <- gg[o]; rm(o)
sigs <- vapply(split(gg, rr), function(z) paste(z, collapse = ","), ""); stopifnot(identical(as.integer(names(sigs)), pos_rows))
usig <- unique(sigs); sig_of_pos <- match(sigs, usig); K <- length(grp); Kp <- max(lengths(strsplit(usig, ",", fixed = TRUE)))
Mp <- matrix(K + 1L, length(usig), Kp); sl <- strsplit(usig, ",", fixed = TRUE); for (k in seq_along(sl)) { v <- as.integer(sl[[k]]); Mp[k, seq_along(v)] <- v }
genes_in <- sort(unique(unlist(grp))); gl_l <- lapply(genes_in, function(a) integer(0)); gi_pos <- integer(G); gi_pos[genes_in] <- seq_along(genes_in)
for (g in seq_along(grp)) for (a in unique(grp[[g]])) gl_l[[gi_pos[a]]] <- c(gl_l[[gi_pos[a]]], g)
Kg <- max(lengths(gl_l)); Mg <- matrix(K + 1L, length(genes_in), Kg); for (k in seq_along(gl_l)) Mg[k, seq_along(gl_l[[k]])] <- gl_l[[k]]
stopifnot(all(pl$i %in% genes_in), all(pl$j %in% genes_in)); rm(rr, gg, sigs, sl, gl_l, cp); invisible(gc(verbose = FALSE))
truths <- data.frame(dataset = ds, genes = G, tf_truth = tfname, tf_n_regulator_blocks = length(tfs), tf_n_regulators_with_known_target = n_reg_pos, tf_n_pairs = length(E$label), tf_n_pos = sum(E$label),
  comembership_truth = cmname, co_n_groups = K, co_n_pairs = length(pl$label), co_n_pos = sum(pl$label), co_max_groups_per_positive_pair = Kp, co_max_groups_per_gene = Kg, stringsAsFactors = FALSE)
if (human) { truths$complexes_truth <- PA_CX_LABEL[[ds]]; truths$cx_n_pairs <- length(TR$cx$label); truths$cx_n_pos <- sum(TR$cx$label) }
## ---- arms ------------------------------------------------------------------------------------------------------------------------------------------
f <- gl_fit(X, O$threads); C <- f$clr_scores; f$release(); rm(X, f); invisible(gc(verbose = FALSE))
VT <- list(); VC <- list(); PTS <- list()
keep <- function(id, v) { v[!is.finite(v)] <- 0; PTS[[id]] <<- pt(v); VT[[id]] <<- v[E$pidx]; VC[[id]] <<- v[pl$pidx]; say(sprintf("%-12s TF-to-gene %.6f co-membership %.6f%s", id, PTS[[id]][1], PTS[[id]][2], if (human) sprintf(" complexes %.6f", PTS[[id]][3]) else "")) }
symlog_vec <- function(Pt) {   # symmetrised-log read-out, the lines of su_run.R (= sl_run.R S5a / S5x), unchanged
  L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
  A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
  Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx); v }
if (full) keep("A3", C[U$ut])
Tm <- gt_topmat(C); diag(C) <- 0; Ploc <- gl_make_P(C, HCE$keff, HCE$cap); rm(C); invisible(gc(verbose = FALSE))   # order as su_run.R / pd_run.R
CLIP <- list()   # clipped read-outs of the scale-check operators (reuse gate only)
if (full) {
  gl_walk(Ploc, HCE$t, function(t, Pt) { keep("A4", wl_tca_vec(Pt, U)); keep("A5", symlog_vec(Pt)) }); rm(Ploc); invisible(gc(verbose = FALSE)); say(sprintf("local done (peak RSS %.1f GB)", gl_vmhwm_gb()))
  Wf <- !is.na(Tm$idx) * 1; Wf <- Wf / pmax(rowSums(Wf), 1); Pf <- P_from_A(A_from_sets(Tm$idx, Wf)); rm(Wf)
  gl_walk(Pf, GTL$t_fixed, function(t, Pt) keep("FLAT50", wl_tca_vec(Pt, U))); rm(Pf); invisible(gc(verbose = FALSE)); say(sprintf("flat-50 done (peak RSS %.1f GB)", gl_vmhwm_gb()))
} else rm(Ploc)
Pg <- gt_make_P(Tm, 1)   # log2 tau = 0
gl_walk(Pg, GTL$t_fixed, function(t, Pt) { Z <- gl_zmat(Pt); V <- pd_vecs(Z, U); rm(Z); keep("A1", V$no); keep("A2", V$yes); rm(V); invisible(gc(verbose = FALSE)); keep("UNIT_SYMLOG", symlog_vec(Pt)) }); rm(Pg); invisible(gc(verbose = FALSE))
say(sprintf("unit temperature done (peak RSS %.1f GB)", gl_vmhwm_gb()))
if (full) for (s in c(-1, 1)) { Ps <- gt_make_P(Tm, 2^s); id <- if (s < 0) "SCALE_M1" else "SCALE_P1"
  gl_walk(Ps, GTL$t_fixed, function(t, Pt) { Z <- gl_zmat(Pt); V <- pd_vecs(Z, U); rm(Z); keep(id, V$no); CLIP[[id]] <<- pt(ifelse(is.finite(V$yes), V$yes, 0)); rm(V) }); rm(Ps); invisible(gc(verbose = FALSE)); say(sprintf("%s done (peak RSS %.1f GB)", id, gl_vmhwm_gb())) }
rm(Tm)
## ---- reuse gates (stop before anything is cached) ----------------------------------------------------------------------------------------------------
nm <- c("TF-to-gene", "co-membership", "complexes"); gate <- list(); nax <- if (human) 3 else 2
add <- function(label, id, expected, got = PTS[[id]]) for (k in seq_len(nax)) if (is.finite(expected[k])) gate[[length(gate) + 1L]] <<- pa_gate(paste(label, "-", nm[k]), got[k], expected[k])
if (ds %in% c("m3d", "ecomac", "k562", "hepg2")) {
  SP <- utils::read.csv(file.path(PA$out, "pareto_points.csv"), stringsAsFactors = FALSE); stp <- function(id) { p <- SP[SP$dataset == ds & SP$method_id == id, ]; stopifnot(nrow(p) == 1L); c(p$tf_gene_aupr_over_base, p$comembership_aupr_over_base, if (human) p$complexes_aupr_over_base else NA_real_) }
  DC <- utils::read.csv(sprintf("results/popularity_dial/cells_%s.csv", ds), stringsAsFactors = FALSE); dc <- DC[DC$attention == "unit temperature" & DC$alpha == 0 & DC$clip == "no", ]; stopifnot(nrow(dc) == 1L)
  SU <- utils::read.csv(sprintf("results/symlog_unit_cell/points_%s.csv", ds), stringsAsFactors = FALSE); stopifnot(nrow(SU) == 1L)
  add("A1 vs popularity-dial cell (unit temperature, alpha 0, clip no)", "A1", c(dc$tf_gene, dc$comembership, if (human) dc$complexes else NA_real_))
  add("A2 vs stored G_T+0.00", "A2", stp("G_T+0.00")); add("unit symmetrised-log vs stored cell", "UNIT_SYMLOG", c(SU$tf_gene_aupr_over_base, SU$comembership_aupr_over_base, if (human) SU$complexes_aupr_over_base else NA_real_))
  if (full) { add("A4 vs stored local", "A4", stp("local")); add("A3 (CLR) vs stored CLR", "A3", stp("CLR")); add("A5 vs stored symlog", "A5", stp("symlog")); add("flat-50 vs stored FLAT50", "FLAT50", stp("FLAT50"))
    add("clipped read-out at log2 tau -1 vs stored G_T-1.00", "SCALE_M1", stp("G_T-1.00"), CLIP$SCALE_M1); add("clipped read-out at log2 tau +1 vs stored G_T+1.00", "SCALE_P1", stp("G_T+1.00"), CLIP$SCALE_P1) }
} else {
  av <- utils::read.csv(sprintf("results/v2_tf_edge/arm_values_%s.csv", ds), stringsAsFactors = FALSE); av <- av[av$universe == "primary", ]; sa <- utils::read.csv("results/global_temp_ladder/surface_all.csv", stringsAsFactors = FALSE, check.names = FALSE)
  sa <- sa[sa$dataset == ds & sa$rule == "R9" & sa$truth == "complexes_main" & sa$scope == "raw" & sa$metric == "pooled_aupr_over_base", ]; stopifnot(nrow(sa) == 1L)
  if (full) { gate[[length(gate) + 1L]] <- pa_gate("A3 (CLR) vs v2_tf_edge arm_values - TF-to-gene", PTS$A3[1], av$aupr_over_base[av$arm == "CLR"]); gate[[length(gate) + 1L]] <- pa_gate("A4 vs v2_tf_edge arm_values local - TF-to-gene", PTS$A4[1], av$aupr_over_base[av$arm == "local"])
    gate[[length(gate) + 1L]] <- pa_gate("A3 (CLR) vs surface_all CLR - co-membership", PTS$A3[2], sa[["CLR"]]); gate[[length(gate) + 1L]] <- pa_gate("A4 vs surface_all tcaCLR - co-membership", PTS$A4[2], sa[["tcaCLR"]]) }
  gate[[length(gate) + 1L]] <- pa_gate("A2 vs surface_all T+0.00 - co-membership", PTS$A2[2], sa[["T+0.00"]]) }
g <- do.call(rbind, gate); g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds; print(g, digits = 12, row.names = FALSE)
gl_wcsv(g, file.path(O$out, sprintf("gate_%s%s.csv", ds, sfx)))
if (!all(g$pass)) { say("GATE FAILED: nothing cached"); file.rename(file.path(O$out, sprintf("gate_%s%s.csv", ds, sfx)), file.path(O$out, sprintf("gate_%s%s_FAILED.csv", ds, sfx))); quit(status = 1) }
say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff)))
if (!full) { say(sprintf("smoke done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb())); quit(status = 0) }
## ---- outputs ---------------------------------------------------------------------------------------------------------------------------------------
LAB <- c(A1 = "Primary: unit temperature, unclipped read-out", A2 = "Unit temperature, clipped read-out", A3 = "CLR (2007 reference)", A4 = "Registered local attention", A5 = "Local attention, symmetrised-log read-out",
         FLAT50 = "Flat attention over the top 50 partners", UNIT_SYMLOG = "Unit temperature, symmetrised-log read-out", SCALE_M1 = "Scale check: log2 temperature -1, unclipped", SCALE_P1 = "Scale check: log2 temperature +1, unclipped")
ids <- names(LAB); stopifnot(all(ids %in% names(PTS)))
S <- do.call(rbind, lapply(ids, function(a) data.frame(dataset = ds, arm = a, arm_label = LAB[[a]], tf_gene_aupr_over_base = PTS[[a]][1], comembership_aupr_over_base = PTS[[a]][2], complexes_aupr_over_base = PTS[[a]][3],
  Q = PTS[[a]][1] * PTS[[a]][2], stringsAsFactors = FALSE)))
gl_wcsv(S, file.path(O$out, sprintf("scores_%s.csv", ds))); gl_wcsv(truths, file.path(O$out, sprintf("truths_%s.csv", ds))); print(S, digits = 7, row.names = FALSE)
CA <- list(ds = ds, G = G, ids = ids, tf = list(label = E$label, ownpos = ownpos, n_tf = length(tfs), n_reg_pos = n_reg_pos, V = VT[ids]),
           co = list(label = as.integer(pl$label), i = pl$i, j = pl$j, pos_rows = pos_rows, sig_of_pos = sig_of_pos, Mp = Mp, genes_in = genes_in, Mg = Mg, K = K, V = VC[ids]), points = PTS[ids], truths = truths)
tmp <- file.path(O$out, sprintf("cache_%s.rds.part", ds)); saveRDS(CA, tmp); file.rename(tmp, file.path(O$out, sprintf("cache_%s.rds", ds)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
