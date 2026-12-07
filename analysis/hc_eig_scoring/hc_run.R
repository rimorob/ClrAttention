#!/usr/bin/env Rscript
# Adaptive-width and eigengene-node arms (docs/plans/hc_eig_scoring_plan.md). EXPLORATORY, DESCRIPTIVE; M3D / EcoMAC truths are spent. Run from the repo root.
#   Rscript analysis/hc_eig_scoring/hc_run.R --ds m3d|ecomac [--threads 4] [--genes 0] [--tag ""] [--out results/hc_eig_scoring]
# Arms: LOCAL, V2, FLAT50, HCU, HCL, EIG. Reuse gate first (LOCAL and V2 reproduce results/global_temp_ladder/<ds>/cells.csv, rule R9; HC k* reproduces part 4): a failure stops the run
# before any new arm is built. Output: cells_<ds>.csv (metrics), per_gene_<ds>.csv, eig_screen_<ds>.csv, cache/scores_<ds>.rds (packed score vector of every arm; deletable).
suppressPackageStartupMessages(source("analysis/hc_eig_scoring/hc_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 4L, genes = 0L, tag = "", out = HCE$out))
stopifnot(O$ds %in% c("m3d", "ecomac")); dir.create(file.path(O$out, "cache"), recursive = TRUE, showWarnings = FALSE)
ds <- O$ds; smoke <- O$genes > 0L; say <- gl_say(file.path(O$out, sprintf("run_%s%s.log", ds, O$tag))); say("options: ", paste(names(O), unlist(O), sep = "=", collapse = " ")); T0 <- Sys.time()
fn <- function(x, ext = "csv") file.path(O$out, sprintf("%s_%s%s.%s", x, ds, O$tag, ext))
D <- hc_data(ds, O$genes, FALSE); X <- D$X; G <- D$G; U <- D$U; NN <- G - 1L; NEXP <- ncol(X)
say(sprintf("%s: %d genes x %d experiments%s", ds, G, NEXP, if (smoke) " [SMOKE SUBSET, synthetic truths, reuse gates skipped]" else ""))
say("truths: ", paste(sprintf("%s (%d pairs, %d pos)", names(D$pooled), vapply(D$pooled, function(t) length(t$label), 0L), vapply(D$pooled, function(t) sum(t$label), 0)), collapse = "; "))

## ---- fit, candidates (registered) --------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); f <- gl_fit(X, O$threads); MIo <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE))
say(sprintf("MI + CLR fit: %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
Tm <- gt_topmat(C); hasc <- !is.na(Tm$idx[, 1]); tau2 <- gt_tau_for_eff(Tm); say(sprintf("genes with a positive candidate: %d of %d; V2 tau %.8f", sum(hasc), G, tau2))
ut <- upper.tri(matrix(0, G, G))
# wl_eval also scores the hub-attenuated read-out (needs the stratifier of the registered operator; as gt_run.R); only the raw cells are used here
Pr <- gl_make_P(C, HCE$keff, HCE$cap); q <- rz_stationary(Pr); D$H <- outer(q, q, "+"); rm(Pr, q)

## ---- score of one P ----------------------------------------------------------------------------------------------------------------------------
score_P <- function(P, n = G) { v <- NULL; gl_walk(P, HCE$t, function(t, Pt) { v <<- wl_tca_vec(if (n > G) Pt[seq_len(G), seq_len(G)] else Pt, U) }); v }
VEC <- list(); CELLS <- list(); PG <- data.frame(gene = seq_len(G), name = D$genes, has_candidate = hasc)
eval_arm <- function(id, v) { t1 <- Sys.time(); m <- wl_eval(v, D); m$arm <- id; m$dataset <- ds; CELLS[[id]] <<- m; VEC[[id]] <<- v
  say(sprintf("arm %-7s scored; %s (%.0f s)", id, paste(sprintf("%s %s %.3f", m$truth, sub("_aupr_over_base|_aupr_ratio", "", m$metric), m$value)[m$scope == "raw" & m$metric != "tf_auroc_median"], collapse = ", "), as.numeric(difftime(Sys.time(), t1, units = "secs")))) }

## ---- LOCAL and V2 first (registered code), then the reuse gate ---------------------------------------------------------------------------------------
P_loc <- gl_make_P(C, HCE$keff, HCE$cap); A_loc <- A_from_P(P_loc); PG$LOCAL_eff <- eff_rows(A_loc); eval_arm("LOCAL", score_P(P_loc)); rm(P_loc)
P_v2 <- gt_make_P(Tm, tau2); A_v2 <- A_from_P(P_v2); PG$V2_eff <- eff_rows(A_v2); eval_arm("V2", score_P(P_v2)); rm(P_v2, A_v2)
gate <- NULL
if (!smoke) {
  L <- utils::read.csv(sprintf("results/global_temp_ladder/%s/cells.csv", ds), stringsAsFactors = FALSE); L <- L[L$rule == "R9" & L$scope == "raw", ]
  gl <- list(); for (arm in c("LOCAL", "V2")) { st <- L[L$score == if (arm == "LOCAL") "tcaCLR" else "V2", ]; m <- CELLS[[arm]]; m <- m[m$scope == "raw", ]
    j <- match(paste(st$truth, st$metric), paste(m$truth, m$metric)); gl[[arm]] <- data.frame(arm = arm, truth = st$truth, metric = st$metric, recomputed = m$value[j], stored = st$value, abs_diff = abs(m$value[j] - st$value)) }
  gate <- do.call(rbind, gl); gate$pass <- is.finite(gate$abs_diff) & gate$abs_diff <= 1e-9
  gate <- rbind(gate, data.frame(arm = "V2", truth = "-", metric = "tau", recomputed = tau2, stored = utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds))$tau_global, abs_diff = NA, pass = NA))
  gate$abs_diff[nrow(gate)] <- abs(gate$recomputed[nrow(gate)] - gate$stored[nrow(gate)]); gate$pass[nrow(gate)] <- gate$abs_diff[nrow(gate)] <= 1e-9
  utils::write.csv(gate, fn("gate_ladder"), row.names = FALSE); print(gate[gate$metric %in% c("tf_aupr_ratio", "pooled_aupr_over_base", "tau"), ], digits = 7, row.names = FALSE)
  if (!all(gate$pass)) { say("GATE FAILED (LOCAL / V2 do not reproduce the ladder): stopping before any new arm"); quit(status = 1) }
  say(sprintf("LADDER GATE PASSED: %d cells, max abs diff %.3g", nrow(gate), max(gate$abs_diff))) }

## ---- statistics of the adaptive arms (nsp4_run.R, unchanged) -----------------------------------------------------------------------------------
Z <- zmat(MIo); rho_of <- function(Zm) { a <- Zm[ut]; b <- t(Zm)[ut]; ok <- is.finite(a) & is.finite(b); stats::cor(a[ok], b[ok]) }
rho_hat <- rho_of(Z); Tobs <- (Z + t(Z)) / sqrt(2 * (1 + rho_hat)); diag(Tobs) <- NA; say(sprintf("rho_hat = %.4f", rho_hat)); rm(Z)
t0 <- Sys.time(); EF <- efron_all(Tobs); LLF <- EF$LLF; say(sprintf("arm E: %d of %d rows with a fit failure/fallback (%s); %.0f s", sum(EF$why != ""), G, paste(names(table(EF$why[EF$why != ""])), table(EF$why[EF$why != ""]), sep = ":", collapse = " "), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
LPG <- pnorm(Tobs, lower.tail = FALSE, log.p = TRUE); rm(Tobs); HG <- hc_all(LPG); rm(LPG)
say(sprintf("H-G: k* median %g, q10 %g, q90 %g, share k* = 0 %.4f, share k* >= %d %.4f", stats::median(HG$kstar), quantile(HG$kstar, .1), quantile(HG$kstar, .9), mean(HG$kstar == 0), HCE$cap, mean(HG$kstar >= HCE$cap)))
if (!smoke) { pgs <- utils::read.csv(sprintf("results/null_softmax_probe/part4/per_gene_%s.csv", ds)); okk <- identical(as.integer(pgs[["H.G_kstar"]]), as.integer(HG$kstar))
  say("HC k* identical to part 4 per_gene file: ", okk); if (!okk) { say("HC REUSE GATE FAILED"); quit(status = 1) }
  utils::write.csv(data.frame(check = "H-G k* equal to part 4 per_gene", pass = okk), fn("gate_hc"), row.names = FALSE) }
PG$kstar <- HG$kstar

## ---- FLAT50 / HCU / HCL --------------------------------------------------------------------------------------------------------------------------
Wf <- !is.na(Tm$idx) * 1; Wf <- Wf / pmax(rowSums(Wf), 1); A <- A_from_sets(Tm$idx, Wf); PG$FLAT50_eff <- eff_rows(A); eval_arm("FLAT50", score_P(P_from_A(A))); rm(A, Wf)
st <- HG$sets; kk <- rowSums(!is.na(st)); Wu <- !is.na(st) * 1; Wu <- Wu / pmax(rowSums(Wu), 1); A <- A_from_sets(st, Wu); PG$HCU_eff <- eff_rows(A); PG$HCU_abstain <- kk == 0
eval_arm("HCU", score_P(P_from_A(A))); rm(A, Wu)
ok2 <- !is.na(st); Wl <- matrix(0, G, ncol(st)); Wl[ok2] <- -expm1(LLF[cbind(row(st)[ok2], st[ok2])]); Se <- rowSums(Wl); abst <- kk == 0 | Se < 1; Wl[abst, ] <- 0; Wl <- Wl / pmax(rowSums(Wl), 1e-300)
A <- A_from_sets(st, Wl); PG$HCL_eff <- eff_rows(A); PG$HCL_S <- Se; PG$HCL_abstain <- abst; eval_arm("HCL", score_P(P_from_A(A))); rm(A, Wl, ok2, LLF, EF)
say(sprintf("HCU abstaining rows %d, HCL abstaining rows %d (k* = 0 or sum of 1 - lfdr < 1)", sum(kk == 0), sum(abst)))

## ---- EIG ------------------------------------------------------------------------------------------------------------------------------------------
t0 <- Sys.time(); es <- eig_screen(X, say); utils::write.csv(es$table, fn("eig_screen"), row.names = FALSE)
kept <- which(!es$table$dropped); nk <- length(kept); say(sprintf("eigengene screen: %d of %d dropped (%.0f s); kept %d", sum(es$table$dropped), HCE$n_eig, as.numeric(difftime(Sys.time(), t0, units = "secs")), nk))
# check of the EIG row builder: with no eigengene node it must reproduce the registered LOCAL attention exactly
{ idx0 <- matrix(NA_integer_, G, HCE$cap); W0 <- matrix(0, G, HCE$cap)
  for (i in seq_len(G)) { r <- C[i, ]; r[i] <- -Inf; o <- order(r, decreasing = TRUE)[seq_len(min(HCE$cap, G - 1L))]; o <- o[r[o] > 0]; if (length(o)) { idx0[i, seq_along(o)] <- o; W0[i, seq_along(o)] <- loc_w(r[o]) } }
  chk_loc <- max(abs(A_from_sets(idx0, W0) - A_loc)); say(sprintf("EIG row builder without eigengene nodes vs registered LOCAL attention: max abs diff %.3g", chk_loc)); if (chk_loc > 1e-9) stop("EIG row builder differs from LOCAL"); rm(idx0, W0, A_loc) }
if (nk > 0) {
  Eg <- es$V[, kept, drop = FALSE]; Eg <- scale(Eg); Xa <- rbind(X, t(Eg)); rownames(Xa) <- c(rownames(X), sprintf("EIG%02d", kept))
  fa <- gl_fit(Xa, O$threads); MIa <- fa$mi; fa$release(); rm(fa, Xa)
  gap <- max(abs(MIa[seq_len(G), seq_len(G)] - MIo)); say(sprintf("gene block of the augmented MI vs the original: max abs diff %.3g", gap))
  M0 <- MIo; diag(M0) <- 0; mu <- rowSums(M0) / G; sdv <- sqrt(rowSums((M0 - mu)^2) / (G - 1)); rm(M0)         # per-gene-row mean and sd over its gene partners, as zmat
  Mge <- MIa[seq_len(G), G + seq_len(nk), drop = FALSE]                                                            # G x k gene-eigengene MI
  zg <- (Mge - mu) / sdv; zg[!is.finite(zg)] <- 0                                                                  # eigengene columns standardised with the gene row's own mean / sd
  ze <- apply(Mge, 2, function(m) (m - mean(m)) / stats::sd(m)); ze[!is.finite(ze)] <- 0                          # eigengene row standardised over its G gene values
  Seg <- (pmax(zg, 0) + pmax(ze, 0)) / sqrt(2); rm(MIa, Mge, zg, ze)                                               # registered convention: clip each z at 0, then Stouffer
  n <- G + nk; idx <- matrix(NA_integer_, n, HCE$cap); Wn <- matrix(0, n, HCE$cap); cnt <- integer(n); neig <- integer(G)
  for (i in seq_len(G)) { r <- c(C[i, ], Seg[i, ]); r[i] <- -Inf; o <- order(r, decreasing = TRUE)[seq_len(min(HCE$cap, n - 1L))]; o <- o[r[o] > 0]
    if (length(o)) { idx[i, seq_along(o)] <- o; Wn[i, seq_along(o)] <- loc_w(r[o]); cnt[i] <- length(o); neig[i] <- sum(o > G) } }
  for (e in seq_len(nk)) { r <- Seg[, e]; o <- order(r, decreasing = TRUE)[seq_len(min(HCE$cap, G))]; o <- o[r[o] > 0]
    if (length(o)) { idx[G + e, seq_along(o)] <- o; Wn[G + e, seq_along(o)] <- loc_w(r[o]); cnt[G + e] <- length(o) } }
  A <- A_from_sets(idx, Wn); ee <- eff_rows(A); PG$EIG_eff <- ee[seq_len(G)]; PG$EIG_n_eig_candidates <- neig
  say(sprintf("EIG graph: %d nodes; genes with at least one eigengene among their candidates %d (mean %.2f eigengenes per gene)", n, sum(neig > 0), mean(neig)))
  eval_arm("EIG", score_P(P_from_A(A), n)); rm(A)
  utils::write.csv(data.frame(eigengene = kept, n_candidate_genes = cnt[G + seq_len(nk)], n_genes_with_it_as_candidate = vapply(seq_len(nk), function(e) sum(idx[seq_len(G), ] == G + e, na.rm = TRUE), 0L), eff_partners = ee[G + seq_len(nk)]), fn("eig_nodes"), row.names = FALSE)
  if (smoke) { rm(Seg) }
} else { say("all eigengenes dropped: EIG = LOCAL (scored as LOCAL)"); eval_arm("EIG", VEC$LOCAL); PG$EIG_eff <- PG$LOCAL_eff; PG$EIG_n_eig_candidates <- 0L }

## ---- outputs ---------------------------------------------------------------------------------------------------------------------------------------
cells <- do.call(rbind, CELLS); rownames(cells) <- NULL; utils::write.csv(cells[, c("dataset", "arm", "truth", "scope", "metric", "value")], fn("cells"), row.names = FALSE)
utils::write.csv(PG, fn("per_gene"), row.names = FALSE)
effs <- do.call(rbind, lapply(c("LOCAL", "V2", "FLAT50", "HCU", "HCL", "EIG"), function(a) { e <- PG[[paste0(a, "_eff")]]; ee <- e[is.finite(e)]
  data.frame(dataset = ds, arm = a, n_genes_with_partners = length(ee), n_self_only = G - length(ee), mean = mean(ee), median = stats::median(ee), q10 = unname(quantile(ee, .1)), q90 = unname(quantile(ee, .9))) }))
utils::write.csv(effs, fn("effective_partners"), row.names = FALSE); print(effs, digits = 4, row.names = FALSE)
tmp <- fn("scores", "rds"); saveRDS(list(ds = ds, G = G, VEC = VEC), file.path(O$out, "cache", basename(tmp)))
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
