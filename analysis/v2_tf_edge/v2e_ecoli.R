#!/usr/bin/env Rscript
# E. coli gate and part B (docs/plans/v2_tf_edge_test_plan.md): 2007-style universe. Reads the cached CLR / LOCAL / SYMLOG scores of analysis/symlog_arm (cache/scores_<ds>.rds);
# V2 is rebuilt from the cached CLR (gt_topmat / gt_tau_for_eff / gt_make_P, t = 9, wl_tca_vec, as analysis/direct_edge_defect/01_d1_d2_e1.R).
# Gate (stops on failure): CLR / local / V2 TF-to-gene AUPR/base, strong/confirmed, equal the lead's values to 3 decimals; V2 tau equals results/recipe_ladder/variant_info_<ds>.csv (1e-9).
# Part B: pairs of the TF-to-gene universe whose two genes both have at least one interaction in that RegulonDB truth (regulator or target); with and without same-operon TF-target pairs
# dropped neutrally (weight 0); AUPR/base and precision at the top 100, 500, 1000 (ties broken by order(radix)).
#   Rscript analysis/v2_tf_edge/v2e_ecoli.R [--threads 8]
source("analysis/v2_tf_edge/v2e_lib.R")
O <- gl_options(commandArgs(TRUE), list(threads = 8L, out = V2E$out)); dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- gl_say(file.path(O$out, "ecoli.log")); T0 <- Sys.time(); GATE <- list(); PB <- list()
for (ds in c("m3d", "ecomac")) {
  D <- hc_data(ds, 0L, FALSE); D$X <- NULL; G <- D$G; genes <- D$genes; U <- D$U; K <- readRDS(sprintf("results/symlog_arm/cache/scores_%s.rds", ds)); stopifnot(K$G == G)
  C <- wl_unpack(K$VEC$CLR, D); Tm <- gt_topmat(C); tau2 <- gt_tau_for_eff(Tm); rm(C)
  vV2 <- NULL; gl_walk(gt_make_P(Tm, tau2), GTL$t_fixed, function(t, Pt) vV2 <<- wl_tca_vec(Pt, U)); rm(Tm); invisible(gc(verbose = FALSE))
  VEC <- list(CLR = K$VEC$CLR, local = K$VEC$LOCAL, V2 = vV2, symlog = K$VEC$SYMLOG); rm(vV2, K)
  SM <- lapply(VEC, function(v) { S <- wl_unpack(v, D); lapply(D$edge, function(u) { x <- S[cbind(u$i, u$j)]; x[!is.finite(x)] <- 0; x }) }); invisible(gc(verbose = FALSE))
  vi <- utils::read.csv(sprintf("results/recipe_ladder/variant_info_%s.csv", ds)); u <- D$edge$SC
  g <- rbind(data.frame(dataset = ds, check = paste(ARMS, "TF-to-gene AUPR/base, strong/confirmed (lead value, 3 decimals)"), recomputed = vapply(ARMS, function(a) ap_fast(SM[[a]]$SC, u$label) / mean(u$label), 0),
                        expected = unname(V2E$gate_ecoli[[ds]][ARMS]), stringsAsFactors = FALSE),
             data.frame(dataset = ds, check = "V2 tau = recipe_ladder variant_info tau_global", recomputed = tau2, expected = vi$tau_global, stringsAsFactors = FALSE))
  g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- c(round(g$recomputed[1:3], 3) == g$expected[1:3], g$abs_diff[4] <= 1e-9); GATE[[ds]] <- g; print(g, digits = 9, row.names = FALSE)
  if (!all(g$pass)) { utils::write.csv(do.call(rbind, GATE), file.path(O$out, "gate_ecoli_FAILED.csv"), row.names = FALSE); say("E. COLI GATE FAILED (", ds, ")"); quit(status = 1) }
  for (tr in names(D$edge)) { u <- D$edge[[tr]]; known <- unique(c(u$tfs, unlist(u$targets))); kn <- logical(G); kn[known] <- TRUE; rs <- kn[u$i] & kn[u$j]; same <- dd_same_operon(genes, u$i, u$j)
    for (vr in c("main", "same_operon_dropped")) { keep <- rs & (vr == "main" | !same); y <- u$label[keep]
      for (a in names(VEC)) { v <- SM[[a]][[tr]]; vk <- v[keep]; o <- order(vk, decreasing = TRUE, method = "radix")
        PB[[length(PB) + 1L]] <- data.frame(dataset = ds, truth = tr, variant = vr, arm = a, n_known_genes = length(known), n_tfs = length(u$tfs), n_pairs = sum(keep), n_pos = sum(y), base_rate = mean(y),
          aupr_over_base = ap_fast(vk, y) / mean(y), prec_top100 = mean(y[o[1:100]]), prec_top500 = mean(y[o[1:500]]), prec_top1000 = mean(y[o[1:1000]]),
          aupr_over_base_full_universe_main = ap_fast(v, u$label) / mean(u$label), stringsAsFactors = FALSE) } }
    say(sprintf("%s %s: universe %d pairs -> 2007-style %d pairs (%d known genes); same-operon pairs in it %d", ds, tr, length(u$label), sum(rs), length(known), sum(rs & same))) }
  rm(SM, VEC, D); invisible(gc(verbose = FALSE)) }
utils::write.csv(do.call(rbind, GATE), file.path(O$out, "gate_ecoli.csv"), row.names = FALSE); say("E. COLI GATE PASSED")
PB <- do.call(rbind, PB); utils::write.csv(PB, file.path(O$out, "partB_2007_universe.csv"), row.names = FALSE)
print(PB[, c("dataset", "truth", "variant", "arm", "n_pairs", "n_pos", "aupr_over_base", "prec_top100", "prec_top500", "prec_top1000")], digits = 4, row.names = FALSE)
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
