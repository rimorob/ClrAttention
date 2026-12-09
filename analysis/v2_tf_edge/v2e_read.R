#!/usr/bin/env Rscript
# Part A read-outs (docs/plans/v2_tf_edge_test_plan.md + Amendment): TF-to-gene AUPR/base of CLR, tcaCLR local, tcaCLR V2 on the PRIMARY universe (regulators x genes with a known edge in the truth)
# and the BROAD universe (regulators x every measured gene, sensitivity); TF-block bootstrap (1000 resamples, seed 1) of V2/local, V2/CLR, local/CLR; leave-one-TF-out over all TFs; robustness removal
# (the single TF with the largest share of either V2's or local's top 100 edges; every pair with that TF as an endpoint dropped). Reads cache/edge_<ds>.rds of v2e_score.R. Parallel over resamples and TFs.
#   Rscript analysis/v2_tf_edge/v2e_read.R --ds k562|hepg2|yeast|kemmeren [--threads 16]
source("analysis/v2_tf_edge/v2e_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 16L, out = V2E$out)); ds <- O$ds; NC <- O$threads
say <- gl_say(file.path(O$out, sprintf("read_%s.log", ds))); T0 <- Sys.time(); W <- function(x, f) utils::write.csv(x, file.path(O$out, sprintf("%s_%s.csv", f, ds)), row.names = FALSE)
K <- readRDS(file.path(O$out, "cache", sprintf("edge_%s.rds", ds))); AU <- utils::read.csv(file.path(O$out, sprintf("per_tf_auroc_%s.csv", ds)), stringsAsFactors = FALSE)
CMP <- list(c("V2", "local"), c("V2", "CLR"), c("local", "CLR")); AV <- list(); RR <- list(); LO <- list(); RB <- list()
for (tr in names(K$UN)) for (un in c("primary", "broad")) { t1 <- Sys.time(); u <- K$UN[[tr]]; keep <- if (un == "primary") u$primary else rep(TRUE, length(u$label))
  i <- u$i[keep]; j <- u$j[keep]; y <- u$label[keep]; ev <- lapply(K$EV[[tr]], function(v) v[keep]); w0 <- rep(1, length(y))
  B <- v2e_blocks(i, j, y, u$tfs, ev, w0, NC); stopifnot(max(abs(B$full - vapply(ev, function(v) ap_fast(v, y) / mean(y), 0))) < 1e-9)
  au <- AU[AU$truth == tr, ]; col <- paste0("auroc_", un)
  AV[[length(AV) + 1L]] <- data.frame(dataset = ds, truth = tr, universe = un, arm = ARMS, aupr_over_base = unname(B$full[ARMS]), n_tfs = length(u$tfs), n_pairs = length(y), n_pos = sum(y), base_rate = mean(y),
    per_tf_median_auroc = vapply(ARMS, function(a) stats::median(au[[col]][au$arm == a], na.rm = TRUE), 0), n_tfs_auroc = vapply(ARMS, function(a) sum(is.finite(au[[col]][au$arm == a])), 0L), stringsAsFactors = FALSE)
  for (cp in CMP) { q <- B$boot[cp[1], ] / B$boot[cp[2], ]; qq <- stats::quantile(q, c(.025, .5, .975)); r <- B$loto[, cp[1]] / B$loto[, cp[2]]; pt <- B$full[[cp[1]]] / B$full[[cp[2]]]
    RR[[length(RR) + 1L]] <- data.frame(dataset = ds, truth = tr, universe = un, ratio = paste(cp[1], "/", cp[2]), point = pt, log_point = log(pt), boot_q025 = qq[[1]], boot_median = qq[[2]], boot_q975 = qq[[3]],
      log_q025 = log(qq[[1]]), log_q975 = log(qq[[3]]), boot_share_below_1 = mean(q < 1), loto_min = min(r), loto_median = stats::median(r), loto_max = max(r), loto_share_below_1 = mean(r < 1),
      loto_tf_at_min = K$genes[u$tfs[which.min(r)]], n_loto = length(r), stringsAsFactors = FALSE)
    LO[[length(LO) + 1L]] <- data.frame(dataset = ds, truth = tr, universe = un, ratio = paste(cp[1], "/", cp[2]), tf = K$genes[u$tfs], ratio_without_tf_block = r, stringsAsFactors = FALSE) }
  # robustness removal (H1 condition): share of each TF in the top 100 of V2 and of local; the TF with the largest share in either; drop every pair with that TF as an endpoint
  sh <- sapply(c("V2", "local"), function(a) v2e_topshare(ev[[a]], i, j, u$tfs)); mx <- apply(sh, 1, max); b <- which(mx == max(mx)); bb <- b[1L]; tf <- u$tfs[bb]
  wr <- as.numeric(i != tf & j != tf); fr <- vapply(B$PP, function(p) wap(p, wr), 0)
  RB[[length(RB) + 1L]] <- data.frame(dataset = ds, truth = tr, universe = un, removed_tf = K$genes[tf], share_top100_V2 = sh[bb, "V2"], share_top100_local = sh[bb, "local"], n_tied_at_max = length(b),
    tied_tfs = paste(K$genes[u$tfs[b]], collapse = ";"), pairs_dropped = sum(wr == 0), pos_dropped = sum(y[wr == 0]), V2_after = fr[["V2"]], local_after = fr[["local"]], CLR_after = fr[["CLR"]],
    V2_over_local_before = B$full[["V2"]] / B$full[["local"]], V2_over_local_after = fr[["V2"]] / fr[["local"]], V2_over_local_after_block_only = B$loto[bb, "V2"] / B$loto[bb, "local"], stringsAsFactors = FALSE)
  say(sprintf("%s %s: %s; V2/local %.3f [%.3f, %.3f]; removal of %s -> %.3f (%.0f s)", tr, un, paste(sprintf("%s %.3f", ARMS, B$full[ARMS]), collapse = ", "), B$full[["V2"]] / B$full[["local"]],
    stats::quantile(B$boot["V2", ] / B$boot["local", ], .025), stats::quantile(B$boot["V2", ] / B$boot["local", ], .975), K$genes[tf], fr[["V2"]] / fr[["local"]], as.numeric(difftime(Sys.time(), t1, units = "secs"))))
  rm(B); invisible(gc(verbose = FALSE)) }
W(do.call(rbind, AV), "arm_values"); W(do.call(rbind, RR), "ratios"); W(do.call(rbind, LO), "loto"); W(do.call(rbind, RB), "robustness")
say(sprintf("done: %.0f s, peak RSS %.2f GB", as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
