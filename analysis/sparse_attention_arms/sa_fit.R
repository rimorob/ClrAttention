#!/usr/bin/env Rscript
# Fit stage (truth-free): mutual-information matrix and registered clipped Stouffer scores of the observed data (perm 0) or of held-out permuted matrices (each gene's profile
# permuted across experiments, seed ED$seed + 7000 + p, as part 4 / gt_edges), cached for the weights and scoring stages. Must be a separate process from any forking stage
# (forking after clr's estimate_mi deadlocks the children). rho_hat (observed only) = correlation of z_ij and z_ji, as nsp4_run.R.
#   Rscript analysis/sparse_attention_arms/sa_fit.R --ds m3d|ecomac|k562|hepg2 --perms 0|1:10 [--threads 4]
suppressPackageStartupMessages(source("analysis/sparse_attention_arms/sa_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", perms = "0", threads = 4L)); ds <- O$ds; stopifnot(ds %in% c("m3d", "ecomac", "k562", "hepg2"))
dir.create(SA$cache, recursive = TRUE, showWarnings = FALSE); say <- gl_say(file.path(SA$out, sprintf("fit_%s.log", ds))); T0 <- Sys.time()
ps <- eval(parse(text = O$perms)); human <- ds %in% c("k562", "hepg2")
X <- if (human) wl_load(ds)$X else sa_load_X(ds); G <- nrow(X); say(sprintf("%s: %d genes x %d experiments; perms %s", ds, G, ncol(X), O$perms))
for (p in ps) { t0 <- Sys.time(); Xp <- if (p == 0L) X else ad_permute_genes(X, ED$seed + 7000L + p)
  f <- ad_fit(Xp, O$threads); MI <- f$mi; C <- f$clr_scores; f$release(); rm(f); invisible(gc(verbose = FALSE)); chk <- NA_real_; rho <- NA_real_
  if (p == 0L) { Z <- zmat(MI); Zc <- pmax(Z, 0); S0 <- (Zc + t(Zc)) / sqrt(2); diag(S0) <- 0; Cc <- C; diag(Cc) <- 0; chk <- max(abs(S0 - Cc)); rm(S0, Cc, Zc)
    ut <- upper.tri(Z); a <- Z[ut]; b <- t(Z)[ut]; ok <- is.finite(a) & is.finite(b); rho <- stats::cor(a[ok], b[ok]); rm(Z, a, b, ut)
    say(sprintf("rho_hat = %.6f; max |recomputed clipped s - clr_scores| = %.3g", rho, chk)); stopifnot(chk <= 1e-9) }
  saveRDS(list(ds = ds, p = p, G = G, genes = rownames(X), MI = MI, C = C, rho_hat = rho, chk_s = chk), sa_cache("fit", ds, p), compress = FALSE)
  say(sprintf("perm %d fitted and cached (%.0f s); peak RSS %.2f GB", p, as.numeric(difftime(Sys.time(), t0, units = "secs")), gl_vmhwm_gb())); rm(MI, C, Xp); invisible(gc(verbose = FALSE)) }
say(sprintf("done: %.0f s", as.numeric(difftime(Sys.time(), T0, units = "secs"))))
