#!/usr/bin/env Rscript
# Pilot 3, one permuted control: --ds m3d|ecomac --p 1..20 [--threads 2] [--tag _smoke]
# Control p = the real matrix with every gene's values permuted across experiments independently (ad_permute_genes, seed p). Full pipeline: mutual information, clipped Stouffer score
# (ad_fit), registered operator (keff 10, cap 50, clipped score; ad_P_from_fit), symmetrised operator (ad_Psym), top DP$kvals_null eigenvalues (ad_eigs; the largest is the trivial 1),
# and the mean effective partners at tau = 1 (dp_eff1). The edge and the "no structure" flag are decided in dp3_assemble.R from the 20 controls (log.md, written before any control).
suppressPackageStartupMessages(source("analysis/dial_pilots/dp_lib.R"))
O <- gl_options(commandArgs(TRUE), list(ds = "", p = 1L, threads = 2L, tag = "")); ds <- O$ds; p <- O$p
say <- gl_say(file.path(DP$cache, sprintf("p3_%s_p%02d%s.log", ds, p, O$tag))); T0 <- Sys.time()
X <- dp_matrix(ds); say(sprintf("%s control %d: %d genes x %d experiments", ds, p, nrow(X), ncol(X)))
f <- ad_fit(ad_permute_genes(X, p), O$threads); C <- f$clr_scores; eff <- dp_eff1(C); rm(C)
v <- ad_eigs(ad_Psym(ad_P_from_fit(f, ED$keff, cap = ED$cap, clipS = TRUE)), DP$kvals_null)$values; f$release(); rm(f)
r <- data.frame(dataset = ds, control = p, rank = seq_along(v), eigenvalue = v, eff1 = eff, stringsAsFactors = FALSE)
dp_wcsv(r, file.path(DP$cache, sprintf("p3_%s_p%02d%s.csv", ds, p, O$tag)))
say(sprintf("trivial eigenvalue %.10f, lambda2 %.6f, lambda3 %.6f, mean effective partners at tau 1: %.4f; %.0f s, peak RSS %.2f GB", v[1], v[2], v[3], eff, as.numeric(difftime(Sys.time(), T0, units = "secs")), gl_vmhwm_gb()))
