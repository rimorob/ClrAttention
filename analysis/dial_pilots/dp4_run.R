#!/usr/bin/env Rscript
# Pilot 4, one simulated compendium: --n 466|2198 --seed 1..10 [--threads 2] [--tag _smoke]. Writes results/dial_pilots/cache/p4_n<n>_s<NN>.csv (long: operator x read-out).
# Spec: analysis/dial_pilots/sim_spec.md. Run only after the spec commit and the scorer gate (dp4_gate.R).
suppressPackageStartupMessages(source("analysis/dial_pilots/dp4_lib.R"))
O <- gl_options(commandArgs(TRUE), list(n = 466L, seed = 1L, threads = 2L, tag = "")); stopifnot(O$n %in% DP4$ns, O$seed %in% DP4$seeds)
dir.create("results/dial_pilots/cache", recursive = TRUE, showWarnings = FALSE)
say <- gl_say(sprintf("results/dial_pilots/cache/p4_n%d_s%02d%s.log", O$n, O$seed, O$tag)); T0 <- Sys.time()
r <- dp4_unit(O$n, O$seed, O$threads, say); r$wall_s <- as.numeric(difftime(Sys.time(), T0, units = "secs")); r$peak_rss_gb <- gl_vmhwm_gb()
gl_wcsv(r, sprintf("results/dial_pilots/cache/p4_n%d_s%02d%s.csv", O$n, O$seed, O$tag)); say(sprintf("done: %.0f s, peak RSS %.2f GB", r$wall_s[1], r$peak_rss_gb[1]))
