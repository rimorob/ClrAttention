#!/usr/bin/env Rscript
# Regulator overlap (docs/plans/heldout_battery_overlap_addendum.md): pooled power of the organism and mammalian strata with regulator-block noise inflated for overlapping regulators.
# SENSITIVITY analysis alongside the numbers of results/battery_power (same code path: top of analysis/battery_power/bpw_sim.R evaluated unchanged; same tau levels, same effects,
# same profile noise, same 100,000 draws).  Only the regulator-block noise changes:
#   standard deviation of a dataset's log ratio, regulator part = (spent median sd x sqrt(N), per contrast) x inflation / sqrt(N planned)
#   inflation = measured ratio (cluster bootstrap standard error / regulator bootstrap standard error on the spent datasets of the data type, per contrast), or
#   a planned dataset with an effective N of its own (Arabidopsis) enters with N = effective N and no further inflation.
# Spent data and counts only. No B. subtilis file, no battery truth scored, no method run on a new organism.
#   Run: nice -n 19 Rscript analysis/battery_overlap/bo_power.R
root <- "/home/boris/Projects/ClrAttention"; setwd(root)
load(file.path(root, "results/battery_power/inputs.RData"))
src <- readLines(file.path(root, "analysis/battery_power/bpw_sim.R")); stop_at <- grep("^## ---------------- \\(A\\)", src)[1] - 1; eval(parse(text = src[1:stop_at]))
out <- file.path(root, "results/battery_overlap")   # (bpw_sim.R above also sets `out`)
SI <- readRDS(file.path(out, "scenario_inputs.rds")); T <- SI$T
set.seed(20261224); NSIM <- 100000
## ---- override: regulator-block noise with a per-contrast inflation factor (columns infl1, infl2 of the design; default 1) ------------------------------------------
dcov <- function(noise, n, N, prof = "median", mode = "pref", flat = FALSE, truth_stat = "median", infl = c(1, 1)) {
  sp <- prof_sd_type(noise, n, mode, prof, flat); st <- truth_sd1(noise, truth_stat) * infl / sqrt(N)
  rp <- prof_cor[[noise]]; rt <- truth_cor[[noise]]
  cv <- function(s, r) matrix(c(s[1]^2, r * s[1] * s[2], r * s[1] * s[2], s[2]^2), 2)
  list(prof = cv(sp, rp), truth = cv(st, rt), sp = sp, st = st) }
simulate <- function(des, noise, tau, effect, nsim = NSIM, prof = "median", mode = "pref", flat = FALSE, truth_stat = "median") {
  k <- nrow(des); Y <- array(0, c(nsim, k, 2)); Vc <- matrix(0, k, 2); Vr <- matrix(0, k, 2)
  for (i in 1:k) {
    infl <- if (!is.null(des$infl1)) c(des$infl1[i], des$infl2[i]) else c(1, 1)
    cv <- dcov(noise, des$n[i], des$N[i], prof, mode, flat, truth_stat, infl)
    S <- cv$prof + cv$truth; L <- t(chol(S)); e <- matrix(rnorm(nsim * 2), nsim, 2) %*% t(L)
    zi <- matrix(rnorm(nsim * 2), nsim, 2); het <- cbind(zi[, 1], rho_tau * zi[, 1] + sqrt(1 - rho_tau^2) * zi[, 2])
    Y[, i, ] <- sweep(het, 2, tau, "*") + e + rep(1, nsim) %o% effect[i, ]
    Vc[i, ] <- diag(S); Vr[i, ] <- diag(cv$truth) }
  list(Y = Y, Vc = Vc, Vr = Vr, k = k) }
eff_for <- function(des, efftype) cbind(sapply(des$n, function(n) eff_type(efftype, n)[1]), sapply(des$n, function(n) eff_type(efftype, n)[2]))
tau_spent <- c(sp$tau_boot_plus_profile[1], sp$tau_boot_plus_profile[2]); tau_levels <- list(tau0 = c(0, 0), tau_spent = tau_spent, tau_2x_spent = 2 * tau_spent)
## ---- measured ratios (per contrast) ------------------------------------------------------------------------------------------------------------------------------
pri <- T[T$contrast %in% c("A1 vs A3", "A5 vs A3"), ]
Rtype <- function(ty) sapply(c("A1 vs A3", "A5 vs A3"), function(cc) median(pri$ratio_primary[pri$type == ty & pri$contrast == cc]))
Rmax <- sapply(c("A1 vs A3", "A5 vs A3"), function(cc) max(pri$ratio_primary[pri$contrast == cc]))
R_gd <- pmax(1, Rtype("growth/deletion")); R_pb <- pmax(1, Rtype("pseudobulk"))   # a measured ratio below 1 is not used to shrink the noise
 names(R_gd) <- names(R_pb) <- names(Rmax) <- c("unit", "local")
cat("measured ratio, growth/deletion median:", round(R_gd, 3), "; pseudobulk median:", round(R_pb, 3), "; maximum over six:", round(Rmax, 3), "\n")
NE <- SI$neff_ath; cat("Arabidopsis effective N:", paste(names(NE), round(NE, 1), collapse = "; "), "; chosen measure:", SI$best, "\n")
D <- function(name, n, N, r = c(1, 1)) data.frame(name = name, n = n, N = N, infl1 = r[1], infl2 = r[2])
org <- function(a_N, r = c(1, 1), ath_r = c(1, 1)) rbind(D("M. tuberculosis (union)", 647, 194, r), D("P. aeruginosa", 1051, 170, r), D("Arabidopsis", 915, a_N, ath_r))
mam <- function(r = c(1, 1)) rbind(D("CD4 T cells", 577, 200, r), D("GEUVADIS", 462, 156, r), D("Mouse embryonic stem cells", 185, 200, r))
scen <- list(
  list(id = "organism_as_published", st = "organism", des = org(300), note = "N as in the power addendum (Arabidopsis 300), no overlap correction"),
  list(id = "organism_Arabidopsis_345_no_overlap", st = "organism", des = org(345), note = "Arabidopsis counted as 345 independent regulators"),
  list(id = sprintf("organism_measured_ratio_Arabidopsis_effective_N_%s", SI$best), st = "organism", des = org(NE[[SI$best]], R_gd), chosen = TRUE,
       note = sprintf("M. tuberculosis and P. aeruginosa inflated by the spent ratio; Arabidopsis at the effective N of the best predictor (%s: %.0f)", SI$best, NE[[SI$best]])))
for (m in setdiff(c("design_effect", "design_effect_chance_corrected", "eigenvalue", "cluster_J0.25"), SI$best))
  scen[[length(scen) + 1]] <- list(id = paste0("organism_measured_ratio_Arabidopsis_effective_N_", m), st = "organism", des = org(NE[[m]], R_gd), note = sprintf("as above, Arabidopsis effective N by %s (%.0f)", m, NE[[m]]))
scen <- c(scen, list(
  list(id = "organism_measured_ratio_Arabidopsis_43_families", st = "organism", des = org(43, R_gd), note = "M. tuberculosis and P. aeruginosa inflated by the spent ratio; Arabidopsis counted as its 43 families"),
  list(id = "organism_worst_spent_ratio_Arabidopsis_43_families", st = "organism", des = org(43, Rmax), note = "all inflated by the largest spent ratio; Arabidopsis 43 families"),
  # stress cases for the two organisms whose truth files are not in the repository: they overlap as heavily as Arabidopsis (effective N / N = the Arabidopsis cluster-count share)
  list(id = "organism_P_aeruginosa_and_Arabidopsis_overlap_heavily", st = "organism", des = rbind(D("M. tuberculosis (union)", 647, 194, R_gd), D("P. aeruginosa", 1051, 170 * NE[["cluster_J0.25"]] / 345), D("Arabidopsis", 915, NE[["cluster_J0.25"]])),
       note = "P. aeruginosa at the Arabidopsis effective-N share (0.38), M. tuberculosis at the spent ratio, Arabidopsis cluster-count effective N"),
  list(id = "organism_all_three_overlap_heavily", st = "organism", des = rbind(D("M. tuberculosis (union)", 647, 194 * NE[["cluster_J0.25"]] / 345), D("P. aeruginosa", 1051, 170 * NE[["cluster_J0.25"]] / 345), D("Arabidopsis", 915, NE[["cluster_J0.25"]])),
       note = "all three at the Arabidopsis effective-N share (0.38)"),
  list(id = "mammalian_as_published", st = "mammalian", des = mam(), note = "N as in the power addendum, no overlap correction"),
  list(id = "mammalian_measured_ratio", st = "mammalian", des = mam(R_pb), note = "all three inflated by the spent pseudobulk-type ratio"),
  list(id = "mammalian_worst_spent_ratio", st = "mammalian", des = mam(Rmax), note = "all three inflated by the largest spent ratio")))
## k = 2: every pair of the planned organism trio, for the published, chosen-measure and 43-family scenarios
pair_scen <- list()
for (s in scen) if (s$st == "organism" && (s$id %in% c("organism_as_published", "organism_measured_ratio_Arabidopsis_43_families") || isTRUE(s$chosen))) for (pr in combn(3, 2, simplify = FALSE))
  pair_scen[[length(pair_scen) + 1]] <- list(id = paste0(s$id, " | pair ", paste(substr(s$des$name[pr], 1, 6), collapse = "+")), st = "organism", des = s$des[pr, ], note = paste(s$note, "(k = 2)"))
scen <- c(scen, pair_scen)
holm2 <- holm2_adj
rows <- list()
for (s in scen) for (tn in names(tau_levels)) {
  des <- s$des; k <- nrow(des); noise <- if (s$st == "organism") "growth/deletion" else "pseudobulk"; tau <- tau_levels[[tn]]
  S0 <- simulate(des, noise, tau, matrix(0, k, 2)); A <- analyse(S0, "combined", "hksj"); tcA <- qt(0.95, k - 1); tcH <- qt(0.975, k - 1)
  for (efftype in c("growth/deletion", "pseudobulk")) {
    E <- eff_for(des, efftype); S1 <- simulate(des, noise, tau, E); A1 <- analyse(S1, "combined", "hksj"); p1 <- A1$res[[1]]$p_better; p2 <- A1$res[[2]]$p_better; hz <- holm2(p1, p2)
    for (c in 1:2) {
      r <- A$res[[c]]; q <- function(tc) unname(quantile(tc * r$se - r$mu, 0.8))
      rows[[length(rows) + 1]] <- data.frame(scenario = s$id, stratum = s$st, k = k, tau = tn, tau_value = tau[c], contrast = cn[c], effect_type = efftype, effect_mean = mean(E[, c]),
        regulator_sd_per_dataset = paste(round(sapply(1:k, function(i) dcov(noise, des$n[i], des$N[i], infl = c(des$infl1[i], des$infl2[i]))$st[c]), 3), collapse = "/"),
        pooled_se_oracle = sqrt(1 / sum(1 / (S0$Vc[, c] + tau[c]^2))), mdd_one_sided_0.05 = q(tcA), mdd_holm_over_2 = q(tcH),
        power_holm_over_2 = mean(hz[[c]] < 0.05), power_fixed_sequence = if (c == 1) mean(p1 < 0.05) else mean(p1 < 0.05 & p2 < 0.05), power_single_primary_0.05 = mean(A1$res[[c]]$p_better < 0.05),
        note = s$note) } }
  cat(sprintf("%-95s %-13s done\n", s$id, tn)) }
res <- do.call(rbind, rows); write.csv(res, file.path(out, "power_with_overlap.csv"), row.names = FALSE)
cat("done\n")
