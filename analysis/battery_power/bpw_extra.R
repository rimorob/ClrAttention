# Extra checks for the battery power: (1) profile-noise model fit against the observed learning-curve spreads,
# (2) truth-noise and combined pessimistic sensitivity, (3) alternative decision rules at k = 3.
# Re-uses the function definitions at the top of bpw_sim.R.  Run: nice -n 19 Rscript analysis/battery_power/bpw_extra.R
root <- "/home/boris/Projects/ClrAttention"; out <- file.path(root, "results/battery_power")
src <- readLines(file.path(root, "analysis/battery_power/bpw_sim.R"))
stop_at <- grep("^## ---------------- \\(A\\)", src)[1] - 1
eval(parse(text = src[1:stop_at]))
set.seed(20261223); NSIM <- 100000

## (1) fit check: observed finite-pool-corrected sd of the replicates against the fitted curve
fc <- NULL
for (d in dsets) { k <- pref_kind(d)
  for (n in sizes) { m <- reps_contrast(d, k, n); if (is.null(m)) next; fpc <- 1 / (1 - n / full_n[[d]]); if (fpc > 4) next
    for (j in 1:2) fc <- rbind(fc, data.frame(dataset = d, type = dtype[[d]], kind = k, n = n, contrast = cn[j],
        sd_observed_corrected = sd(m[, j]) * sqrt(fpc), sd_fitted = sqrt(prof_var(d, j, n)))) } }
fc$ratio <- fc$sd_observed_corrected / fc$sd_fitted
write.csv(fc, file.path(out, "profile_noise_fit_check.csv"), row.names = FALSE)

## (2) sensitivity: truth noise at the lowest / highest spent dataset of the type, and both noises pessimistic
eff_for <- function(des, efftype) cbind(sapply(des$n, function(n) eff_type(efftype, n)[1]), sapply(des$n, function(n) eff_type(efftype, n)[2]))
tau_spent <- c(sp$tau_boot_plus_profile[1], sp$tau_boot_plus_profile[2])
sens <- list()
runs <- list(list(tag = "regulator-block noise at the lowest spent dataset of the type", prof = "median", ts = "min"),
             list(tag = "regulator-block noise at the highest spent dataset of the type", prof = "median", ts = "max"),
             list(tag = "both noises at the highest spent dataset of the type", prof = "max", ts = "max"),
             list(tag = "both noises at the lowest spent dataset of the type", prof = "min", ts = "min"))
for (st in c("organism", "mammalian")) for (rn in runs) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise; ef <- if (st == "organism") "growth/deletion" else "pseudobulk"
  for (tm in c(1, 2)) { tau <- tm * tau_spent
    S0 <- simulate(des, noise, tau, matrix(0, 3, 2), prof = rn$prof, truth_stat = rn$ts); A <- analyse(S0)
    S1 <- simulate(des, noise, tau, eff_for(des, ef), prof = rn$prof, truth_stat = rn$ts); A1 <- analyse(S1)
    hz <- holm2_adj(A1$res[[1]]$p_better, A1$res[[2]]$p_better)
    for (c in 1:2) sens[[length(sens) + 1]] <- data.frame(stratum = st, assumption = rn$tag, tau = paste0(tm, "x spent"), contrast = cn[c],
      mdd_one_sided_0.05 = unname(quantile(qt(0.95, 2) * A$res[[c]]$se - A$res[[c]]$mu, 0.8)),
      power_spent_advantage_holm = mean(hz[[c]] < 0.05), power_spent_advantage_single = mean(A1$res[[c]]$p_better < 0.05), effect_type_assumed = ef) } }
write.csv(do.call(rbind, sens), file.path(out, "sensitivity_noise_extremes_k3.csv"), row.names = FALSE)

## (3) alternative decision rules at planned k = 3
alt <- list()
for (st in c("organism", "mammalian")) for (tn_ in names(tau_levels)) for (ef in c("growth/deletion", "pseudobulk")) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise
  S <- simulate(des, noise, tau_levels[[tn_]], eff_for(des, ef)); A <- analyse(S)
  p1 <- A$res[[1]]$p_better; p2 <- A$res[[2]]$p_better; h <- holm2_adj(p1, p2)
  alt[[length(alt) + 1]] <- data.frame(stratum = st, tau = tn_, effect_type = ef,
    holm_unit_temperature = mean(h$p1 < 0.05), holm_local_symlog = mean(h$p2 < 0.05),
    holm_either = mean(h$p1 < 0.05 | h$p2 < 0.05), holm_both = mean(h$p1 < 0.05 & h$p2 < 0.05),
    each_at_0.05_unit_temperature = mean(p1 < 0.05), each_at_0.05_local_symlog = mean(p2 < 0.05),
    both_each_at_0.05 = mean(p1 < 0.05 & p2 < 0.05), unit_temperature_only_primary_0.05 = mean(p1 < 0.05)) }
write.csv(do.call(rbind, alt), file.path(out, "alternative_decision_rules_k3.csv"), row.names = FALSE)
cat("done\n")
