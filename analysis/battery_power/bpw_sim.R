# Held-out battery power with profile + regulator-block noise, random-effects pooling by REML with the
# Hartung-Knapp-Sidik-Jonkman (HKSJ) interval.  Spent data only (inputs from bpw_inputs.R).  No B. subtilis file read.
# Run: nice -n 19 Rscript analysis/battery_power/bpw_sim.R
root <- "/home/boris/Projects/ClrAttention"
out  <- file.path(root, "results/battery_power")
load(file.path(out, "inputs.RData"))
set.seed(20261222)
NSIM <- 100000
ZA <- qnorm(0.95); Z80 <- qnorm(0.80)

## ---------------- designs ----------------------------------------------------------------------
D <- function(name, n, N) data.frame(name = name, n = n, N = N)
planned <- list(
  organism = list(noise = "growth/deletion",
    ds = rbind(D("M. tuberculosis (both truths, union bootstrap)", 647, 194), D("P. aeruginosa", 1051, 170), D("Arabidopsis (stricter rule, N assumed)", 915, 300))),
  mammalian = list(noise = "pseudobulk",
    ds = rbind(D("CD4 T-cell Perturb-seq (CollecTRI)", 577, 200), D("GEUVADIS (binding)", 462, 156), D("Mouse embryonic stem cells", 185, 200))))
generic_unit <- list(organism = c(n = 915, N = 194), mammalian = c(n = 462, N = 200))

# per-dataset 2x2 covariance of (unit temperature / CLR, local symlog / CLR): profile + regulator-block parts
dcov <- function(noise, n, N, prof = "median", mode = "pref", flat = FALSE, truth_stat = "median") {
  sp <- prof_sd_type(noise, n, mode, prof, flat); st <- truth_sd1(noise, truth_stat) / sqrt(N)
  rp <- prof_cor[[noise]]; rt <- truth_cor[[noise]]
  cv <- function(s, r) matrix(c(s[1]^2, r * s[1] * s[2], r * s[1] * s[2], s[2]^2), 2)
  list(prof = cv(sp, rp), truth = cv(st, rt), sp = sp, st = st)
}

## ---------------- vectorised REML / HKSJ ---------------------------------------------------------
reml_vec <- function(Y, V) {        # Y: nsim x k, V: k vector or nsim x k; returns tau^2 per row
  nsim <- nrow(Y); k <- ncol(Y); if (is.null(dim(V))) V <- matrix(V, nsim, k, byrow = TRUE)
  g <- function(t2) { W <- 1 / (V + t2); sW <- rowSums(W); mu <- rowSums(W * Y) / sW
    rowSums(W^2 * (Y - mu)^2) - sW + rowSums(W^2) / sW }
  lo <- rep(0, nsim); hi <- rep(10, nsim); zero <- g(rep(0, nsim)) <= 0
  for (it in 1:50) { mid <- (lo + hi) / 2; up <- g(mid) > 0; lo <- ifelse(up, mid, lo); hi <- ifelse(up, hi, mid) }
  ifelse(zero, 0, (lo + hi) / 2)
}
pool <- function(Y, V) {
  k <- ncol(Y); if (is.null(dim(V))) V <- matrix(V, nrow(Y), k, byrow = TRUE)
  t2 <- reml_vec(Y, V); W <- 1 / (V + t2); sW <- rowSums(W); mu <- rowSums(W * Y) / sW
  q <- rowSums(W * (Y - mu)^2) / (k - 1)
  list(mu = mu, se_wald = sqrt(1 / sW), se_hksj = sqrt(q / sW), se_mod = sqrt(pmax(q, 1) / sW), tau2 = t2, q = q)
}

## ---------------- simulate one design -----------------------------------------------------------
# design: data.frame(n, N), noise type; tau: 2-vector (unit, local), tau_cor between contrasts; effect: k x 2 matrix of true means
simulate <- function(des, noise, tau, effect, nsim = NSIM, prof = "median", mode = "pref", flat = FALSE, truth_stat = "median") {
  k <- nrow(des); Y <- array(0, c(nsim, k, 2)); Vc <- matrix(0, k, 2); Vr <- matrix(0, k, 2)
  zt <- matrix(rnorm(nsim * 2), nsim, 2)
  for (i in 1:k) {
    cv <- dcov(noise, des$n[i], des$N[i], prof, mode, flat, truth_stat)
    S <- cv$prof + cv$truth; L <- t(chol(S)); e <- matrix(rnorm(nsim * 2), nsim, 2) %*% t(L)
    zi <- matrix(rnorm(nsim * 2), nsim, 2); het <- cbind(zi[, 1], rho_tau * zi[, 1] + sqrt(1 - rho_tau^2) * zi[, 2])
    Y[, i, ] <- sweep(het, 2, tau, "*") + sweep(e, 2, 0, "+") + rep(1, nsim) %o% effect[i, ]
    Vc[i, ] <- diag(S); Vr[i, ] <- diag(cv$truth)
  }
  list(Y = Y, Vc = Vc, Vr = Vr, k = k)
}
holm2_adj <- function(p1, p2) { m <- pmin(p1, p2); a_m <- pmin(1, 2 * m); a_o <- pmax(a_m, pmin(1, pmax(p1, p2)))
  list(p1 = ifelse(p1 <= p2, a_m, a_o), p2 = ifelse(p2 < p1, a_m, a_o)) }

analyse <- function(S, variance = c("combined", "regulator_only"), hksj = c("hksj", "modified")) {
  variance <- match.arg(variance); hksj <- match.arg(hksj); k <- S$k; V <- if (variance == "combined") S$Vc else S$Vr
  res <- list()
  for (c in 1:2) {
    P <- pool(S$Y[, , c], V[, c]); se <- if (hksj == "hksj") P$se_hksj else P$se_mod
    t <- P$mu / se; res[[c]] <- list(mu = P$mu, se = se, t = t, p_better = 1 - pt(t, k - 1), p_worse = pt(t, k - 1), tau2 = P$tau2, se_wald = P$se_wald)
  }
  # per-dataset one-sided p that CLR is better (primary below zero): z-test with the stated within variance
  dz <- lapply(1:2, function(c) pnorm(sweep(S$Y[, , c], 2, sqrt(V[, c]), "/")))
  list(res = res, dz = dz)
}

## ---------------- tau scenarios -------------------------------------------------------------------
tau_spent <- c(sp$tau_boot_plus_profile[1], sp$tau_boot_plus_profile[2])    # unit temperature, local symlog
tau_levels <- list(tau0 = c(0, 0), tau_spent = tau_spent, tau_2x_spent = 2 * tau_spent)

## ---------------- (A) size and coverage of the pooled test and HKSJ interval at k = 3 -------------------
cov_rows <- list()
for (st in names(planned)) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise
  for (tn in names(tau_levels)) {
    S <- simulate(des, noise, tau_levels[[tn]], matrix(0, nrow(des), 2))
    for (variance in c("regulator_only", "combined")) for (hk in c("hksj", "modified")) {
      A <- analyse(S, variance = variance, hksj = hk)
      for (c in 1:2) { r <- A$res[[c]]; tc <- qt(0.975, S$k - 1)
        cov_rows[[length(cov_rows) + 1]] <- data.frame(stratum = st, k = S$k, tau = tn, tau_value = tau_levels[[tn]][c],
          contrast = cn[c], within_variance = variance, interval = hk,
          coverage_95 = mean(abs(r$mu) < tc * r$se), size_one_sided_0.05 = mean(r$p_better < 0.05),
          size_holm_over_2 = mean(holm2_adj(A$res[[1]]$p_better, A$res[[2]]$p_better)[[c]] < 0.05),
          median_halfwidth_95 = median(tc * r$se)) }
    }
    # plain REML Wald z interval (no HKSJ), combined variance
    for (c in 1:2) { P <- pool(S$Y[, , c], S$Vc[, c])
      cov_rows[[length(cov_rows) + 1]] <- data.frame(stratum = st, k = S$k, tau = tn, tau_value = tau_levels[[tn]][c], contrast = cn[c],
        within_variance = "combined", interval = "REML Wald z", coverage_95 = mean(abs(P$mu) < 1.96 * P$se_wald),
        size_one_sided_0.05 = mean(P$mu / P$se_wald > ZA), size_holm_over_2 = NA, median_halfwidth_95 = median(1.96 * P$se_wald)) }
  }
}
cov_tab <- do.call(rbind, cov_rows); write.csv(cov_tab, file.path(out, "hksj_coverage_k3.csv"), row.names = FALSE)

## ---------------- (B) pooled standard error, minimum detectable difference, power: generic k and planned k --------
# MDD trick: with all true effects equal to theta, REML tau, HKSJ se and the weights do not depend on theta; the pooled mean shifts by theta.
# power(theta) = P(mu0 + theta > tcrit * se)  =>  theta_MDD = 80th percentile of (tcrit * se - mu0).
oracle_se <- function(S, c, tau) sqrt(1 / sum(1 / (S$Vc[, c] + tau[c]^2)))
design_list <- list()
for (st in names(planned)) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise; g <- generic_unit[[st]]
  for (k in 2:5) design_list[[length(design_list) + 1]] <- list(stratum = st, label = sprintf("generic, %d copies of n = %d, N = %d", k, g[["n"]], g[["N"]]),
        des = data.frame(name = paste0("generic", 1:k), n = g[["n"]], N = g[["N"]]), noise = noise, kind = "generic")
  design_list[[length(design_list) + 1]] <- list(stratum = st, label = "planned, all three", des = des, noise = noise, kind = "planned")
  for (pr in combn(3, 2, simplify = FALSE))
    design_list[[length(design_list) + 1]] <- list(stratum = st, label = paste("planned pair:", paste(substr(des$name[pr], 1, 14), collapse = " + ")), des = des[pr, ], noise = noise, kind = "planned_pair")
}
eff_for <- function(des, efftype) cbind(sapply(des$n, function(n) eff_type(efftype, n)[1]), sapply(des$n, function(n) eff_type(efftype, n)[2]))

pow_rows <- list(); mdd_rows <- list()
for (dl in design_list) for (tn in names(tau_levels)) {
  tau <- tau_levels[[tn]]; des <- dl$des; k <- nrow(des)
  S0 <- simulate(des, dl$noise, tau, matrix(0, k, 2))
  A <- analyse(S0, variance = "combined", hksj = "hksj"); Ad <- analyse(S0, variance = "regulator_only", hksj = "hksj")
  tcA <- qt(0.95, k - 1); tcH <- qt(0.975, k - 1)
  for (c in 1:2) {
    r <- A$res[[c]]; rd <- Ad$res[[c]]
    q <- function(tc, rr) unname(quantile(tc * rr$se - rr$mu, 0.8))
    mdd_rows[[length(mdd_rows) + 1]] <- data.frame(stratum = dl$stratum, design = dl$label, kind = dl$kind, k = k, tau = tn, tau_value = tau[c], contrast = cn[c],
      pooled_se_oracle = oracle_se(S0, c, tau), pooled_se_hksj_median = median(r$se),
      mdd_one_sided_0.05 = q(tcA, r), mdd_holm_over_2 = q(tcH, r),
      mdd_as_drafted_regulator_only_variance_0.05 = q(tcA, rd),
      mdd_formula_draft_style = (tcA + Z80) * oracle_se(S0, c, tau))
  }
  # power to detect the spent advantage, separately by data type
  for (efftype in c("growth/deletion", "pseudobulk")) {
    E <- eff_for(des, efftype); S1 <- simulate(des, dl$noise, tau, E)
    A1 <- analyse(S1, variance = "combined", hksj = "hksj"); Ad1 <- analyse(S1, variance = "regulator_only", hksj = "hksj")
    hz <- holm2_adj(A1$res[[1]]$p_better, A1$res[[2]]$p_better); hzd <- holm2_adj(Ad1$res[[1]]$p_better, Ad1$res[[2]]$p_better)
    for (c in 1:2) {
      wc <- 1 / S1$Vc[, c]; zfix <- colSums(t(S1$Y[, , c]) * wc) / sum(wc) * sqrt(sum(wc))
      pow_rows[[length(pow_rows) + 1]] <- data.frame(stratum = dl$stratum, design = dl$label, kind = dl$kind, k = k, tau = tn, tau_value = tau[c], contrast = cn[c],
        effect_type = efftype, effect_mean = mean(E[, c]),
        power_holm_over_2 = mean(hz[[c]] < 0.05), power_single_primary_0.05 = mean(A1$res[[c]]$p_better < 0.05),
        power_modified_hksj_0.05 = mean(analyse(S1, "combined", "modified")$res[[c]]$p_better < 0.05),
        power_fixed_effect_z_realised_datasets = mean(zfix > ZA),
        power_as_drafted_regulator_only_holm = mean(hzd[[c]] < 0.05),
        power_as_drafted_regulator_only_single = mean(Ad1$res[[c]]$p_better < 0.05))
    }
  }
}
mdd_tab <- do.call(rbind, mdd_rows); pow_tab <- do.call(rbind, pow_rows)
write.csv(mdd_tab, file.path(out, "pooled_mdd.csv"), row.names = FALSE)
write.csv(pow_tab, file.path(out, "pooled_power_spent_advantage.csv"), row.names = FALSE)

## ---------------- (C) battery-level outcome probabilities, planned k = 3 --------------------------------
lv <- c("pass", "partial", "inconclusive", "fail")
outcomes <- function(S, variance = "combined", fail_rule = c("revised", "drafted")) {
  fail_rule <- match.arg(fail_rule); A <- analyse(S, variance = variance, hksj = "hksj"); k <- S$k
  hp <- holm2_adj(A$res[[1]]$p_better, A$res[[2]]$p_better); hw <- holm2_adj(A$res[[1]]$p_worse, A$res[[2]]$p_worse)
  oc <- matrix("", nrow(S$Y), 2)
  for (c in 1:2) {
    sig <- hp[[c]] < 0.05
    anyworse <- apply(A$dz[[c]], 1, min) <= 0.05 / k     # Holm across datasets rejects at least one iff the smallest p <= 0.05 / k
    fail <- if (fail_rule == "revised") hw[[c]] < 0.05 else (A$res[[c]]$mu <= 0)
    oc[, c] <- ifelse(fail, "fail", ifelse(sig & !anyworse, "pass", ifelse(sig & anyworse, "partial", "inconclusive")))
  }
  battery <- ifelse(oc[, 1] == "pass" & oc[, 2] == "pass", "pass",
             ifelse(oc[, 1] %in% c("pass", "partial") | oc[, 2] %in% c("pass", "partial"), "partial",
             ifelse(oc[, 1] == "fail" | oc[, 2] == "fail", "fail", "inconclusive")))
  list(oc = oc, battery = battery, any_dataset_clr_better = sapply(1:2, function(c) mean(apply(A$dz[[c]], 1, min) <= 0.05 / k)))
}
out_rows <- list()
for (st in names(planned)) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise
  for (tn in names(tau_levels)) for (efftype in c("growth/deletion", "pseudobulk", "none")) {
    E <- if (efftype == "none") matrix(0, 3, 2) else eff_for(des, efftype)
    S <- simulate(des, noise, tau_levels[[tn]], E)
    for (variance in c("combined", "regulator_only")) for (fr in c("revised", "drafted")) {
      o <- outcomes(S, variance, fr)
      for (c in 1:2) out_rows[[length(out_rows) + 1]] <- data.frame(stratum = st, k = 3, tau = tn, effect_type = efftype, within_variance = variance,
          fail_rule = fr, level = cn[c], rbind(setNames(sapply(lv, function(l) mean(o$oc[, c] == l)), lv)),
          p_some_dataset_shows_CLR_better = o$any_dataset_clr_better[c])
      out_rows[[length(out_rows) + 1]] <- data.frame(stratum = st, k = 3, tau = tn, effect_type = efftype, within_variance = variance,
          fail_rule = fr, level = "battery (both co-primaries)", rbind(setNames(sapply(lv, function(l) mean(o$battery == l)), lv)), p_some_dataset_shows_CLR_better = NA)
    }
  }
}
out_tab <- do.call(rbind, out_rows); write.csv(out_tab, file.path(out, "battery_outcome_probabilities_k3.csv"), row.names = FALSE)

## ---------------- (D) per-dataset standard errors and minimum detectable differences -----------------------
dd <- NULL
alld <- rbind(cbind(stratum = "organism", planned$organism$ds, noise = "growth/deletion"),
              cbind(stratum = "mammalian", planned$mammalian$ds, noise = "pseudobulk"))
for (i in 1:nrow(alld)) { cv <- dcov(alld$noise[i], alld$n[i], alld$N[i])
  for (c in 1:2) { sp_ <- cv$sp[c]; st_ <- cv$st[c]; tot <- sqrt(sp_^2 + st_^2)
    dd <- rbind(dd, data.frame(alld[i, c("stratum", "name", "n", "N")], noise_type = alld$noise[i], contrast = cn[c],
      sd_profile = sp_, sd_regulator_blocks = st_, sd_total = tot, mdd_regulator_only = (ZA + Z80) * st_, mdd_total = (ZA + Z80) * tot,
      mdd_total_holm_worst_case = (1.96 + Z80) * tot,
      spent_effect_growth_deletion = eff_type("growth/deletion", alld$n[i])[c], spent_effect_pseudobulk = eff_type("pseudobulk", alld$n[i])[c])) } }
write.csv(dd, file.path(out, "per_dataset_noise_mdd.csv"), row.names = FALSE)

## ---------------- (E) sensitivity of the planned k = 3 designs to profile-noise and N assumptions ---------------
sens <- list()
runs <- list(
  list(tag = "central (median of four, blocked where available)", prof = "median", mode = "pref", flat = FALSE),
  list(tag = "profile noise at the lowest spent dataset", prof = "min", mode = "pref", flat = FALSE),
  list(tag = "profile noise at the highest spent dataset", prof = "max", mode = "pref", flat = FALSE),
  list(tag = "random subsets only (median)", prof = "median", mode = "random", flat = FALSE),
  list(tag = "no further decline beyond largest spent n", prof = "median", mode = "pref", flat = TRUE))
for (st in names(planned)) for (rn in runs) for (tn in c("tau_spent")) {
  des <- planned[[st]]$ds; noise <- planned[[st]]$noise; tau <- tau_levels[[tn]]
  S0 <- simulate(des, noise, tau, matrix(0, 3, 2), prof = rn$prof, mode = rn$mode, flat = rn$flat); A <- analyse(S0)
  efftype <- if (st == "organism") "growth/deletion" else "pseudobulk"
  E <- eff_for(des, efftype); S1 <- simulate(des, noise, tau, E, prof = rn$prof, mode = rn$mode, flat = rn$flat); A1 <- analyse(S1)
  hz <- holm2_adj(A1$res[[1]]$p_better, A1$res[[2]]$p_better)
  for (c in 1:2) sens[[length(sens) + 1]] <- data.frame(stratum = st, assumption = rn$tag, contrast = cn[c], tau = tn,
      mdd_one_sided_0.05 = unname(quantile(qt(0.95, 2) * A$res[[c]]$se - A$res[[c]]$mu, 0.8)),
      power_spent_advantage_holm = mean(hz[[c]] < 0.05), power_spent_advantage_single = mean(A1$res[[c]]$p_better < 0.05),
      effect_type_assumed = efftype)
}
alt <- list(
  list(st = "organism", tag = "Arabidopsis keeps only 100 regulator blocks", mod = function(d) { d$N[3] <- 100; d }),
  list(st = "organism", tag = "P. aeruginosa 140 blocks (reproducibility rule)", mod = function(d) { d$N[2] <- 140; d }),
  list(st = "mammalian", tag = "CD4 T cells with 400 regulator blocks", mod = function(d) { d$N[1] <- 400; d }),
  list(st = "mammalian", tag = "CD4 T cells with 100 pseudobulk units, GEUVADIS 156, mouse 150 blocks", mod = function(d) { d$n[1] <- 300; d$N[3] <- 150; d }))
for (a in alt) {
  des <- a$mod(planned[[a$st]]$ds); noise <- planned[[a$st]]$noise; tau <- tau_levels$tau_spent
  efftype <- if (a$st == "organism") "growth/deletion" else "pseudobulk"
  S0 <- simulate(des, noise, tau, matrix(0, 3, 2)); A <- analyse(S0); E <- eff_for(des, efftype); S1 <- simulate(des, noise, tau, E); A1 <- analyse(S1)
  hz <- holm2_adj(A1$res[[1]]$p_better, A1$res[[2]]$p_better)
  for (c in 1:2) sens[[length(sens) + 1]] <- data.frame(stratum = a$st, assumption = a$tag, contrast = cn[c], tau = "tau_spent",
      mdd_one_sided_0.05 = unname(quantile(qt(0.95, 2) * A$res[[c]]$se - A$res[[c]]$mu, 0.8)),
      power_spent_advantage_holm = mean(hz[[c]] < 0.05), power_spent_advantage_single = mean(A1$res[[c]]$p_better < 0.05), effect_type_assumed = efftype)
}
write.csv(do.call(rbind, sens), file.path(out, "sensitivity_k3.csv"), row.names = FALSE)

## ---------------- (F) validation against the draft's formula (regulator-only noise, N = 150, median sd x sqrt(N) = 1.36, tau^2 = 0.014) ---
v <- function(k) { se1 <- 1.36 / sqrt(150); se <- sqrt((se1^2 + 0.014) / k); c(k = k, mdd = (qt(0.95, k - 1) + Z80) * se) }
write.csv(t(sapply(2:5, v)), file.path(out, "validation_draft_formula.csv"), row.names = FALSE)
cat("done\n")
