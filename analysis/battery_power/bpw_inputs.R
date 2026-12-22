# Held-out battery power with profile noise: inputs from SPENT data only.
# Reads results/learning_curves/subset_scores.csv and results/bridging_check/{boot_*.rds,scores.csv}.
# No B. subtilis file and no new-dataset truth is read.  Writes results/battery_power/inputs.rds + CSVs.
# Run: nice -n 19 Rscript analysis/battery_power/bpw_inputs.R
root <- "/home/boris/Projects/ClrAttention"
out  <- file.path(root, "results/battery_power"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
dsets <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2")
dtype <- c(yeast = "growth/deletion", kemmeren = "growth/deletion", m3d = "growth/deletion",
           ecomac = "growth/deletion", k562 = "pseudobulk", hepg2 = "pseudobulk")
cn <- c("unit_temperature_vs_CLR", "local_symlog_vs_CLR")      # contrasts: log(Q_A1/Q_A3), log(Q_A5/Q_A3)
LOGVAR_BIAS <- 0.1152   # E[log s^2] = log sigma^2 - 0.1152 for 10 replicates (9 df): correct the log-variance regression
FPC_MAX <- 4            # use only sizes with n/N_pool <= 0.75 (finite-pool correction at most 4)

sc <- read.csv(file.path(root, "results/learning_curves/subset_scores.csv"))
sc <- sc[sc$arm %in% c("A1", "A3", "A5"), ]
full_n <- tapply(sc$n[sc$kind == "full"], sc$dataset[sc$kind == "full"], max)

reps_contrast <- function(d, kind, n) {
  x <- sc[sc$dataset == d & sc$kind == kind & sc$n == n, ]
  if (!nrow(x)) return(NULL)
  w <- reshape(x[, c("rep", "arm", "Q")], idvar = "rep", timevar = "arm", direction = "wide")
  cbind(log(w$Q.A1 / w$Q.A3), log(w$Q.A5 / w$Q.A3))
}
pref_kind <- function(d) if (d %in% c("yeast", "m3d", "ecomac")) "blocked" else "random"

## ---- full-size point estimates and regulator-block bootstrap (truth noise) ---------------
truth <- list(); pts <- NULL
for (d in dsets) {
  b <- readRDS(file.path(root, sprintf("results/bridging_check/boot_%s.rds", d)))
  lq <- function(a) log(b$tf[a, ]) + log(b$co[a, ])
  bm <- cbind(lq("A1") - lq("A3"), lq("A5") - lq("A3"))
  N  <- b$truths$tf_n_regulator_blocks
  p1 <- log(prod(b$points$A1[1:2])) - log(prod(b$points$A3[1:2])); p5 <- log(prod(b$points$A5[1:2])) - log(prod(b$points$A3[1:2]))
  truth[[d]] <- list(N = N, cov = cov(bm), sd = apply(bm, 2, sd), cor = cor(bm)[1, 2], B = nrow(bm))
  pts <- rbind(pts, data.frame(dataset = d, type = dtype[[d]], n_full = full_n[[d]], N_blocks = N,
        y1 = p1, y5 = p5, sd_boot1 = truth[[d]]$sd[1], sd_boot5 = truth[[d]]$sd[2], cor_boot = truth[[d]]$cor))
}
rownames(pts) <- NULL
write.csv(pts, file.path(out, "spent_full_size_estimates.csv"), row.names = FALSE)

## ---- profile-noise model: var(n) per dataset and contrast, power law, common slope per type ---
sizes <- c(72, 104, 150, 269, 400, 800, 1500)
fit_rows <- list(); curve <- list(); slopes <- list()
build_model <- function(kindmode) {   # kindmode "pref" (blocked where it exists) or "random"
  dat <- NULL
  for (d in dsets) {
    k <- if (kindmode == "pref") pref_kind(d) else "random"
    for (n in sizes) {
      m <- reps_contrast(d, k, n); if (is.null(m)) next
      fpc <- 1 / (1 - n / full_n[[d]]); if (fpc > FPC_MAX) next
      for (j in 1:2) dat <- rbind(dat, data.frame(dataset = d, type = dtype[[d]], kind = k, contrast = cn[j], n = n,
                      fpc = fpc, v_raw = var(m[, j]), logv = log(var(m[, j]) * fpc) + LOGVAR_BIAS,
                      cor = cor(m[, 1], m[, 2])))
    }
  }
  dat$dc <- paste(dat$dataset, dat$contrast)
  mod <- list(); 
  for (ty in unique(dat$type)) {
    x <- dat[dat$type == ty, ]
    f <- lm(logv ~ 0 + dc + I(log(n)), data = x)
    b <- -unname(coef(f)["I(log(n))"]); a <- coef(f)[grep("^dc", names(coef(f)))]; names(a) <- sub("^dc", "", names(a))
    b_raw <- b
    if (b < 0) { # no decline with n observed (pseudobulk): do not let the variance rise with n; hold it flat at the fitted mean
      b <- 0; a <- tapply(x$logv, x$dc, mean); a <- setNames(as.numeric(a), names(a)) }
    nref <- tapply(x$n, x$dc, max)
    mod[[ty]] <- list(b = b, b_raw = b_raw, a = a, nref = nref, se_b = summary(f)$coef["I(log(n))", 2], x = x)
  }
  list(dat = dat, mod = mod)
}
mods <- list(pref = build_model("pref"), random = build_model("random"))
# variance at n for dataset d, contrast j: fitted below nref, then extrapolated with exponent min(b, 1) (never faster than 1/n),
# or held flat (flat = TRUE) beyond the largest spent n of that dataset
prof_var <- function(d, j, n, mode = "pref", flat = FALSE) {
  M <- mods[[mode]]$mod[[dtype[[d]]]]; key <- paste(d, cn[j])
  a <- M$a[[key]]; nref <- M$nref[[key]]; b <- M$b
  v_ref <- exp(a - b * log(nref))
  ifelse(n <= nref, exp(a - b * log(n)), v_ref * (nref / n)^(if (flat) 0 else min(max(b, 0), 1)))
}
# profile covariance across the two contrasts for a dataset at n; correlation: dataset-type median of replicate correlations (n >= 104)
prof_cor <- sapply(c("growth/deletion", "pseudobulk"), function(ty) {
  x <- mods$pref$dat[mods$pref$dat$type == ty & mods$pref$dat$n >= 104 & mods$pref$dat$contrast == cn[1], ]; median(x$cor) })
prof_sd_type <- function(ty, n, mode = "pref", stat = "median", flat = FALSE) {
  ds <- names(dtype)[dtype == ty]
  s <- sapply(1:2, function(j) { v <- sapply(ds, function(d) sqrt(prof_var(d, j, n, mode, flat)))
        switch(stat, median = median(v), min = min(v), max = max(v)) })
  s
}
slope_tab <- data.frame(type = names(mods$pref$mod), slope_pref = sapply(mods$pref$mod, `[[`, "b"), slope_pref_unconstrained = sapply(mods$pref$mod, `[[`, "b_raw"),
  se_pref = sapply(mods$pref$mod, `[[`, "se_b"), slope_random = sapply(mods$random$mod, `[[`, "b"), slope_random_unconstrained = sapply(mods$random$mod, `[[`, "b_raw"),
  cor_profile_contrasts = prof_cor[names(mods$pref$mod)])
write.csv(slope_tab, file.path(out, "profile_noise_slopes.csv"), row.names = FALSE)

## profile sd table by n for each type and statistic
ngrid <- c(185, 400, 462, 577, 647, 800, 915, 1051)
pn <- NULL
for (ty in c("growth/deletion", "pseudobulk")) for (n in ngrid) for (st in c("median", "min", "max")) for (md in c("pref", "random")) for (fl in c(FALSE, TRUE)) {
  s <- prof_sd_type(ty, n, md, st, fl)
  pn <- rbind(pn, data.frame(type = ty, n = n, stat = st, kinds = md, flat_beyond_largest_spent_n = fl, sd_unit_temp = s[1], sd_local_symlog = s[2]))
}
write.csv(pn, file.path(out, "profile_noise_by_n.csv"), row.names = FALSE)

## ---- truth noise per type: sd x sqrt(N) of each contrast ------------------------------------
truth_tab <- do.call(rbind, lapply(dsets, function(d) data.frame(dataset = d, type = dtype[[d]], N = truth[[d]]$N,
        sdsqrtN_unit = truth[[d]]$sd[1] * sqrt(truth[[d]]$N), sdsqrtN_local = truth[[d]]$sd[2] * sqrt(truth[[d]]$N), cor = truth[[d]]$cor)))
write.csv(truth_tab, file.path(out, "truth_noise_sd_times_sqrtN.csv"), row.names = FALSE)
truth_sd1 <- function(ty, stat = "median") { x <- truth_tab[truth_tab$type == ty, ]; f <- get(stat)
  c(f(x$sdsqrtN_unit), f(x$sdsqrtN_local)) }
truth_cor <- sapply(c("growth/deletion", "pseudobulk"), function(ty) median(truth_tab$cor[truth_tab$type == ty]))

## ---- spent effects at n: learning-curve mean, interpolated in log n, plus the full-size point ---
eff_ds <- function(d, n, mode = "pref") {
  k <- if (mode == "pref") pref_kind(d) else "random"
  ns <- c(sizes[sizes < full_n[[d]]], full_n[[d]]); mu <- sapply(ns, function(s) {
    if (s == full_n[[d]]) c(pts$y1[pts$dataset == d], pts$y5[pts$dataset == d]) else {
      m <- reps_contrast(d, k, s); if (is.null(m)) c(NA, NA) else colMeans(m) } })
  ok <- !is.na(mu[1, ]); ns <- ns[ok]; mu <- mu[, ok, drop = FALSE]
  sapply(1:2, function(j) approx(log(ns), mu[j, ], xout = log(min(n, max(ns))), rule = 2)$y)
}
eff_type <- function(ty, n, mode = "pref", stat = "median") {
  ds <- names(dtype)[dtype == ty]; m <- sapply(ds, function(d) eff_ds(d, n, mode)); apply(m, 1, get(stat)) }
eb <- NULL
for (ty in c("growth/deletion", "pseudobulk")) for (n in ngrid) {
  e <- eff_type(ty, n); eb <- rbind(eb, data.frame(type = ty, n = n, effect_unit_temp = e[1], effect_local_symlog = e[2]))
}
write.csv(eb, file.path(out, "spent_effect_by_n.csv"), row.names = FALSE)

## ---- spent-data between-dataset heterogeneity tau (REML) over the six spent datasets ----------
reml <- function(y, v, covar = NULL) {
  k <- length(y); X <- if (is.null(covar)) matrix(1, k, 1) else cbind(1, covar)
  nll <- function(t2) { w <- 1 / (v + t2); XtWX <- t(X) %*% (w * X); beta <- solve(XtWX, t(X) %*% (w * y)); r <- y - X %*% beta
    0.5 * (sum(log(v + t2)) + as.numeric(determinant(XtWX)$modulus) + sum(w * r^2)) }
  o <- optimize(nll, c(0, 4)); if (nll(0) <= o$objective + 1e-10) 0 else o$minimum }
qprof_ci <- function(y, v, covar = NULL) {  # Q-profile 95% interval for tau (Viechtbauer 2007)
  k <- length(y); X <- if (is.null(covar)) matrix(1, k, 1) else cbind(1, covar); p <- ncol(X)
  Q <- function(t2) { w <- 1 / (v + t2); beta <- solve(t(X) %*% (w * X), t(X) %*% (w * y)); sum(w * (y - X %*% beta)^2) }
  lo_t <- qchisq(0.025, k - p); hi_t <- qchisq(0.975, k - p)
  up <- if (Q(0) < lo_t) 0 else uniroot(function(t) Q(t) - lo_t, c(0, 10))$root
  lw <- if (Q(0) < hi_t) 0 else uniroot(function(t) Q(t) - hi_t, c(0, 10))$root
  sqrt(c(lw, up)) }
dl_tau <- function(y, v) { w <- 1 / v; mu <- sum(w * y) / sum(w); Q <- sum(w * (y - mu)^2); sqrt(max(0, (Q - (length(y) - 1)) / (sum(w) - sum(w^2) / sum(w)))) }
sp <- NULL
vprof_full <- sapply(1:2, function(j) sapply(dsets, function(d) prof_var(d, j, full_n[[d]])))
for (j in 1:2) {
  y <- if (j == 1) pts$y1 else pts$y5; vb <- (if (j == 1) pts$sd_boot1 else pts$sd_boot5)^2; vp <- vprof_full[, j]
  tp <- as.numeric(pts$type == "pseudobulk")
  sp <- rbind(sp, data.frame(contrast = cn[j], k = 6, mean = mean(y),
    tau_bootstrap_only = sqrt(reml(y, vb)), tau_boot_plus_profile = sqrt(reml(y, vb + vp)),
    tau_boot_plus_profile_type_adjusted = sqrt(reml(y, vb + vp, tp)),
    tau_boot_only_type_adjusted = sqrt(reml(y, vb, tp)),
    tau_ci_lo = qprof_ci(y, vb + vp)[1], tau_ci_hi = qprof_ci(y, vb + vp)[2], tau_DL_bootstrap_only = dl_tau(y, vb), sd_raw_estimates = sd(y), cor_between = NA))
}
rho_tau <- max(0, min(0.95, cor(pts$y1, pts$y5)))
sp$cor_between <- rho_tau
write.csv(sp, file.path(out, "spent_heterogeneity_tau.csv"), row.names = FALSE)

save(list = c("pts", "truth", "mods", "prof_var", "prof_sd_type", "prof_cor", "truth_sd1", "truth_cor", "eff_type", "eff_ds",
              "sp", "truth_tab", "rho_tau", "pref_kind", "reps_contrast", "sizes", "sc", "LOGVAR_BIAS", "FPC_MAX", "cn", "dtype", "dsets", "full_n", "reml"), file = file.path(out, "inputs.RData"))
print(slope_tab); print(sp); print(truth_tab); print(pts[, c("dataset", "n_full", "N_blocks", "y1", "y5", "sd_boot1", "sd_boot5")])
print(subset(pn, stat == "median" & kinds == "pref" & !flat_beyond_largest_spent_n))
print(eb)
