# Label-free power recalculation for the B. subtilis held-out test.
# Uses ONLY spent data: results/learning_curves/subset_scores.csv (profile-subsample replicates)
# and results/bridging_check/boot_*.rds (regulator-block bootstrap, full number of profiles).
# No B. subtilis file is read.  Run: nice -n 19 Rscript analysis/bsub_power_recalc/bp_run.R
suppressMessages(library(MASS))
set.seed(20261221)
root <- "/home/boris/Projects/ClrAttention"
out  <- file.path(root, "results/bsub_power_recalc")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

arms  <- c("A1", "A2", "A3", "A4", "A5")
names_ <- c(A1 = "unit temperature, sign kept", A2 = "unit temperature, clipped",
            A3 = "CLR 2007", A4 = "local attention (registered)",
            A5 = "local attention + symmetrised-log")
sizes <- c(72, 104, 150, 269)
Ns    <- c(50, 100, 150, 200)
dsets <- c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2")
dtype <- c(yeast = "growth/deletion", kemmeren = "growth/deletion", m3d = "growth/deletion",
           ecomac = "growth/deletion", k562 = "pseudobulk perturbation", hepg2 = "pseudobulk perturbation")
NSIM  <- 4000
Z_A   <- 1.6449; Z_H2 <- 1.9600; Z_P80 <- 0.8416   # one-sided 0.05; Holm over 2 worst case 0.025; 80% power

## ---- spent-data inputs ---------------------------------------------------------------
sc <- read.csv(file.path(root, "results/learning_curves/subset_scores.csv"))
sc <- sc[sc$arm %in% arms, ]
full_size <- tapply(sc$n[sc$kind == "full"], sc$dataset[sc$kind == "full"], max)
tr <- read.csv(file.path(root, "results/bridging_check/truths.csv"))
Nd <- setNames(tr$tf_n_regulator_blocks, tr$dataset)

# truth (regulator-block bootstrap) covariance of log Q over arms, full number of profiles
truthcov <- lapply(dsets, function(d) {
  b <- readRDS(file.path(root, sprintf("results/bridging_check/boot_%s.rds", d)))
  lq <- log(b$tf[arms, ]) + log(b$co[arms, ])
  list(cov = cov(t(lq)), pt = log(b$points[arms] |> sapply(function(p) p[1] * p[2])))
}); names(truthcov) <- dsets

# profile-subsample replicates: matrix reps x arms of log Q
get_reps <- function(d, kind, n) {
  x <- sc[sc$dataset == d & sc$kind == kind & sc$n == n, ]
  if (!nrow(x)) return(NULL)
  w <- reshape(x[, c("rep", "arm", "Q")], idvar = "rep", timevar = "arm", direction = "wide")
  m <- log(as.matrix(w[, paste0("Q.", arms)])); colnames(m) <- arms; m
}

cvec <- function(a, b) { v <- setNames(rep(0, 5), arms); v[a] <- 1; v[b] <- -1; v }
contrasts <- list(
  "A1 vs CLR"            = cvec("A1", "A3"),
  "A5 vs CLR"            = cvec("A5", "A3"),
  "A1 vs A5"             = cvec("A1", "A5"),
  "A1 vs A2"             = cvec("A1", "A2"),
  "A1 vs A4"             = cvec("A1", "A4"),
  "A5 vs A2"             = cvec("A5", "A2"),
  "A5 vs A4"             = cvec("A5", "A4"))
label <- c("A1 vs CLR" = "unit temperature vs CLR 2007",
           "A5 vs CLR" = "local attention + symmetrised-log vs CLR 2007",
           "A1 vs A5"  = "unit temperature vs local attention + symmetrised-log",
           "A1 vs A2"  = "unit temperature sign kept vs clipped",
           "A1 vs A4"  = "unit temperature vs local attention (registered)",
           "A5 vs A2"  = "local attention + symmetrised-log vs unit temperature clipped",
           "A5 vs A4"  = "local attention + symmetrised-log vs local attention (registered)")

## ---- scenario table ------------------------------------------------------------------
sc_list <- list()
for (d in dsets) for (kind in c("random", "blocked")) for (n in sizes) {
  m <- get_reps(d, kind, n); if (is.null(m)) next
  fpc <- 1 / (1 - n / full_size[[d]])
  sc_list[[length(sc_list) + 1]] <- list(dataset = d, kind = kind, n = n, mu = colMeans(m),
        Sp_raw = cov(m), Sp_fpc = cov(m) * fpc, fpc = fpc, reps = nrow(m))
}

## ---- (1)+(2) spread table: profile sd, truth sd, total sd, MDD, power for spent effect --
rows <- list()
for (s in sc_list) for (N in Ns) {
  St <- truthcov[[s$dataset]]$cov * Nd[[s$dataset]] / N
  for (cn in names(contrasts)) {
    cv <- contrasts[[cn]]
    sd_raw <- sqrt(drop(t(cv) %*% s$Sp_raw %*% cv)); sd_fpc <- sqrt(drop(t(cv) %*% s$Sp_fpc %*% cv))
    sd_t <- sqrt(drop(t(cv) %*% St %*% cv)); sd_tot <- sqrt(sd_fpc^2 + sd_t^2)
    eff <- sum(cv * s$mu)
    rows[[length(rows) + 1]] <- data.frame(dataset = s$dataset, dataset_type = dtype[[s$dataset]], kind = s$kind,
      n_profiles = s$n, N_regulators = N, contrast = cn, contrast_label = label[[cn]], reps = s$reps,
      effect_log = eff, share_reps_positive = mean(as.vector(get_reps(s$dataset, s$kind, s$n) %*% cv) > 0),
      sd_profile_raw = sd_raw, finite_pool_factor = s$fpc, sd_profile = sd_fpc,
      sd_truth = sd_t, sd_total = sd_tot,
      mdd_truth_only_holm2 = (Z_H2 + Z_P80) * sd_t, mdd_total_holm2 = (Z_H2 + Z_P80) * sd_tot,
      mdd_total_unadj = (Z_A + Z_P80) * sd_tot,
      power_written_holm2 = pnorm((eff - Z_H2 * sd_t) / sd_tot),   # p from truth-only bootstrap, noise = total
      power_total_holm2   = pnorm(eff / sd_tot - Z_H2),             # p from combined variance
      stringsAsFactors = FALSE)
  }
}
spread <- do.call(rbind, rows)
write.csv(spread, file.path(out, "spread_mdd_power.csv"), row.names = FALSE)

## ---- (5) outcome simulation ------------------------------------------------------------
holm <- function(p) { o <- order(p); k <- length(p); a <- pmin(1, (k - seq_len(k) + 1) * p[o]); a <- cummax(a); r <- p; r[o] <- a; r }
cmp_of <- list(A1 = c("A2", "A4", "A5"), A5 = c("A1", "A2", "A4"))

simulate <- function(mu, Sp, St, test_sd, nsim = NSIM, null = FALSE) {
  # observed log Q vector = mu + profile noise + truth noise
  obs <- mu + t(mvrnorm(nsim, rep(0, 5), Sp + 1e-12 * diag(5))) * 0   # draw kept (consumes random numbers) so the stored results reproduce exactly
  eP <- mvrnorm(nsim, rep(0, 5), Sp + 1e-12 * diag(5)); eT <- mvrnorm(nsim, rep(0, 5), St + 1e-12 * diag(5))
  obs <- sweep(eP + eT, 2, mu, "+"); colnames(obs) <- arms
  Stest <- if (test_sd == "truth_only") St else St + Sp
  csd <- function(a, b) { v <- cvec(a, b); sqrt(drop(t(v) %*% Stest %*% v)) }
  res <- list()
  # tests (a)
  pa <- sapply(c("A1", "A5"), function(P) 1 - pnorm((obs[, P] - obs[, "A3"]) / csd(P, "A3")))
  pa_h <- t(apply(pa, 1, holm)); colnames(pa_h) <- c("A1", "A5")
  # revised rule (see the addendum): primary significantly WORSE than CLR (one-sided, Holm over the two primaries)
  pw <- sapply(c("A1", "A5"), function(P) pnorm((obs[, P] - obs[, "A3"]) / csd(P, "A3")))
  pw_h <- t(apply(pw, 1, holm)); colnames(pw_h) <- c("A1", "A5")
  # tests (b): per primary Holm over 3 comparators, then Holm over the two per-primary minima
  minb <- sapply(c("A1", "A5"), function(P) {
    pb <- sapply(cmp_of[[P]], function(X) 1 - pnorm((obs[, X] - obs[, P]) / csd(X, P)))
    apply(pb, 1, function(r) min(holm(r)))
  })
  minb_h <- t(apply(minb, 1, holm)); colnames(minb_h) <- c("A1", "A5")
  # any comparator better than primary by more than the registered MDD (2.49 x SE of the test)
  big <- sapply(c("A1", "A5"), function(P) {
    apply(sapply(cmp_of[[P]], function(X) (obs[, X] - obs[, P]) > (Z_A + Z_P80) * csd(X, P)), 1, any)
  })
  out <- list()
  for (P in c("A1", "A5")) {
    pt  <- obs[, P] - obs[, "A3"]
    a_s <- pa_h[, P] < 0.05
    b_s <- minb_h[, P] < 0.05
    pass <- a_s & !b_s
    partial_B <- a_s & b_s
    fail_B <- (pt <= 0) | (!a_s & big[, P])                     # comparator-MDD clause applies when (a) fails
    fail_A <- (pt <= 0) | big[, P]                               # literal reading: fail takes precedence
    # resolved precedence B: fail -> pass -> partial -> inconclusive
    oc_B <- ifelse(fail_B, "fail", ifelse(pass, "pass", ifelse(partial_B, "partial", "inconclusive")))
    oc_A <- ifelse(fail_A, "fail", ifelse(pass, "pass", ifelse(partial_B, "partial", "inconclusive")))
    lv <- c("pass", "partial", "inconclusive", "fail")
    fail_R <- (pw_h[, P] < 0.05) | (!a_s & b_s)                  # revised: significantly worse, or comparator significantly better while (a) fails
    oc_R <- ifelse(pass, "pass", ifelse(partial_B, "partial", ifelse(fail_R, "fail", "inconclusive")))
    tB <- table(factor(oc_B, lv)) / nsim; tA <- table(factor(oc_A, lv)) / nsim; tR <- table(factor(oc_R, lv)) / nsim
    out[[P]] <- data.frame(primary = P, outcome = lv, prob = as.vector(tB), prob_literal = as.vector(tA),
                           prob_revised = as.vector(tR), stringsAsFactors = FALSE)
    out[[P]]$p_a_significant <- mean(a_s); out[[P]]$p_comparator_significant <- mean(b_s)
  }
  both <- cbind(A1 = obs[, "A1"], A5 = obs[, "A5"])
  # outcome per primary under resolved precedence for joint probabilities
  f <- function(P) { pt <- obs[, P] - obs[, "A3"]; a_s <- pa_h[, P] < 0.05; b_s <- minb_h[, P] < 0.05
                     (!((pt <= 0) | (!a_s & big[, P]))) & a_s & !b_s }
  joint <- data.frame(p_both_pass = mean(f("A1") & f("A5")), p_any_pass = mean(f("A1") | f("A5")))
  # regret of each primary (observed) -- true regret from mu
  Qh <- exp(obs); reg <- 1 - Qh / apply(Qh, 1, max)
  regtab <- sapply(c("A1", "A5"), function(P) c(true = 1 - exp(mu[P]) / max(exp(mu)),
        mean = mean(reg[, P]), sd = sd(reg[, P]), q025 = unname(quantile(reg[, P], .025)),
        q975 = unname(quantile(reg[, P], .975)), q95 = unname(quantile(reg[, P], .95))))
  list(out = do.call(rbind, out), joint = joint, reg = regtab, obs = obs, Stest = Stest)
}

oc_rows <- list(); reg_rows <- list(); jt_rows <- list(); res_noise <- list()
for (prof in c("fpc", "raw")) for (test_sd in c("truth_only", "total")) for (s in sc_list) for (N in Ns) {
  Sp <- if (prof == "fpc") s$Sp_fpc else s$Sp_raw
  St <- truthcov[[s$dataset]]$cov * Nd[[s$dataset]] / N
  for (scen in c("spent_effect", "no_difference")) {
    mu <- if (scen == "spent_effect") s$mu else rep(mean(s$mu), 5) |> setNames(arms)
    r <- simulate(mu, Sp, St, test_sd)
    id <- data.frame(profile_noise = prof, test_variance = test_sd, scenario = scen, dataset = s$dataset,
                     dataset_type = dtype[[s$dataset]], kind = s$kind, n_profiles = s$n, N_regulators = N)
    oc_rows[[length(oc_rows) + 1]] <- cbind(id, r$out)
    jt_rows[[length(jt_rows) + 1]] <- cbind(id, r$joint)
    # regret interval (only needs one test_sd: noise is the same); keep for test_sd == "total"
    if (test_sd == "total")
      for (P in c("A1", "A5")) reg_rows[[length(reg_rows) + 1]] <- cbind(id, primary = P, t(r$reg[, P]))
  }
}
oc <- do.call(rbind, oc_rows); jt <- do.call(rbind, jt_rows); rg <- do.call(rbind, reg_rows)
write.csv(oc, file.path(out, "outcome_probabilities.csv"), row.names = FALSE)
write.csv(jt, file.path(out, "outcome_joint.csv"), row.names = FALSE)
# regret interval: truth-only half-width vs total
rg$halfwidth95_total <- (rg$q975 - rg$q025) / 2
# regret claim "within X of the best": one-sided upper limit = mean + 1.645 sd; probability it is below X
names(rg)[names(rg) == "true.A1" | names(rg) == "true.A5"] <- "true_regret"
write.csv(rg, file.path(out, "regret_intervals.csv"), row.names = FALSE)

## ---- summaries (growth/deletion and pseudobulk perturbation; blocked used where available) ---
pref <- function(df) { # blocked where it exists for the dataset, random otherwise
  has_b <- unique(df$dataset[df$kind == "blocked"])
  df[df$kind == "blocked" | !(df$dataset %in% has_b), ]
}
sum_oc <- function(oc) {
  x <- pref(oc[oc$profile_noise == "fpc", ])
  aggregate(cbind(prob, prob_literal, prob_revised, p_a_significant, p_comparator_significant) ~ test_variance + scenario + dataset_type +
              n_profiles + N_regulators + primary + outcome, data = x, FUN = mean)
}
write.csv(sum_oc(oc), file.path(out, "outcome_summary_by_type.csv"), row.names = FALSE)

## spread summary (headline sd of log ratios by n, blocked-preferred)
sp <- pref(spread[spread$N_regulators == 100, ])
sp_sum <- aggregate(cbind(sd_profile_raw, sd_profile, effect_log) ~ contrast_label + dataset_type + kind + n_profiles, data = sp, FUN = median)
write.csv(sp_sum, file.path(out, "spread_summary.csv"), row.names = FALSE)
cat("done\n")
