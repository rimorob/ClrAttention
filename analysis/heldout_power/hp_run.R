# Power of the single held-out plan (docs/plans/heldout_plan_DRAFT.md): four organisms pooled, five methods, rules of section 7.
# Outcomes as simplified by the principal investigator on 1 Jan 2027: comparisons with the other attention methods are reported only.
# Inputs: spent data only (results/method_refresh/power/clr_euclidean/results: subset scores and regulator bootstraps). No held-out file is read.
# Run: nice -n 19 Rscript analysis/heldout_power/hp_run.R
set.seed(20270101); NSIM <- 20000; SLOPE <- 0.67   # profile variance falls as n^-0.67 on growth/deletion data (method_refresh power, bpw_inputs)
R <- "results/method_refresh/power/clr_euclidean/results"; out <- "results/heldout_power"; dir.create(out, FALSE, TRUE)
m5 <- c(unit = "A1", legacy_unit = "A2", clr = "A3", legacy_local = "A4", local = "A5"); growth <- c("yeast", "kemmeren", "m3d", "ecomac"); human <- c("k562", "hepg2")
sc <- read.csv(file.path(R, "learning_curves/subset_scores.csv")); full <- tapply(sc$n[sc$kind == "full"], sc$dataset[sc$kind == "full"], max)
boot <- lapply(c(growth, human), function(d) { b <- readRDS(sprintf("%s/bridging_check/boot_%s.rds", R, d)); list(S = cov(t(log(b$tf[m5, ] * b$co[m5, ]))) * b$truths$tf_n_regulator_blocks, pt = sapply(b$points[m5], function(p) log(p[[1]] * p[[2]]))) }); names(boot) <- c(growth, human)
reps <- function(d, n) { k <- if (d %in% c("yeast", "m3d", "ecomac")) "blocked" else "random"; x <- sc[sc$dataset == d & sc$kind == k & sc$n == n, ]; if (!nrow(x)) return(NULL); w <- reshape(x[c("rep", "arm", "Q")], idvar = "rep", timevar = "arm", direction = "wide"); m <- log(as.matrix(w[paste0("Q.", m5)])); colnames(m) <- names(m5); m }
sizes <- c(72, 104, 150, 269, 400, 800, 1500)
proxy <- function(d, n, N, infl) {            # mean log Q and covariance of the five methods if an organism with n profiles and N regulators behaved like dataset d
  ok <- sizes[sizes < full[[d]] & sapply(sizes, function(s) !is.null(reps(d, s)))]; mu <- rbind(t(sapply(ok, function(s) colMeans(reps(d, s)))), boot[[d]]$pt); x <- log(c(ok, full[[d]]))
  e <- apply(mu, 2, function(y) approx(x, y, log(n), rule = 2)$y)
  f <- ok[1 / (1 - ok / full[[d]]) <= 4]; s <- f[which.min(abs(log(f / n)))]; P <- cov(reps(d, s)) / (1 - s / full[[d]]); if (d %in% growth) P <- P * (s / n)^SLOPE
  S <- boot[[d]]$S / N * infl^2; dimnames(S) <- dimnames(P); list(mu = e, S = P + S) }
org <- data.frame(name = c("M. tuberculosis", "P. aeruginosa", "Arabidopsis", "B. subtilis"), n = c(647, 1051, 915, 104), N = c(178, 95, 132, 100), infl = c(1, 1, 1, 1.12))  # N = regulator clusters counted from the truth labels (heldout_cluster_counts.md); B. subtilis assumed, with the development overlap ratio
bp <- readLines("analysis/battery_power/bpw_sim.R"); i <- grep("^reml_vec <- ", bp); j <- grep("^pool <- ", bp); eval(parse(text = bp[i:(j + 6)]))   # pooling functions, unchanged
holmM <- function(P) { k <- ncol(P); o <- t(apply(P, 1, order)); A <- P; cm <- rep(0, nrow(P)); for (r in 1:k) { ix <- cbind(seq_len(nrow(P)), o[, r]); cm <- pmax(cm, pmin(1, (k - r + 1) * P[ix])); A[ix] <- cm }; A }
ctr <- function(a, b) { v <- setNames(rep(0, 5), names(m5)); v[a] <- 1; v[b] <- -1; v }
run <- function(og, px, effect = c("proxy", "average", "none"), tau = c(0, 0)) {
  effect <- match.arg(effect); k <- nrow(og); Pm <- lapply(1:k, function(i) lapply(px, function(d) proxy(d, og$n[i], og$N[i], og$infl[i])))
  Y <- array(0, c(NSIM, k, 5), list(NULL, NULL, names(m5))); pick <- matrix(sample(length(px), NSIM * k, TRUE), NSIM)   # each organism is drawn at random from the proxies
  for (i in 1:k) { av <- Reduce(`+`, lapply(Pm[[i]], `[[`, "mu")) / length(px); for (d in seq_along(px)) { r <- which(pick[, i] == d); if (!length(r)) next
      mu <- switch(effect, proxy = Pm[[i]][[d]]$mu, average = av, none = av * 0); e <- MASS::mvrnorm(length(r), rep(0, 5), Pm[[i]][[d]]$S); Y[r, i, ] <- sweep(e, 2, mu, "+") }
    z <- rnorm(NSIM); Y[, i, c("unit", "legacy_unit")] <- Y[, i, c("unit", "legacy_unit")] + tau[1] * z; Y[, i, c("local", "legacy_local")] <- Y[, i, c("local", "legacy_local")] + tau[2] * (0.86 * z + 0.51 * rnorm(NSIM)) }
  est <- function(a, b) { v <- ctr(a, b); D <- Y[, , a] - Y[, , b]; V <- sapply(1:k, function(i) { s <- sapply(Pm[[i]], function(p) drop(t(v) %*% p$S %*% v)); s[pick[, i]] }); p <- pool(D, V); t <- p$mu / p$se_hksj; list(D = D, V = V, up = pt(t, k - 1, lower.tail = FALSE), dn = pt(t, k - 1)) }
  pr <- c("unit", "local"); A <- lapply(pr, est, b = "clr"); up <- holmM(cbind(A[[1]]$up, A[[2]]$up)) < .05; dn <- holmM(cbind(A[[1]]$dn, A[[2]]$dn)) < .05
  veto <- sapply(A, function(a) rowSums(holmM(pnorm(a$D / sqrt(a$V))) < .05) > 0)
  cb <- sapply(pr, function(p) apply(holmM(sapply(setdiff(names(m5), c(p, "clr")), function(x) est(x, p)$up)), 1, min)); cb <- holmM(cb) < .05
  leg <- sapply(pr, function(p) est(paste0("legacy_", p), p)$up < .05)
  f <- function(j) c(beats_clr = mean(up[, j]), pass = mean(up[, j] & !veto[, j]), qualified = mean(up[, j] & veto[, j]), fail = mean(dn[, j]), one_organism_worse = mean(veto[, j]), other_attention_method_better_reported_only = mean(cb[, j]))
  o <- rbind(unit = f(1), local = f(2)); o <- cbind(o, inconclusive = 1 - o[, "pass"] - o[, "qualified"] - o[, "fail"]); data.frame(method = rownames(o), round(o, 3), at_least_one_beats_clr = round(mean(up[, 1] | up[, 2]), 3), at_least_one_pass = round(mean((up & !veto) %*% c(1, 1) > 0), 3), both_beat_clr = round(mean(up[, 1] & up[, 2]), 3)) }
sets <- list("all four" = 1:4, "without B. subtilis" = 1:3, "without Arabidopsis" = c(1, 2, 4), "without M. tuberculosis" = 2:4, "without P. aeruginosa" = c(1, 3, 4)); big <- org; big[4, c("n", "N")] <- c(269, 150)
res <- list(); add <- function(org_set, scen, x) res[[length(res) + 1]] <<- data.frame(organisms = org_set, scenario = scen, x)
for (s in names(sets)) { g <- org[sets[[s]], ]; add(s, "each organism like a random growth/deletion dataset", run(g, growth)); add(s, "like E. coli (regulon truth, as planned)", run(g, c("m3d", "ecomac"))); add(s, "like yeast", run(g, c("yeast", "kemmeren"))); add(s, "like human perturbation data", run(g, human))
  add(s, "average growth/deletion effect, spread 0.06/0.09", run(g, growth, "average", c(.06, .087))); add(s, "average growth/deletion effect, spread 0.12/0.17", run(g, growth, "average", c(.12, .174))); add(s, "no true difference, spread 0", run(g, growth, "none")); add(s, "no true difference, spread 0.12/0.17", run(g, growth, "none", c(.12, .174))) }
add("all four, B. subtilis 269 profiles and 150 regulators", "each organism like a random growth/deletion dataset", run(big, growth))
res <- do.call(rbind, res); write.csv(res, file.path(out, "power.csv"), row.names = FALSE); options(width = 250); print(res[res$organisms %in% c("all four", "without B. subtilis"), ], row.names = FALSE); print(res[!res$organisms %in% c("all four", "without B. subtilis"), c("organisms", "scenario", "method", "beats_clr", "pass", "at_least_one_beats_clr")], row.names = FALSE)
pe <- do.call(rbind, lapply(1:4, function(i) do.call(rbind, lapply(c(growth, human), function(d) { p <- proxy(d, org$n[i], org$N[i], org$infl[i]); data.frame(organism = org$name[i], like = d, unit = p$mu[["unit"]] - p$mu[["clr"]], se_unit = sqrt(drop(ctr("unit", "clr") %*% p$S %*% ctr("unit", "clr"))), local = p$mu[["local"]] - p$mu[["clr"]], se_local = sqrt(drop(ctr("local", "clr") %*% p$S %*% ctr("local", "clr"))), legacy_unit_minus_unit = p$mu[["legacy_unit"]] - p$mu[["unit"]]) })))); write.csv(pe, file.path(out, "assumed_effects.csv"), row.names = FALSE); print(pe, digits = 2)
