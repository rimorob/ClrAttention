# Pipeline-matched simulated expression and the signed Stouffer score of real and simulated data (package clr 0.2.0).
# No truth is read: only the expression file.
#   Rscript analysis/walker_bursts/opus_review/ob_sim.R --ds m3d|yeast --threads 4 --scratch DIR
# Generator: genes sit at positions u_g in a d = 3 latent space; profile s of gene g = f_s(u_g) + noise, f_s a random smooth
# function (random Fourier features of a Gaussian kernel of length ell), so corr(g, h) ~ exp(-|u_g - u_h|^2 / (2 ell^2)) / (1 + sigma^2).
#   null       : u_g ~ N(0, I) (a continuous cloud, no clusters)
#   planted_w  : u_g = c_module + N(0, w^2 I), modules of 25-100 genes (log-uniform), centres ~ N(0, I); w = 0.1, 0.2
# Each simulated gene is mapped onto the real gene's own sorted values (rank preserved), so marginals are identical.
# ell and sigma are not set by hand: chosen on a 400-gene subset to match the real mutual-information quantiles
# (0.5, 0.9, 0.99, 0.999; least squares on the log scale) over a log grid. The planted controls reuse the null's ell, sigma.
source("analysis/tcaclr_depth/grid_lib.R")   # gl_fit, gl_unclipped_clr, gl_options (side-effect free)
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 4L, scratch = "", res = "results/walker_bursts/opus_review", genes = 0L))
ds <- O$ds; stopifnot(ds %in% c("m3d", "yeast"), nzchar(O$scratch)); dir.create(O$res, FALSE, TRUE); dir.create(O$scratch, FALSE, TRUE)
if (ds == "m3d") {
  raw <- utils::read.delim("data/E_coli_v4_Build_6/avg_E_coli_v4_Build_6_exps466probes4297.tab", check.names = FALSE)
  X <- as.matrix(raw[, -1])
} else {
  X <- t(as.matrix(utils::read.delim("data/dream5/synapse/net4/net4_expression_data.tsv", check.names = FALSE, colClasses = "numeric")))
}
storage.mode(X) <- "double"; X <- X[apply(X, 1, function(x) diff(range(x))) > 0, ]
if (O$genes > 0) { set.seed(1); X <- X[sort(sample(nrow(X), O$genes)), ] }   # smoke test only
G <- nrow(X); n <- ncol(X); cat(ds, "genes", G, "profiles", n, "\n")
sorted <- t(apply(X, 1, sort)); D <- 3L; NF <- 600L; QS <- c(0.5, 0.9, 0.99, 0.999)

gen <- function(pos, ell, sigma, seed, rows = seq_len(nrow(pos))) {
  set.seed(seed); Om <- matrix(rnorm(D * NF), D, NF) / ell; b <- runif(NF, 0, 2 * pi); A <- matrix(rnorm(NF * n), NF, n)
  Y <- sqrt(2 / NF) * cos(sweep(pos %*% Om, 2, b, "+")) %*% A + sigma * matrix(rnorm(nrow(pos) * n), nrow(pos), n)
  out <- matrix(0, nrow(pos), n)
  for (k in seq_len(nrow(pos))) out[k, ] <- sorted[rows[k], rank(Y[k, ], ties.method = "first")]
  out }
miq <- function(Xk) { f <- gl_fit(Xk, O$threads); M <- f$mi; quantile(M[upper.tri(M)], QS) }

# ---- tune ell, sigma on a subset ----
set.seed(7); sub <- sort(sample(G, min(400L, G))); q_real <- miq(X[sub, ])
grid <- expand.grid(ell = 2^seq(-2, 2, by = 0.5), sigma = 2^seq(-2, 2, by = 0.5)); grid$loss <- NA
set.seed(8); pos_sub <- matrix(rnorm(length(sub) * D), length(sub), D)
for (i in seq_len(nrow(grid))) grid$loss[i] <- sum((log(miq(gen(pos_sub, grid$ell[i], grid$sigma[i], 9L, sub))) - log(q_real))^2)
best <- grid[which.min(grid$loss), ]; cat("tuned ell", best$ell, "sigma", best$sigma, "loss", round(best$loss, 3), "\n")
utils::write.csv(grid, file.path(O$res, sprintf("tune_%s.csv", ds)), row.names = FALSE)

# ---- full-size simulations ----
set.seed(20261223); pos0 <- matrix(rnorm(G * D), G, D)
sizes <- integer(0); while (sum(sizes) < G) sizes <- c(sizes, as.integer(exp(runif(1, log(25), log(100)))))
mod <- sample(rep(seq_along(sizes), sizes)[seq_len(G)]); cen <- matrix(rnorm(length(sizes) * D), length(sizes), D)
writeLines(as.character(mod), file.path(O$scratch, sprintf("modules_%s.txt", ds)))   # planted labels of the simulation only
pos <- list(null = pos0, planted0.1 = cen[mod, ] + 0.1 * pos0, planted0.2 = cen[mod, ] + 0.2 * pos0)
mi_q <- list()
run <- function(kind, Xk) {
  f <- gl_fit(Xk, O$threads); M <- f$mi; mi_q[[kind]] <<- quantile(M[upper.tri(M)], QS)
  Sk <- gl_unclipped_clr(f$mi)
  if (kind == "real") cat("signed check: max |clr_scores - unclipped| =", max(abs(f$clr_scores - Sk)), "\n")
  writeBin(as.vector(Sk), file.path(O$scratch, sprintf("S_%s_%s.f32", ds, kind)), size = 4L)
  writeLines(as.character(G), file.path(O$scratch, sprintf("S_%s_%s.n", ds, kind)))
  cat(kind, "MI quantiles", round(mi_q[[kind]], 4), "\n"); rm(f, M, Sk); invisible(gc())
}
run("real", X)
for (k in names(pos)) run(k, gen(pos[[k]], best$ell, best$sigma, 11L))
tab <- data.frame(ds = ds, kind = names(mi_q), do.call(rbind, mi_q), ell = best$ell, sigma = best$sigma, check.names = FALSE)
utils::write.csv(tab, file.path(O$res, sprintf("mi_quantiles_%s.csv", ds)), row.names = FALSE)
