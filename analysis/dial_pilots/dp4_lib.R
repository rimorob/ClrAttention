# Pilot 4 of docs/plans/resolution_dial_pilots_plan.md: planted simulation (generator and scorers). Parameters and rules: analysis/dial_pilots/sim_spec.md (committed before any simulated score).
# Reuse: the operator, walk and read-out of the global-temperature ladder (gt_topmat, gt_make_P, gl_make_P, gl_walk, wl_tca_vec, gl_fit), the project's AUPR (ap_fast) and pair index
# (tc_pair_index via wl_pooled_from); the sim_planted generator (analysis/sim_planted/sim_lib.R) is used only by the reuse gate. Synthetic data only; no truth of any real dataset.
suppressPackageStartupMessages(source("analysis/global_temp_ladder/gt_lib.R"))

DP4 <- list(G = 2000L, ns = c(466L, 2198L), seeds = 1:10,
  n_star = 20L, star_targets = round(seq(15, 40, length.out = 20)), star_rho = 0.55,        # regulator-to-target correlation; target-to-target correlation = rho^2
  n_clique = 40L, clique_sizes = rep(3:6, each = 10L), clique_rho = 0.60,                    # within-clique correlation
  n_module = 10L, module_sizes = round(seq(30, 60, length.out = 10)), module_rho = 0.30,     # within-module correlation
  n_nuis = 3L, nuis_frac = 0.30, nuis_load = 0.5,                                            # global nuisance factors
  t = 9L, out = "results/dial_pilots")
DP4$log2_taus <- seq(-4, 2, by = 0.5)

## ---- generator ---------------------------------------------------------------------------------------------------------------------
# layout: which gene is what. Depends on the seed s only (the same layout at both sample sizes); genes are placed by one random permutation of 1..G.
dp4_layout <- function(s, P = DP4) {
  G <- P$G; set.seed(1000L + s); perm <- sample(G); pos <- 0L; take <- function(k) { v <- perm[pos + seq_len(k)]; pos <<- pos + k; v }
  stars <- lapply(seq_len(P$n_star), function(k) { v <- take(1L + P$star_targets[k]); list(reg = v[1L], targets = v[-1L]) })
  cliques <- lapply(P$clique_sizes, take); modules <- lapply(P$module_sizes, take)
  stopifnot(pos <= G)
  list(s = s, G = G, stars = stars, cliques = cliques, modules = modules, n_structured = pos) }
# data: n experiments. Gene variance is 1 before the nuisance step; the nuisance step rescales to variance 1 again.
dp4_data <- function(L, n, P = DP4) {
  G <- L$G; set.seed(2000000L + 10000L * as.integer(n == 2198L) + L$s)
  X <- matrix(stats::rnorm(G * n), G, n)                                                      # background and, below, the noise of every structured gene
  for (st in L$stars) { r <- X[st$reg, ]; X[st$targets, ] <- P$star_rho * rep(r, each = length(st$targets)) + sqrt(1 - P$star_rho^2) * X[st$targets, ] }
  grp <- function(sets, rho) for (m in sets) { f <- stats::rnorm(n); X[m, ] <<- sqrt(rho) * rep(f, each = length(m)) + sqrt(1 - rho) * X[m, ] }
  grp(L$cliques, P$clique_rho); grp(L$modules, P$module_rho)
  nl <- integer(G)                                                                            # number of nuisance factors loading on each gene
  for (j in seq_len(P$n_nuis)) { f <- stats::rnorm(n); loaded <- stats::runif(G) < P$nuis_frac; sg <- sample(c(-1, 1), G, replace = TRUE)
    X[loaded, ] <- X[loaded, ] + P$nuis_load * outer(sg[loaded], f); nl <- nl + loaded }
  X / sqrt(1 + P$nuis_load^2 * nl) }

## ---- truths (pair sets, packed index of gl_ut order) ----------------------------------------------------------------------------------
dp4_pairs <- function(genes) { genes <- sort(unique(genes)); cb <- utils::combn(length(genes), 2L); list(i = genes[cb[1L, ]], j = genes[cb[2L, ]]) }
dp4_truth <- function(L) {
  key <- function(i, j) paste(pmin(i, j), pmax(i, j))
  # direct-edge read-out: restricted TF-to-gene universe as the real-data axis (regulators x genes known in the truth: planted regulators and star targets); positives = star edges
  regs <- vapply(L$stars, `[[`, 0L, "reg"); known <- unique(c(regs, unlist(lapply(L$stars, `[[`, "targets"))))
  cand <- do.call(rbind, lapply(regs, function(r) { g <- setdiff(known, r); cbind(pmin(r, g), pmax(r, g)) })); cand <- cand[!duplicated(key(cand[, 1], cand[, 2])), , drop = FALSE]
  pos <- do.call(rbind, lapply(L$stars, function(st) cbind(pmin(st$reg, st$targets), pmax(st$reg, st$targets))))
  star <- wl_pooled_from("star_edges", cand[, 1], cand[, 2], as.integer(key(cand[, 1], cand[, 2]) %in% key(pos[, 1], pos[, 2])))
  # co-membership read-outs: pairs among the genes that belong to at least one group; positive = the two genes share a group (as the project's comembership_pairs)
  comem <- function(sets, name) { up <- dp4_pairs(unlist(sets)); pp <- do.call(rbind, lapply(sets, function(m) { if (length(m) < 2L) return(NULL); cb <- utils::combn(sort(m), 2L); cbind(cb[1L, ], cb[2L, ]) }))
    wl_pooled_from(name, up$i, up$j, as.integer(key(up$i, up$j) %in% key(pp[, 1], pp[, 2]))) }
  list(star = star, comembership = comem(c(L$cliques, L$modules), "comembership"), clique = comem(L$cliques, "cliques"), module = comem(L$modules, "modules")) }

## ---- scorers ----------------------------------------------------------------------------------------------------------------------
dp4_ratio <- function(v, tr) { v[!is.finite(v)] <- 0; ap_fast(v[tr$pidx], tr$label) / mean(tr$label) }   # AUPR over base rate, the project's scorer (pa_ratio)
dp4_rows <- function(v, TR, id, n, s) data.frame(n = n, seed = s, op = id, readout = names(TR), aupr_over_base = vapply(TR, function(tr) dp4_ratio(v, tr), 0), stringsAsFactors = FALSE)
# one simulated compendium: CLR, the registered local operator (keff 10, cap 50, t = 9) and the 13 ladder temperatures (t = 9, clipped Stouffer read-out)
dp4_unit <- function(n, s, threads = 2L, say = function(...) invisible(NULL)) {
  L <- dp4_layout(s); X <- dp4_data(L, n); TR <- dp4_truth(L); G <- L$G; U <- gl_ut(G)
  say(sprintf("n %d seed %d: %d genes, %d structured; truths: star %d pairs (%d pos), co-membership %d (%d), cliques %d (%d), modules %d (%d)", n, s, G, L$n_structured, length(TR$star$label), sum(TR$star$label),
    length(TR$comembership$label), sum(TR$comembership$label), length(TR$clique$label), sum(TR$clique$label), length(TR$module$label), sum(TR$module$label)))
  f <- gl_fit(X, threads); C <- f$clr_scores; f$release(); rm(f, X); rows <- list(dp4_rows(C[U$ut], TR, "CLR", n, s))
  one <- function(P, id) gl_walk(P, DP4$t, function(t, Pt) { rows[[length(rows) + 1L]] <<- dp4_rows(wl_tca_vec(Pt, U), TR, id, n, s) })
  one(gl_make_P(C, GTL$ref$keff, GTL$ref$cap), "local")
  Tm <- gt_topmat(C); for (k in DP4$log2_taus) one(gt_make_P(Tm, 2^k), gt_tau_id(2^k))
  do.call(rbind, rows) }
