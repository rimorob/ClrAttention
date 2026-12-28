# Principal investigator's version: pathways out of gene a = principal components of its neighbourhood; distance = decline along each.
# For gene a: remove a's profile from every other gene, weight each gene by its squared correlation with a, take the components that
# exceed the largest eigenvalue of shuffled residuals. Each partner belongs to the pathway it loads on most.
# Same simulated networks as ap_path_distance_sim.R (sourced functions), 100 sampled genes per network.
src <- readLines("analysis/all_partners/ap_path_distance_sim.R"); eval(parse(text = src[grep("^auc", src)]))
net <- function(G, N, noise, extra, seed) { set.seed(seed); B <- matrix(0, G, G); deg <- rep(1, G)
  for (i in 2:G) { k <- min(i - 1, 1 + rpois(1, extra)); p <- if (i == 2) 1L else sample.int(i - 1, k, prob = deg[1:(i - 1)])
    w <- runif(k, .5, .9) * sample(c(-1, 1), k, TRUE); B[i, p] <- w / max(1, sqrt(sum(w^2)) / .9); deg[p] <- deg[p] + 1 }
  X <- matrix(0, G, N); for (i in 1:G) { m <- if (i > 1) drop(B[i, 1:(i - 1), drop = FALSE] %*% X[1:(i - 1), , drop = FALSE]) else 0
    X[i, ] <- m + rnorm(N, sd = sqrt(max(.05, 1 - sum(B[i, ]^2)))); X[i, ] <- as.numeric(scale(X[i, ])) }
  Y <- t(scale(t(sqrt(1 - noise) * X + sqrt(noise) * matrix(rnorm(G * N), G)))) / sqrt(N - 1)
  A <- (B != 0) | t(B != 0); A2 <- (A %*% A) > 0 & !A; diag(A2) <- FALSE; list(Y = Y, A = A, A2 = A2) }
one <- function(G, N, noise, extra, seed) { z <- net(G, N, noise, extra, seed); Y <- z$Y; C <- tcrossprod(Y); L <- log(pmax(C^2, 1e-8)); diag(L) <- -Inf
  gs <- sample.int(G, 100); W <- lapply(gs, function(a) { r <- C[a, ]; R <- Y - outer(r, Y[a, ]); R <- R / sqrt(rowSums(R^2)); R[a, ] <- 0
    M <- R * abs(r); M[a, ] <- 0; e <- eigen(crossprod(M), symmetric = TRUE); Ms <- t(apply(M, 1, sample)); lim <- eigen(crossprod(Ms), symmetric = TRUE, only.values = TRUE)$values[1]
    m <- max(1, sum(e$values > lim)); S <- R %*% e$vectors[, 1:m, drop = FALSE]
    # signed pathway label: component and side, so opposite directions are separate pathways
    side <- sign(S * sign(r)); k <- max.col(abs(S)); lab <- paste(k, side[cbind(1:G, k)]); lab[a] <- NA
    s <- L[a, ]; lead <- ave(ifelse(is.na(lab), -Inf, s), lab, FUN = max); expl <- apply(L + rep(s, each = G), 1, max)
    d1 <- z$A[a, ]; d2 <- z$A2[a, ]; oth <- !d1; oth[a] <- FALSE
    # distinct true pathways: do the two-step partners share a label with the one-step gene they pass through?
    T2 <- which(d2); via <- vapply(T2, function(c) { v <- which(d1 & z$A[c, ]); any(lab[v] == lab[c]) }, NA)
    data.frame(a = a, m = m, s = s, drop = s - lead, resid = s - expl, d = ifelse(d1, 1, ifelse(d2, 2, 3)), same = replace(rep(NA, G), T2, via), chance = replace(rep(NA, G), T2, vapply(T2, function(c) { v <- which(d1 & z$A[c, ]); mean(lab[-a] %in% lab[v]) }, 0)))[-a, ] })
  D <- do.call(rbind, W); o <- function(v) c(auc(v[D$d == 1], v[D$d == 2]), auc(v[D$d == 1], v[D$d > 1]))
  # combination by equal rank average, no fitted weight
  rk <- function(v) rank(v) / length(v)
  c(strength = o(D$s), along_pathway = o(D$drop), two_step_residual = o(D$resid), strength_plus_pathway = o(rk(D$s) + rk(D$drop)), n_pathways = median(D$m), same_pathway = mean(D$same, na.rm = TRUE), chance = mean(D$chance, na.rm = TRUE)) }
g <- expand.grid(noise = c(0, .2, .4), extra = c(0, 1))
o <- do.call(rbind, parallel::mclapply(1:6, function(k) rowMeans(sapply(1:2, function(s) one(300, 300, g[k, 1], g[k, 2], s))), mc.cores = 6))
r <- cbind(g, round(o, 3)); options(width = 250); print(r); write.csv(r, "results/all_partners/path_distance/pathway_simulation.csv", row.names = FALSE)
