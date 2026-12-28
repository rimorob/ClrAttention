# Simulated networks with known distances. For each gene a, partial least squares with a's own expression as the response and all other
# genes as predictors; components = pathways out of a. Score of partner c = |coefficient|, averaged over the two directions.
# Number of components: smallest 5-fold held-out prediction error, 1 to 8. Comparators: |correlation|, network deconvolution (Feizi 2013 formula).
src <- readLines("analysis/all_partners/ap_path_distance_sim.R"); eval(parse(text = src[grep("^auc", src)]))
s2 <- readLines("analysis/all_partners/ap_pathway_pc_sim.R"); i <- grep("^net <-", s2); j <- grep("^one <-", s2) - 1; eval(parse(text = s2[i:j]))
pls <- function(X, y, M) { E <- X; f <- y; W <- P <- NULL; q <- NULL; B <- matrix(0, ncol(X), M)      # one-response partial least squares
  for (m in 1:M) { w <- drop(crossprod(E, f)); w <- w / sqrt(sum(w^2)); t <- drop(E %*% w); tt <- sum(t^2); p <- drop(crossprod(E, t)) / tt; q <- c(q, sum(f * t) / tt)
    E <- E - tcrossprod(t, p); f <- f - t * q[m]; W <- cbind(W, w); P <- cbind(P, p); B[, m] <- W %*% solve(crossprod(P, W), q) }; B }
one <- function(G, N, noise, extra, seed, M = 8) { z <- net(G, N, noise, extra, seed); Y <- t(z$Y) * sqrt(N - 1); fold <- sample(rep(1:5, length.out = N))
  C <- crossprod(Y) / (N - 1); ms <- integer(G); S <- array(0, c(G, G, M)); Sb <- matrix(0, G, G)
  for (a in 1:G) { X <- Y[, -a]; y <- Y[, a]; e <- rowSums(sapply(1:5, function(k) { o <- fold == k; colSums((y[o] - X[o, ] %*% pls(X[!o, ], y[!o], M))^2) }))
    B <- abs(pls(X, y, M)); ms[a] <- which.min(e); S[a, -a, ] <- B; Sb[a, -a] <- B[, ms[a]] }
  D <- abs(C); diag(D) <- 0; ev <- eigen(D, symmetric = TRUE); b <- .95; lam <- ev$values; al <- min(b / ((1 - b) * max(lam)), -b / ((1 + b) * min(lam))); l <- al * lam; ND <- ev$vectors %*% (l / (1 + l) * t(ev$vectors))
  U <- upper.tri(C); d1 <- z$A & U; d2 <- z$A2 & U; no <- !z$A & U; sy <- function(Q) (Q + t(Q)) / 2
  ap <- function(v, l) { o <- order(-v); l <- l[o]; mean((cumsum(l) / seq_along(l))[l]) }
  o <- function(Q) c(auc(Q[d1], Q[d2]), auc(Q[d1], Q[no]), ap(Q[U], z$A[U]))
  r <- c(cor = o(abs(C)), nd = o(ND), pls = o(sy(Sb)), pls2 = o(sy(S[, , 2])), pls4 = o(sy(S[, , 4])), comps = median(ms)); names(r) <- sub("1$", ".1v2", sub("(cor|nd|pls|pls2|pls4)2$", "\\1.1vMore", sub("(cor|nd|pls|pls2|pls4)3$", "\\1.avgPrec", names(r)))); r }
g <- expand.grid(noise = c(0, .2, .4), extra = c(0, 1))
o <- parallel::mclapply(seq_len(nrow(g) * 2), function(k) { v <- (k - 1) %/% 2 + 1; one(300, 300, g[v, 1], g[v, 2], (k - 1) %% 2 + 1) }, mc.cores = 12)
ok <- !vapply(o, inherits, NA, "try-error"); if (!all(ok)) print(o[!ok])
r <- do.call(rbind, lapply(1:nrow(g), function(v) c(unlist(g[v, ]), round((o[[2 * v - 1]] + o[[2 * v]]) / 2, 3)))); options(width = 250); print(t(r)); write.csv(r, "results/all_partners/path_distance/pls_simulation.csv", row.names = FALSE)
