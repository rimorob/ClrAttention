# Feasibility: tell one-step from two-step pairs by strength alone, or by strength minus the best two-step explanation?
# Simulated linear networks with known distances; noise = share of each gene's measured variance that is measurement noise.
auc <- function(p, n) { r <- rank(c(p, n)); (sum(r[seq_along(p)]) - length(p) * (length(p) + 1) / 2) / length(p) / length(n) }
sim <- function(G, N, noise, extra, seed) { set.seed(seed)
  B <- matrix(0, G, G); deg <- rep(1, G)                       # gene i is driven by earlier genes, preferentially hubs
  for (i in 2:G) { k <- min(i - 1, 1 + rpois(1, extra)); p <- if (i == 2) 1L else sample.int(i - 1, k, prob = deg[1:(i - 1)])
    w <- runif(k, .5, .9) * sample(c(-1, 1), k, TRUE); B[i, p] <- w / max(1, sqrt(sum(w^2)) / .9); deg[p] <- deg[p] + 1 }
  X <- matrix(0, G, N); for (i in 1:G) { m <- if (i > 1) drop(B[i, 1:(i - 1), drop = FALSE] %*% X[1:(i - 1), , drop = FALSE]) else 0
    X[i, ] <- m + rnorm(N, sd = sqrt(max(.05, 1 - sum(B[i, ]^2)))); X[i, ] <- as.numeric(scale(X[i, ])) }
  Y <- sqrt(1 - noise) * X + sqrt(noise) * matrix(rnorm(G * N), G)
  L <- log(pmax(cor(t(Y))^2, 1e-8)); diag(L) <- -Inf
  A <- (B != 0) | t(B != 0); A2 <- (A %*% A) > 0 & !A; diag(A2) <- FALSE
  E <- matrix(0, G, G); for (a in 1:G) E[a, ] <- apply(L + rep(L[a, ], each = G), 1, max)   # best two-step product, log scale
  U <- upper.tri(A); d1 <- which(A & U); d2 <- which(A2 & U); far <- which(!A & !A2 & U); R <- L - E
  o <- function(M) c(auc(M[d1], M[d2]), auc(M[d1], c(M[d2], M[far])))
  c(strength = o(L), residual = o(R), excess2 = median(exp(R[d2])), sd1 = sd(L[d1]), gap = median(L[d1]) - median(L[d2])) }
g <- expand.grid(noise = c(0, .2, .4), extra = c(0, 1)); 
o <- t(apply(g, 1, function(v) rowMeans(sapply(1:3, function(s) sim(600, 500, v[1], v[2], s)))))
colnames(o) <- c("strength_1v2", "strength_1vMore", "residual_1v2", "residual_1vMore", "median_ratio_at_2", "sd_log_strength_d1", "gap_d1_d2")
r <- cbind(g, round(o, 3)); print(r); write.csv(r, "results/all_partners/path_distance/simulation.csv", row.names = FALSE)
