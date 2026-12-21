# Popularity dial (docs/plans/popularity_dial_plan.md): helpers. DESCRIPTIVE; spent truths. Source from the repo root after analysis/pareto/pa_lib.R.
# Stationary distribution of the sparse lazy operator (power iteration + strongly connected components), the dial through the existing gl_zmat, diagnostics.

# strongly connected components (iterative Tarjan) of the graph of the off-diagonal positive entries of P (edge i -> j for P_ij > 0); closed = no edge leaves the component
pd_scc <- function(P) {
  s <- Matrix::summary(P); keep <- s$i != s$j & s$x > 0; from <- s$i[keep]; to <- s$j[keep]; G <- nrow(P)
  o <- order(from); from <- from[o]; to <- to[o]; ptr <- c(0L, cumsum(tabulate(from, G)))
  index <- integer(G); low <- integer(G); onst <- logical(G); comp <- integer(G); idx <- 0L; ncomp <- 0L; stk <- integer(G); sp <- 0L; cs <- integer(G); pos <- integer(G)
  for (r in seq_len(G)) if (index[r] == 0L) {
    idx <- idx + 1L; index[r] <- idx; low[r] <- idx; sp <- sp + 1L; stk[sp] <- r; onst[r] <- TRUE; pos[r] <- ptr[r]; csp <- 1L; cs[1L] <- r
    while (csp > 0L) {
      v <- cs[csp]
      if (pos[v] < ptr[v + 1L]) {
        pos[v] <- pos[v] + 1L; w <- to[pos[v]]
        if (index[w] == 0L) { idx <- idx + 1L; index[w] <- idx; low[w] <- idx; sp <- sp + 1L; stk[sp] <- w; onst[w] <- TRUE; pos[w] <- ptr[w]; csp <- csp + 1L; cs[csp] <- w }
        else if (onst[w] && index[w] < low[v]) low[v] <- index[w]
      } else {
        if (low[v] == index[v]) { ncomp <- ncomp + 1L; repeat { w <- stk[sp]; sp <- sp - 1L; onst[w] <- FALSE; comp[w] <- ncomp; if (w == v) break } }
        csp <- csp - 1L; if (csp > 0L) { u <- cs[csp]; if (low[v] < low[u]) low[u] <- low[v] }
      } } }
  closed <- rep(TRUE, ncomp); cross <- comp[from] != comp[to]; closed[comp[from[cross]]] <- FALSE
  list(comp = comp, ncomp = ncomp, closed_comp = which(closed), in_closed = closed[comp]) }

# left Perron vector pi P = pi from the uniform start; transient genes set to exactly 0 afterwards. Returns the vector and its convergence record.
pd_pi <- function(P, tol = 1e-12, maxit = 2e6L) {
  G <- nrow(P); Pt <- methods::as(Matrix::t(P), "CsparseMatrix"); pi <- rep(1 / G, G); d1 <- NA_real_; d0 <- NA_real_; it <- 0L
  repeat { q <- as.numeric(Pt %*% pi); d <- sum(abs(q - pi)); pi <- q; it <- it + 1L; d0 <- d1; d1 <- d; if (d < tol || it >= maxit) break }
  sc <- pd_scc(P); pi[!sc$in_closed] <- 0; pi <- pi / sum(pi)
  rate <- d1 / d0; resid <- sum(abs(as.numeric(Pt %*% pi) - pi))
  csz <- tabulate(sc$comp[sc$comp %in% sc$closed_comp], sc$ncomp)[sc$closed_comp]
  # cross-check: sparse eigen solver on the largest closed class
  big <- sc$closed_comp[which.max(csz)]; ix <- which(sc$comp == big); eig_diff <- NA_real_
  if (length(ix) > 2L) eig_diff <- tryCatch({ Pc <- methods::as(Matrix::t(P[ix, ix, drop = FALSE]), "CsparseMatrix"); e <- RSpectra::eigs(Pc, 1L, which = "LM", opts = list(maxitr = 5000, tol = 1e-13)); v <- abs(Re(e$vectors[, 1])); v <- v / sum(v)
    pc <- pi[ix] / sum(pi[ix]); max(abs(v - pc)) }, error = function(e) NA_real_)
  list(pi = pi, iterations = it, converged = d1 < tol, final_change = d1, rate = rate, error_bound = d1 * rate / (1 - rate), residual = resid,
       n_closed_classes = length(sc$closed_comp), largest_closed_class = max(csz), n_transient = sum(!sc$in_closed), n_pi_zero = sum(pi == 0), eigs_max_abs_diff_largest_class = eig_diff) }

# the dial: column-scaled walk matrix P9_ij * pi_j^(-alpha) (non-finite where pi_j = 0 or P9_ij = 0 -> excluded by gl_zmat as unreachable); alpha = 0 returns Pt itself
pd_scale <- function(Pt, pi, alpha) {
  if (alpha == 0) return(Pt)
  w <- ifelse(pi > 0, pi^(-alpha), Inf); Q <- Pt; for (j in seq_len(ncol(Q))) Q[, j] <- Q[, j] * w[j]; Q }
# Stouffer read-outs (packed) of a row-z matrix: clipped (wl_tca_vec arithmetic) and unclipped (tca_unclip of gl_variants)
pd_vecs <- function(Z, U) { z1 <- Z[U$ut]; z2 <- Z[U$utT]; list(yes = (pmax(z1, 0) + pmax(z2, 0)) / sqrt(2), no = (z1 + z2) / sqrt(2)) }

# mean over rows of the within-row Pearson correlation of the row z-score Z with log pi_j over the reachable columns with pi_j > 0 (rows with >= 3 such columns); chunked
pd_rowcor <- function(Z, Pt, pi) {
  G <- nrow(Pt); okc <- pi > 0; l <- ifelse(okc, log(pi), 0); res <- rep(NA_real_, G)
  for (s in seq(1L, G, by = 400L)) { r <- s:min(G, s + 399L); M <- (Pt[r, , drop = FALSE] > 0); M[cbind(seq_along(r), r)] <- FALSE; M[, !okc] <- FALSE; M <- M * 1
    Zm <- Z[r, , drop = FALSE] * M; n <- rowSums(M); sz <- rowSums(Zm); sl <- as.numeric(M %*% l); sll <- as.numeric(M %*% l^2); szl <- as.numeric(Zm %*% l); szz <- rowSums(Zm^2)
    vz <- szz - sz^2 / n; vl <- sll - sl^2 / n; cv <- szl - sz * sl / n; ok <- n >= 3 & vz > 0 & vl > 1e-14; res[r][ok] <- (cv / sqrt(vz * vl))[ok] }
  c(mean = mean(res, na.rm = TRUE), n_rows = sum(!is.na(res))) }

# left Perron vector by a direct sparse solve (no iteration), used when the power iteration is too slow (rate near 1). Same definition as pd_pi (from the uniform start):
# each closed communicating class c gets its own stationary vector (sparse LU of pi_c (P_cc - I) = 0 with one state pinned), weighted by the mass the uniform start puts into the class
# ((class size + absorption probabilities of the transient genes into it) / G); transient genes get exactly 0. Residual |pi P - pi|_1 is reported.
pd_pi_direct <- function(P) {
  G <- nrow(P); sc <- pd_scc(P); cls <- sc$closed_comp; pi <- numeric(G); inA <- Matrix::colSums(P); mass <- numeric(length(cls)); trans <- which(!sc$in_closed); solve_s <- 0
  stat <- lapply(seq_along(cls), function(k) { ix <- which(sc$comp == cls[k]); n <- length(ix); if (n == 1L) return(list(ix = ix, x = 1))
    Pcc <- P[ix, ix, drop = FALSE]; pin <- which.max(inA[ix]); oth <- setdiff(seq_len(n), pin); A <- Matrix::t(Pcc) - Matrix::Diagonal(n)
    x <- numeric(n); x[pin] <- 1; x[oth] <- as.numeric(Matrix::solve(A[oth, oth, drop = FALSE], -A[oth, pin])); x <- abs(x) / sum(abs(x)); list(ix = ix, x = x) })
  if (length(trans)) { memb <- Matrix::sparseMatrix(i = which(sc$in_closed), j = match(sc$comp[sc$in_closed], cls), x = 1, dims = c(G, length(cls)))
    PTC <- P[trans, , drop = FALSE] %*% memb; PTT <- P[trans, trans, drop = FALSE]; Bm <- Matrix::solve(Matrix::Diagonal(length(trans)) - PTT, PTC); absorbed <- Matrix::colSums(Bm) } else absorbed <- numeric(length(cls))
  for (k in seq_along(cls)) { mass[k] <- (length(stat[[k]]$ix) + absorbed[k]) / G; pi[stat[[k]]$ix] <- mass[k] * stat[[k]]$x }
  pi <- pi / sum(pi); Pt <- methods::as(Matrix::t(P), "CsparseMatrix"); resid <- sum(abs(as.numeric(Pt %*% pi) - pi)); csz <- vapply(stat, function(s) length(s$ix), 0L)
  big <- which.max(csz); eig_diff <- NA_real_
  if (csz[big] > 2L) eig_diff <- tryCatch({ ix <- stat[[big]]$ix; Pc <- methods::as(Matrix::t(P[ix, ix, drop = FALSE]), "CsparseMatrix"); e <- RSpectra::eigs(Pc, 1L, which = "LM", opts = list(maxitr = 5000, tol = 1e-13)); v <- abs(Re(e$vectors[, 1])); v <- v / sum(v)
    max(abs(v - stat[[big]]$x)) }, error = function(e) NA_real_)
  list(pi = pi, iterations = NA_integer_, converged = resid < 1e-12, final_change = NA_real_, rate = NA_real_, error_bound = NA_real_, residual = resid, n_closed_classes = length(cls), largest_closed_class = max(csz), n_transient = length(trans), n_pi_zero = sum(pi == 0),
       eigs_max_abs_diff_largest_class = eig_diff, method = "direct sparse solve") }
