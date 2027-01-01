# The two final (frontier) methods: signed Stouffer CLR read as attention over
# every other gene, a lazy random walk of 9 steps, and a read-out of the walk.
#
# Shared construction (attention_unit_width, attention_local_width):
#   first score   S = signed Stouffer CLR, no clipping (clr_calibrate(combine = "stouffer"))
#   attention     softmax over every other gene (no partner limit), rows sum to 1,
#                 zero weight on the gene itself
#   walk          P = 0.5 I + 0.5 A;  P^steps
# They differ in the attention width and the read-out:
#   unit width    exp(S / 1) per row;  read-out = row z-scores of log P^steps,
#                 then (z + t(z)) / sqrt(2)
#   local width   width per gene set so that the gene has `partners` effective
#                 partners (the existing softmax code, cap = NULL);
#                 read-out = symmetrised log P^steps, row z-scores of that,
#                 then (z + t(z)) / sqrt(2)  (the "symmetrised-log" read-out)
# Reference implementation: analysis/method_refresh/mr_lib.R (mr_methods), which
# calls gl_walk, gl_zmat, gl_operator_A, pd_vecs and symlog_vec.
#
# Memory: all work is done in blocks of columns and in place, so apart from the
# caller's S the only full-size matrices are those of the walk (see the
# documentation of the exported functions).

#' Final method with a fixed attention width of 1
#'
#' Reads the signed Stouffer CLR scores as attention over every other gene
#' (no partner limit, no clipping), walks 9 lazy steps, and reads out the walk
#' as row z-scores of the log of the walk matrix, combined across the two
#' directions.
#'
#' The steps are:
#' \enumerate{
#'   \item Attention: each gene attends to every other gene with weight
#'     proportional to \eqn{\exp(S_{ij} / w)} with attention width \eqn{w = 1};
#'     rows sum to 1 and a gene gives itself no weight.
#'   \item Lazy walk \eqn{P = 0.5 I + 0.5 A}, then \eqn{P^{steps}}.
#'   \item Read-out: each row of \eqn{\log P^{steps}} is turned into a z-score
#'     over the other genes (mean and standard deviation with \eqn{G - 1}
#'     divisor; entries with probability exactly 0 are left out and score 0),
#'     and the result is \eqn{(z_{ij} + z_{ji}) / \sqrt{2}}, with no clipping.
#' }
#' \eqn{P^{steps}} is formed by repeated squaring (for 9 steps: \eqn{P^2},
#' \eqn{P^4}, \eqn{P^8}, \eqn{P^9}, four matrix products).
#'
#' \strong{Memory.} Matrices are dense and of size \eqn{G \times G}. Apart from
#' \code{S}, which the caller holds, at most three \eqn{G \times G} double
#' matrices exist at any time (for 9 steps: \eqn{P}, \eqn{P^2}, \eqn{P^4}; then
#' \eqn{P}, \eqn{P^4}, \eqn{P^8}; then \eqn{P}, \eqn{P^8}, \eqn{P^9}), so the
#' peak is about four matrices in all; the read-out holds two briefly, then one.
#' For 20,349 genes one matrix is 3.3 GB. The element-wise work runs over blocks
#' of columns, so its temporary vectors are small. Memory is not released to
#' the operating system until R's garbage collector runs; the functions call it
#' after each product.
#'
#' \strong{Threads.} The cost is the matrix products, done by the linear algebra
#' library R is linked to. \code{threads} sets its thread count for the call
#' when the package \pkg{RhpcBLASctl} is installed; otherwise the library's own
#' setting holds (for OpenBLAS, set the environment variable
#' \code{OPENBLAS_NUM_THREADS} before starting R) and a warning says so.
#'
#' @param S symmetric, finite, square numeric matrix of first scores: the
#'   signed Stouffer CLR scores, for example from
#'   \code{\link{clr_calibrate}(mi, combine = "stouffer")} (the default) or
#'   \code{ClrAttention$calibrate(combine = "stouffer", clip = FALSE)}. The
#'   diagonal is ignored. At least 3 genes.
#' @param steps number of lazy walk steps (default 9).
#' @param threads number of threads for the matrix products, or \code{NULL}
#'   (default) to leave the library's setting alone; see Details.
#' @return symmetric G x G numeric matrix of scores (higher = stronger
#'   relation) with zero diagonal and the dimnames of \code{S}. Scores can be
#'   negative.
#' @seealso \code{\link{attention_local_width}}, \code{\link{clr_calibrate}}
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(40 * 60), 40, 60)
#' S <- clr_calibrate(bspline_mi(X, bins = 6, threads = 1))
#' R <- attention_unit_width(S)
#' dim(R)
#' @export
attention_unit_width <- function(S, steps = 9, threads = NULL) {
  .fm_method(S, steps, threads, local = FALSE, partners = NULL)
}

#' Final method with a per-gene attention width
#'
#' As \code{\link{attention_unit_width}}, but each gene's attention width is set
#' so that the gene has \code{partners} effective partners (the exponential of
#' the entropy of its attention weights), and the walk is read out with the
#' symmetrised-log read-out.
#'
#' The steps are:
#' \enumerate{
#'   \item Attention: softmax over every other gene with a per-gene width found
#'     by bisection so that the effective number of partners is
#'     \code{partners} (a gene with \code{partners} or fewer other genes attends
#'     to them equally). This is the package's softmax code with no partner
#'     limit (\code{softmax_cap = NULL}); the weights on the gene itself are 0.
#'   \item Lazy walk \eqn{P = 0.5 I + 0.5 A}, then \eqn{P^{steps}}.
#'   \item Read-out: the log of \eqn{P^{steps}} is averaged with its transpose
#'     over the entries that are finite in each direction (a pair with neither
#'     direction finite gets the smallest average minus 1); row z-scores are
#'     taken of that (as in \code{\link{attention_unit_width}}), and the result
#'     is \eqn{(z_{ij} + z_{ji}) / \sqrt{2}}, with no clipping.
#' }
#'
#' Memory and threads are as for \code{\link{attention_unit_width}} (at most
#' three \eqn{G \times G} matrices besides \code{S} during the walk). The
#' bisection for the attention widths is a loop over genes in R and is the
#' slowest step for very large \eqn{G}; it does not use \code{threads}.
#'
#' @inheritParams attention_unit_width
#' @param partners effective number of partners per gene (default 10); must be
#'   greater than 1.
#' @return symmetric G x G numeric matrix of scores with zero diagonal and the
#'   dimnames of \code{S}. Scores can be negative.
#' @seealso \code{\link{attention_unit_width}}, \code{\link{clr_calibrate}}
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(40 * 60), 40, 60)
#' S <- clr_calibrate(bspline_mi(X, bins = 6, threads = 1))
#' R <- attention_local_width(S, partners = 5)
#' dim(R)
#' @export
attention_local_width <- function(S, partners = 10, steps = 9, threads = NULL) {
  if (!is.numeric(partners) || length(partners) != 1L || is.na(partners) ||
      !(partners > 1))
    stop("partners must be a single number greater than 1")
  .fm_method(S, steps, threads, local = TRUE, partners = partners)
}

## ---- shared construction ----------------------------------------------------

.fm_method <- function(S, steps, threads, local, partners) {
  .fm_check_scores(S)
  if (!is.numeric(steps) || length(steps) != 1L || is.na(steps) ||
      steps < 1 || steps != round(steps))
    stop("steps must be a single whole number >= 1")
  steps <- as.integer(steps)
  G <- nrow(S)
  restore <- .fm_blas_threads(threads)
  on.exit(restore(), add = TRUE)

  box <- new.env(parent = emptyenv())
  box$M <- .fm_attention(S, local, partners, lazy = TRUE)
  invisible(gc(verbose = FALSE))

  .fm_power(box, steps)           # box$M <- P^steps
  if (local) .fm_symlog_readout(box) else .fm_row_z(box, log_it = TRUE)
  .fm_symmetrise(box)
  out <- box$M
  box$M <- NULL
  if (!is.null(dimnames(S))) dimnames(out) <- dimnames(S)
  out
}

# The attention matrix A (lazy = FALSE) or the lazy walk matrix P = 0.5 I + 0.5 A
# (lazy = TRUE), built row by row so that nothing but the result is allocated at
# full size. Row i: softmax over every other gene; weight 0 on gene i.
.fm_attention <- function(S, local, partners, lazy) {
  G <- nrow(S)
  fin <- function(a, i) {                # scale, then the lazy step
    if (lazy) { a <- 0.5 * a; a[i] <- a[i] + 0.5 }
    a
  }
  if (local) {
    A <- .softmax_rows(S, keff = partners, cap = NULL)
    for (i in seq_len(G)) {
      a <- A[i, ]
      rs <- sum(a)
      if (rs > 0) a <- a / rs else a[i] <- 1     # the finishing step of build_operator
      A[i, ] <- fin(a, i)
    }
  } else {
    A <- matrix(0, G, G)
    for (i in seq_len(G)) {
      r <- S[i, ]
      r[i] <- -Inf
      e <- exp(r - max(r))                        # attention width 1
      A[i, ] <- fin(e / sum(e), i)
    }
  }
  A
}

# P^steps by repeated squaring (odd step: one more product with P). Each power
# is dropped as soon as nothing later needs it. Replaces box$M by P^steps.
.fm_power <- function(box, steps) {
  if (steps == 1L) return(invisible(NULL))
  chain <- steps                                  # 9 -> 9, 8, 4, 2, 1
  while (chain[1L] > 1L) {
    k <- chain[1L]
    chain <- c(if (k %% 2L == 0L) k %/% 2L else k - 1L, chain)
  }
  P <- box$M; box$M <- NULL
  cur <- P                                         # power chain[1] = 1
  for (pos in 2:length(chain)) {
    nxt <- if (chain[pos] %% 2L == 0L) cur %*% cur else cur %*% P
    cur <- nxt; rm(nxt)
    # P is needed again only while a later step is odd
    if (!any(chain[-seq_len(pos)] %% 2L == 1L)) P <- NULL
    invisible(gc(verbose = FALSE))
  }
  box$M <- cur
  invisible(NULL)
}

# columns in blocks of at most 1000 and at most about 2e7 entries (160 MB) per
# column block; options(clr.final_block =) overrides the width (used by the
# tests to force several blocks)
.fm_blocks <- function(G) {
  w <- getOption("clr.final_block", min(1000L, max(64L, as.integer(2e7 %/% G))))
  w <- max(1L, min(as.integer(w), G))
  split(seq_len(G), ceiling(seq_len(G) / w))
}

# Row z-scores of box$M (of log(box$M) when log_it), in place (box is an
# environment so that the matrix has a single reference while it is modified). Entries that are
# not finite after the log (probability 0) and the diagonal are left out of the
# mean and standard deviation (mean over n entries, sd with n - 1) and score 0,
# the same arithmetic as gl_zmat of the analysis code.
.fm_row_z <- function(box, log_it = FALSE, prep = NULL) {
  M <- box$M; box$M <- NULL          # a local, single reference: modified in place
  G <- nrow(M)
  if (log_it) { M <- log(M); invisible(gc(verbose = FALSE)) }
  blocks <- .fm_blocks(G)
  rs <- numeric(G); n <- numeric(G)
  for (J in blocks) {
    x <- M[, J, drop = FALSE]
    if (!is.null(prep)) x <- prep(x)
    x[!is.finite(x)] <- NA_real_
    x[cbind(J, seq_along(J))] <- NA_real_
    M[, J] <- x
    rs <- rs + rowSums(x, na.rm = TRUE); n <- n + rowSums(!is.na(x))
  }
  mu <- rs / n
  ss <- numeric(G)
  for (J in blocks) {
    x <- M[, J, drop = FALSE] - mu
    ss <- ss + rowSums(x^2, na.rm = TRUE)
    M[, J] <- x
  }
  sdv <- sqrt(ss / (n - 1))
  for (J in blocks) {
    x <- M[, J, drop = FALSE] / sdv
    x[is.na(x)] <- 0
    M[, J] <- x
  }
  box$M <- M; rm(M)
  invisible(gc(verbose = FALSE))
  invisible(NULL)
}

# (z + t(z)) / sqrt(2) in place over block pairs, zero diagonal
.fm_symmetrise <- function(box) {
  M <- box$M; box$M <- NULL
  G <- nrow(M)
  blocks <- .fm_blocks(G)
  for (a in seq_along(blocks)) for (b in a:length(blocks)) {
    I <- blocks[[a]]; J <- blocks[[b]]
    s <- (M[I, J, drop = FALSE] + t(M[J, I, drop = FALSE])) / sqrt(2)
    M[I, J] <- s
    if (b != a) M[J, I] <- t(s)
  }
  for (J in blocks) M[cbind(J, J)] <- 0        # diagonal entries (j, j)
  box$M <- M; rm(M)
  invisible(gc(verbose = FALSE))
  invisible(NULL)
}

# Symmetrised-log read-out, then row z-scores, in place on box$M = P^steps.
.fm_symlog_readout <- function(box) {
  M <- box$M; box$M <- NULL
  G <- nrow(M)
  blocks <- .fm_blocks(G)
  M <- log(M); invisible(gc(verbose = FALSE))
  for (J in blocks) {                               # non-finite and diagonal: unreachable
    x <- M[, J, drop = FALSE]
    x[!is.finite(x)] <- NA_real_
    x[cbind(J, seq_along(J))] <- NA_real_
    M[, J] <- x
  }
  # a = mean of the two directions over those that are finite; neither: NA
  mn <- Inf
  for (a in seq_along(blocks)) for (b in a:length(blocks)) {
    I <- blocks[[a]]; J <- blocks[[b]]
    X <- M[I, J, drop = FALSE]; Y <- t(M[J, I, drop = FALSE])
    fx <- !is.na(X); fy <- !is.na(Y); nn <- fx + fy
    X[!fx] <- 0; Y[!fy] <- 0
    s <- (X + Y) / nn
    s[nn == 0] <- NA_real_
    if (any(!is.na(s))) mn <- min(mn, min(s, na.rm = TRUE))
    M[I, J] <- s
    if (b != a) M[J, I] <- t(s)
  }
  if (!is.finite(mn)) mn <- 0
  box$M <- M; rm(M)
  # undefined pairs (and the diagonal) get the smallest average minus 1; the
  # analysis code then exponentiates and takes the log again, kept here so the
  # arithmetic is the same
  .fm_row_z(box, prep = function(x) { x[is.na(x)] <- mn - 1; log(exp(x)) })
  invisible(NULL)
}

## ---- checks -----------------------------------------------------------------

.fm_check_scores <- function(S) {
  if (!is.matrix(S) || !is.numeric(S)) stop("S must be a numeric matrix")
  G <- nrow(S)
  if (G != ncol(S)) stop("S must be square (", G, " x ", ncol(S), ")")
  if (G < 3L) stop("S must have at least 3 genes")
  blocks <- .fm_blocks(G)
  scale <- 0
  for (J in blocks) {
    x <- S[, J, drop = FALSE]
    if (!all(is.finite(x))) stop("S must not contain NA, NaN or Inf")
    scale <- max(scale, abs(x))
  }
  tol <- 1e-8 * max(1, scale)
  for (a in seq_along(blocks)) for (b in a:length(blocks)) {
    d <- max(abs(S[blocks[[a]], blocks[[b]], drop = FALSE] -
                 t(S[blocks[[b]], blocks[[a]], drop = FALSE])))
    if (d > tol) stop("S must be symmetric (largest asymmetry ", signif(d, 3), ")")
  }
  invisible(TRUE)
}

# Set the matrix-product thread count for one call; returns a function that
# restores it. Needs RhpcBLASctl, otherwise warns when threads is given.
.fm_blas_threads <- function(threads) {
  if (is.null(threads)) return(function() NULL)
  if (!is.numeric(threads) || length(threads) != 1L || is.na(threads) || threads < 1)
    stop("threads must be NULL or a single number >= 1")
  if (!requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    warning("threads not applied: install RhpcBLASctl, or set OPENBLAS_NUM_THREADS ",
            "before starting R", call. = FALSE)
    return(function() NULL)
  }
  old <- RhpcBLASctl::blas_get_num_procs()
  RhpcBLASctl::blas_set_num_threads(as.integer(threads))
  function() RhpcBLASctl::blas_set_num_threads(old)
}
