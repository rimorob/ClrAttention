# Operators shared by mr_run.R and mr_subsets.R (docs/plans/method_refresh_plan.md). Frontier methods: signed score, every gene a partner.
mr_tail_width <- function(S) { G <- nrow(S); k <- floor(sqrt(G - 1)); vapply(seq_len(G), function(i) { s <- sort(S[i, -i], decreasing = TRUE); mean(s[1:k]) - s[k + 1] }, 0) }
mr_attention <- function(S, w) { stopifnot(length(w) %in% c(1L, nrow(S)), all(is.finite(w)), all(w > 0)); diag(S) <- -Inf; A <- exp((S - apply(S, 1, max)) / w); A / rowSums(A) }
mr_lazy <- function(A) { P <- GL$alpha * A; diag(P) <- diag(P) + (1 - GL$alpha); P }
mr_eff <- function(A) exp(-rowSums(A * log(pmax(A, 1e-300))))
mr_stouffer <- function(Z) { S <- (Z + t(Z)) * (1 / sqrt(2)); diag(S) <- 0; S }
# three attention methods and two CLR comparisons from the mutual information; keep(id, packed scores); note(id, attention, widths)
mr_methods <- function(M, U, keep, symlog_vec, note = function(...) NULL) {
  Z <- sz_normal_z(M); keep("clr_euclidean", sqrt(pmax(Z[U$ut], 0)^2 + pmax(Z[U$utT], 0)^2)); S <- mr_stouffer(Z); rm(Z); keep("clr_stouffer_signed", S[U$ut])
  unit <- function(Pt) pd_vecs(gl_zmat(Pt), U)$no
  A <- mr_attention(S, 1); note("unit_all", A, 1); P <- mr_lazy(A); rm(A); gl_walk(P, 9L, function(t, Pt) keep("unit_all", unit(Pt))); rm(P); gc(verbose = FALSE)
  w <- mr_tail_width(S); A <- mr_attention(S, w); note("tail_all", A, w); P <- mr_lazy(A); rm(A); gl_walk(P, 9L, function(t, Pt) keep("tail_all", unit(Pt))); rm(P); gc(verbose = FALSE)
  A <- gl_operator_A(S, HCE$keff, nrow(S) - 1L); note("local_all", A, NA_real_); P <- mr_lazy(A); rm(A, S); gl_walk(P, 9L, function(t, Pt) keep("local_all", symlog_vec(Pt))); invisible(gc(verbose = FALSE)) }
