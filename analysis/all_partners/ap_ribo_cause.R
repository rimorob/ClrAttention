#!/usr/bin/env Rscript
# Exploratory diagnostic (PI, 26 Dec 2026): why do yeast ribosome pairs lose rank when every gene is a partner? Not for choosing a method.
# Per-gene width, lazy walk 0.5, 9 steps. Partners (top 50 / every gene) x width (the one giving 10 effective partners over the top 50 / over every gene) x read-out:
#   log_z   current: symmetrised log, row z, Stouffer;  log  symmetrised log only;  prob_z  row z of P^9, Stouffer (no log);  prob  symmetrised P^9 only.
# Stated before running: if the logarithm is the cause, the gap between the partner sets closes under prob_z and prob; if width is, it follows width within a partner set.
src <- readLines("analysis/signed_z/sz_run.R"); cut <- grep("^## ---- continuity arms", src); stopifnot(length(cut) == 1L)
eval(parse(text = src[seq_len(cut - 1L)])); stopifnot(O$out == "results/all_partners/cause", ds %in% c("yeast", "kemmeren"))
rm(C); S <- stouffer(sz_normal_z(M)); rm(M); diag(S) <- -Inf; invisible(gc(verbose = FALSE))
rg <- if (ds == "kemmeren") grep("cytoplasmic ribosomal", group_names) else match(c("CPX-1601", "CPX-1599"), group_names); stopifnot(length(rg) == 2L, !anyNA(rg))
isr <- logical(length(pl$label)); isr[pos_rows[apply(Mp, 1, function(r) any(r %in% rg))[sig_of_pos]]] <- TRUE
rib <- sort(unique(unlist(grp[rg]))); oth <- setdiff(seq_len(G), rib)
solve_w <- function(s) { s <- s[is.finite(s)]; f <- function(lt) { p <- exp((s - max(s)) / exp(lt)); p <- p / sum(p); -sum(p * log(pmax(p, 1e-300))) - log(10) }; exp(uniroot(f, c(log(1e-3), log(1e3)), tol = 1e-9)$root) }
top <- t(apply(S, 1, function(s) order(s, decreasing = TRUE)[1:50])); T50 <- matrix(FALSE, G, G); T50[cbind(rep(seq_len(G), 50), as.vector(top))] <- TRUE
W <- list(top50 = vapply(seq_len(G), function(i) solve_w(S[i, top[i, ]]), 0), all = vapply(seq_len(G), function(i) solve_w(S[i, ]), 0)); mx <- apply(S, 1, max)
rowz <- function(X) { diag(X) <- NA; X <- X - rowMeans(X, na.rm = TRUE); X <- X / sqrt(rowSums(X^2, na.rm = TRUE) / (G - 2)); diag(X) <- 0; X }
res <- list(); hi <- floor(sum(pl$label) / 2)
for (pa in c("top50", "all")) for (wi in c("top50", "all")) {
  A <- exp((S - mx) / W[[wi]]); if (pa == "top50") A[!T50] <- 0; A <- A / rowSums(A); e <- exp(-rowSums(A * log(pmax(A, 1e-300)))); P <- 0.5 * A; diag(P) <- diag(P) + 0.5; rm(A)
  gl_walk(P, 9L, function(t, Pt) {
    L <- log(Pt); diag(L) <- NA; L[!is.finite(L)] <- NA; sdr <- apply(L, 1, sd, na.rm = TRUE); mxr <- median(vapply(rib, function(i) median(L[i, setdiff(rib, i)], na.rm = TRUE) - mean(L[i, ], na.rm = TRUE), 0))
    L[is.na(L)] <- min(L, na.rm = TRUE) - 1; ro <- list(log_z = NULL, log = ((L + t(L)) / 2)[U$ut]); rm(L); Z <- rowz(Pt); ro$prob_z <- (Z + t(Z))[U$ut]; rm(Z); ro$prob <- ((Pt + t(Pt)) / 2)[U$ut]; ro$log_z <- symlog_vec(Pt)
    for (r in c("log_z", "log", "prob_z", "prob")) { v <- ro[[r]]; v[!is.finite(v)] <- 0; p <- pt(v); x <- v[pl$pidx]; o <- order(x, decreasing = TRUE)[1:5000]
      res[[length(res) + 1L]] <<- data.frame(dataset = ds, partners = pa, width = wi, readout = r, tf_gene = p[1], comembership = p[2], comembership_no_ribosome = pa_ratio(x[!isr], pl$label[!isr]),
        ribosome_positives_in_top5000 = sum(isr[o]), other_positives_in_top5000 = sum(pl$label[o] == 1 & !isr[o]), median_effective_partners = median(e), eff_ribosome = median(e[rib]),
        log_sd_ribosome_rows = median(sdr[rib]), log_sd_other_rows = median(sdr[oth]), ribosome_log_excess = mxr) } })
  gl_wcsv(do.call(rbind, res), file.path(O$out, sprintf("cause_%s.csv", ds))); invisible(gc(verbose = FALSE)) }
cat("median widths, top50 / all:", median(W$top50), median(W$all), " ribosome:", median(W$top50[rib]), median(W$all[rib]), "\n")
