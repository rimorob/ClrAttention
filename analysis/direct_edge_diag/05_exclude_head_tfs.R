#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive; POST-HOC: the TFs excluded here were identified by looking at the head of the rankings in 04_head_detail.R, so this is a description of where the
# deficit sits, not a test). Pooled direct-edge AUPR ratio (same pairs / truth as the original metric; ratio = AP / base rate of the remaining pairs) after removing every pair that
# involves (i) the TF supplying most of the top-100 pairs of tcaCLR and tcaCLR2, (ii) the union of the TFs in the top 100 of tcaCLR and tcaCLR2, (iii) a null: one TF drawn at random
# (100 draws, seed 20261122; median and range of the ratio per method).
#   nice -n 19 Rscript analysis/direct_edge_diag/05_exclude_head_tfs.R --matrix m3d|ecomac
source("analysis/direct_edge_diag/lib.R")
O <- tsb_args(list(matrix = "", out = "results/direct_edge_diag")); ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac"))
K <- load_cache(ds, O$out); G <- K$G; genes <- K$genes; S <- K$S; rows <- list(); set.seed(20261122L)
for (tr in names(K$U)) { u <- K$U[[tr]]; i <- u$i; j <- u$j; lab <- u$label; isTF <- logical(G); isTF[u$tfs] <- TRUE
  V <- lapply(S[METH], function(x) x[cbind(i, j)])
  tf_of <- function(idx) ifelse(isTF[i[idx]], i[idx], j[idx])
  head100 <- lapply(c("tcaCLR", "tcaCLR2"), function(m) tf_of(order(V[[m]], decreasing = TRUE, method = "radix")[1:100])); names(head100) <- c("tcaCLR", "tcaCLR2")
  main <- as.integer(names(which.max(table(unlist(head100))))); un <- sort(unique(unlist(head100)))
  cat(sprintf("%s %s: main head TF %s; union of the top-100 TFs of tcaCLR/tcaCLR2: %s\n", ds, tr, genes[main], paste(genes[un], collapse = ",")))
  ratio <- function(ex) { keep <- !(i %in% ex | j %in% ex); vapply(V, function(v) ap_fast(v[keep], lab[keep]) / mean(lab[keep]), 0) }
  add <- function(label, r, extra = NA) for (m in METH) rows[[length(rows) + 1L]] <<- data.frame(dataset = ds, truth = tr, exclusion = label, method = m, ratio = r[[m]], stringsAsFactors = FALSE)
  add("none (original)", ratio(integer(0))); add(sprintf("excl %s (main head TF)", genes[main]), ratio(main)); add(sprintf("excl union of top-100 TFs (%s)", paste(genes[un], collapse = "+")), ratio(un))
  nul <- do.call(rbind, lapply(1:100, function(r) ratio(sample(u$tfs, 1L))))
  for (m in METH) rows[[length(rows) + 1L]] <- data.frame(dataset = ds, truth = tr, exclusion = "null: one random TF removed (median over 100 draws)", method = m, ratio = stats::median(nul[, m]), stringsAsFactors = FALSE)
  for (m in METH) rows[[length(rows) + 1L]] <- data.frame(dataset = ds, truth = tr, exclusion = "null: one random TF removed (min over 100 draws)", method = m, ratio = min(nul[, m]), stringsAsFactors = FALSE)
  for (m in METH) rows[[length(rows) + 1L]] <- data.frame(dataset = ds, truth = tr, exclusion = "null: one random TF removed (max over 100 draws)", method = m, ratio = max(nul[, m]), stringsAsFactors = FALSE) }
x <- do.call(rbind, rows); utils::write.csv(x, file.path(O$out, sprintf("exclude_head_tfs_%s.csv", ds)), row.names = FALSE)
options(width = 250, digits = 3); for (tr in names(K$U)) { y <- x[x$truth == tr, ]; cat("\n", ds, tr, "\n"); print(reshape(y[, c("exclusion", "method", "ratio")], idvar = "exclusion", timevar = "method", direction = "wide"), row.names = FALSE) }
