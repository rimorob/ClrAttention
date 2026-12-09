# V2 as the TF-to-gene method (docs/plans/v2_tf_edge_test_plan.md, with its Amendment). Shared helpers. Source from the repo root.
# Reused unchanged: analysis/direct_edge_defect/lib.R (-> hc_lib / gt_lib V2 operator / wl_lib loaders, wl_eval, wl_tca_vec; wap_prep / wap; dd_same_operon), analysis/regulondb.R (edge_universe),
# analysis/scoreboard/sb_lib.R (sb_per_tf_median_auroc: the per-TF AUROC definition, TFs with at least 3 known targets).
suppressPackageStartupMessages(source("analysis/direct_edge_defect/lib.R")); source("analysis/regulondb.R"); source("analysis/scoreboard/sb_lib.R")
V2E <- list(out = "results/v2_tf_edge", boot = 1000L, seed = 1L, topk = 100L,
            gate_ecoli = list(m3d = c(CLR = 6.752, local = 5.840, V2 = 7.818), ecomac = c(CLR = 5.168, local = 5.558, V2 = 6.657)))
ARMS <- c("CLR", "local", "V2")

## ---- TF-to-gene truths (regulator, target) tables; no download ------------------------------------------------------------------
# Human: DoRothEA A-B / A-C (a row is kept if any of its levels is in the set, as dorothea_sets) and CollecTRI. Heteromeric regulators (CollecTRI "FOS_JUN") are split into
# their member genes, as the E. coli universe splits RegulonDB complexes (.classic_tf_to_genes). Yeast: DREAM5 network 4 gold standard (rows with label 1; G ids -> ORF names).
v2e_net_human <- function(which) {
  if (which == "CollecTRI") d <- utils::read.delim("data/human_truth/collectri.tsv", stringsAsFactors = FALSE)
  else { d <- utils::read.delim("data/human_truth/dorothea.tsv", stringsAsFactors = FALSE); lv <- switch(which, DoRothEA_AB = c("A", "B"), DoRothEA_AC = c("A", "B", "C"))
    d <- d[vapply(strsplit(d$dorothea_level, ";"), function(x) any(x %in% lv), NA), ] }
  parts <- strsplit(d$source_genesymbol, "_", fixed = TRUE)
  data.frame(tf_gene = unlist(parts), target = rep(d$target_genesymbol, lengths(parts)), stringsAsFactors = FALSE) }
v2e_net_yeast <- function() {
  gs <- utils::read.delim("data/dream5/synapse/truth/DREAM5_NetworkInference_GoldStandard_Network4 - S. cerevisiae.tsv", header = FALSE, stringsAsFactors = FALSE); gs <- gs[gs$V3 == 1, ]
  id <- utils::read.delim("data/dream5/synapse/net4/net4_gene_ids.tsv", comment.char = "", stringsAsFactors = FALSE); nm <- stats::setNames(id[[2]], id[[1]])
  data.frame(tf_gene = unname(nm[gs$V1]), target = unname(nm[gs$V2]), stringsAsFactors = FALSE) }
v2e_truths <- function(ds) if (ds %in% c("k562", "hepg2")) c("DoRothEA_AB", "DoRothEA_AC", "CollecTRI") else "DREAM5_net4"
v2e_universe <- function(tr, genes) { net <- if (tr == "DREAM5_net4") v2e_net_yeast() else v2e_net_human(tr); u <- edge_universe(net, genes)
  # known genes of this truth: every gene with at least one known edge (as regulator or target); primary universe = pairs whose both genes are known (Amendment)
  known <- sort(unique(c(u$tfs, unlist(u$targets)))); kn <- logical(length(genes)); kn[known] <- TRUE; u$known <- known; u$primary <- kn[u$i] & kn[u$j]; u }

## ---- per-TF AUROC (sb_per_tf_median_auroc, per TF; optional gene mask = the primary universe's known genes) ---------------------------
v2e_per_tf_auroc <- function(S, u, G, mask = NULL) vapply(names(u$targets), function(tn) {
  t <- as.integer(tn); y <- integer(G); y[unique(u$targets[[tn]])] <- 1L; y[t] <- NA; if (!is.null(mask)) y[!mask] <- NA
  if (sum(y, na.rm = TRUE) < 3) return(NA_real_)
  s <- S[t, ]; ok <- !is.na(y); r <- rank(s[ok]); n1 <- sum(y[ok]); n0 <- sum(ok) - n1
  (sum(r[y[ok] == 1]) - n1 * (n1 + 1) / 2) / (as.numeric(n1) * n0) }, 0)

## ---- TF-block bootstrap, leave-one-TF-out and the robustness removal on one universe ---------------------------------------------------
# blocks as dd_blocks / sl_read (a pair belongs to its TF end; TF-TF pairs to the first index); same resamples for every arm (seed 1, 1000 resamples, stream of dd_blocks).
v2e_blocks <- function(i, j, y, tfs, ev, w0, nc) {
  G <- max(i, j, tfs); isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[i], i, j); ownpos <- match(own, tfs)
  PP <- lapply(ev, wap_prep, y = y); full <- vapply(PP, function(p) wap(p, w0), 0)
  set.seed(V2E$seed); CNT <- lapply(seq_len(V2E$boot), function(b) tabulate(sample.int(length(tfs), replace = TRUE), length(tfs)))
  pm <- function(X, FUN, pre) { r <- parallel::mclapply(X, FUN, mc.cores = nc, mc.preschedule = pre); bad <- vapply(r, function(z) inherits(z, "try-error") || is.null(z), NA); if (any(bad)) stop("worker failed: ", r[bad][[1]]); r }
  R <- do.call(cbind, pm(CNT, function(cnt) vapply(PP, function(p) wap(p, cnt[ownpos] * w0), 0), TRUE)); rownames(R) <- names(ev)
  L <- do.call(rbind, pm(seq_along(tfs), function(b) vapply(PP, function(p) wap(p, w0 * as.numeric(ownpos != b)), 0), TRUE)); colnames(L) <- names(ev)
  list(PP = PP, full = full, boot = R, loto = L, ownpos = ownpos) }
# top-k share of every TF (fraction of the top-k pairs that have the TF as an endpoint); ties of the score broken by order(radix) as sl_read
v2e_topshare <- function(v, i, j, tfs, k = V2E$topk) { o <- order(v, decreasing = TRUE, method = "radix")[seq_len(k)]
  vapply(tfs, function(t) sum(i[o] == t | j[o] == t) / k, 0) }
