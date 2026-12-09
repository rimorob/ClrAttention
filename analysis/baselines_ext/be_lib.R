# External baselines (GENIE3, GRNBoost2, PIDC, |r|) on the ladder matrices of HepG2, yeast (DREAM5 network 4) and Kemmeren: shared helpers. Source from the repo root.
# Nothing new is computed by a baseline method here. The three learned baselines were already run with the analysis/baselines.R settings, unchanged, on exactly
# the ladder matrices (GENIE3 R package, RF, K = sqrt, 1,000 trees, every gene a regulator, set.seed(20261016), doRNG path; tools/grnboost2.py legacy early stopping,
# seed 20261016; PIDC by NetworkInference.jl, tools/pidc.jl or the gated tools/pidc_chunked.jl):
#   HepG2    = tcaCLR confirmation Arm A matrix (results/tcaclr_confirm/armA: genie3_W.rds, grnboost2_edges.tsv, pidc.f64; jobs 7320 / 7330 / 7340)
#   Kemmeren = Arm B matrix (results/tcaclr_confirm/armB: same files; jobs 7321 / 7331 / 7341)
#   yeast    = DREAM5 network 4, replicate input (results/dream5/net4: genie3_all__replicate.scores, grnboost2_all__replicate_edges.tsv, pidc__replicate_edges.tsv.gz;
#              jobs 2240 / 2241 / 2091)
# This library turns those outputs into the baselines.R score matrices (G x G, dimnames = genes, NA -> 0, symmetrised by max: sym_max) and scores any matrix on
#   TF-to-gene: restricted universe (v2e_universe(...)$primary: known regulators x genes with at least one known edge), AUPR / positive rate
#   co-membership: pooled pairs (wl_load()$pooled, and for human DoRothEA A-B the builder of baselines.R / pa_human.R), AUPR / positive rate
suppressPackageStartupMessages(source("analysis/v2_tf_edge/v2e_lib.R"))   # wl_load, v2e_universe, v2e_truths, ap_fast, gl_* helpers, human_truths.R
source("analysis/human_truths.R")
BE <- list(seed = 20261016L,
  src = list(hepg2 = list(kind = "tc", work = "results/tcaclr_confirm/armA"), kemmeren = list(kind = "tc", work = "results/tcaclr_confirm/armB"),
             yeast = list(kind = "d5", work = "results/dream5/net4")))
be_none <- stats::setNames(character(0), character(0))
be_sym_max <- function(W) { W[is.na(W)] <- 0; pmax(W, t(W)) }                       # analysis/baselines.R sym_max
be_edges_to_matrix <- function(a, b, w, genes) { G <- length(genes); M <- matrix(0, G, G, dimnames = list(genes, genes))   # analysis/baselines.R edges_to_matrix
  ia <- match(a, genes); ib <- match(b, genes); ok <- !is.na(ia) & !is.na(ib); M[cbind(ia[ok], ib[ok])] <- w[ok]; M }
be_ratio <- function(v, y) { v[!is.finite(v)] <- 0; ap_fast(v, y) / mean(y) }        # = pa_lib.R pa_ratio
# score matrix -> named vector of AUPR/base: TF-to-gene restricted universes (tf_<truth>) and pooled co-membership truths (co_<truth>)
be_score <- function(S, UNR, POOL) { S[!is.finite(S)] <- 0; diag(S) <- 0
  c(vapply(UNR, function(u) be_ratio(S[cbind(u$i, u$j)], u$label), 0), vapply(POOL, function(p) be_ratio(S[cbind(p$i, p$j)], p$label), 0)) }
be_unr <- function(ds, genes) { tr <- v2e_truths(ds); stats::setNames(lapply(tr, function(t) { u <- v2e_universe(t, genes); rs <- u$primary
  list(i = u$i[rs], j = u$j[rs], label = u$label[rs], full = u) }), paste0("tf_", tr)) }
# pooled DoRothEA A-B co-membership of baselines.R / pa_human.R: dorothea_sets(genes, A-B) + comembership_pairs(reg, none, genes)
be_dorothea_ab_pool <- function(genes) { cp <- comembership_pairs(dorothea_sets(genes, c("A", "B")), be_none, genes); list(i = cp$i, j = cp$j, label = as.integer(cp$label)) }
