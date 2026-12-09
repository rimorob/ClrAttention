# Pareto-frontier figure (descriptive only; no new operator, no claim): shared helpers. Source from the repo root.
# Two axes per method: x = TF-to-gene AUPR/base on the RESTRICTED universe (known regulators x genes with at least one known edge in that truth; PI rule, as
# analysis/v2_tf_edge/v2e_ecoli.R part B and v2e_lib.R v2e_universe()$primary), y = pooled regulon co-membership AUPR/base (as wl_eval). AUPR/base = ap_fast / positive rate.
# Reused unchanged: analysis/v2_tf_edge/v2e_lib.R (-> direct_edge_defect/lib.R -> hc_lib / gt_lib / wl_lib; regulondb.R ap_fast / edge_universe; sb_lib).
suppressPackageStartupMessages(source("analysis/v2_tf_edge/v2e_lib.R"))
PA <- list(out = "results/pareto")

# full method names used in every table and figure (no unexplained acronyms)
PA_LABEL <- c(
  CLR       = "CLR (2007 reference)",
  local     = "tcaCLR local (registered)",
  V2        = "tcaCLR V2 (one global temperature)",
  tcaCLR2   = "tcaCLR2 (walk depth from spectral edge)",
  symlog    = "tcaCLR symmetrised-log",
  FLAT50    = "Flat attention over top 50 candidates",
  HCU       = "Higher-criticism partners, uniform weights",
  HCL       = "Higher-criticism partners, weights 1 - local false discovery rate",
  EIG       = "Eigengene-node attention",
  GENIE3    = "GENIE3 (random-forest regression)",
  GRNBoost2 = "GRNBoost2 (gradient boosting)",
  PIDC      = "PIDC (partial information decomposition)",
  abs_r     = "Absolute Pearson correlation")
PA_FAMILY <- c(CLR = "reference", local = "tcaCLR", V2 = "tcaCLR", tcaCLR2 = "tcaCLR", symlog = "tcaCLR", FLAT50 = "attention variant", HCU = "attention variant",
               HCL = "attention variant", EIG = "attention variant", GENIE3 = "external baseline", GRNBoost2 = "external baseline", PIDC = "external baseline", abs_r = "external baseline")

# restricted-universe mask of one TF-to-gene universe u (i, j, label, tfs): both genes known in that truth (regulator, or target of a positive pair)
pa_restrict <- function(u, G) { known <- unique(c(u$tfs, u$i[u$label == 1], u$j[u$label == 1])); kn <- logical(G); kn[known] <- TRUE; kn[u$i] & kn[u$j] }
pa_ratio <- function(v, y) { v[!is.finite(v)] <- 0; ap_fast(v, y) / mean(y) }
# packed-vector index of pairs (gl_ut order)
pa_pidx <- function(i, j) tc_pair_index(i, j)
