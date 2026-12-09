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

## ---- human panels: truths, the third (complexes) read-out, point rows, gates (pa_human.R, pa_human_ext.R) -----------------------------------------
# complexes read-out (third column of pareto_points.csv, NOT plotted): K562 CORUM (wl_load's CORUM, surface_all truth "CORUM"); HepG2 the complex truth of the
# global-temperature ladder (wl_load("hepg2"): armA_cp_human main, surface_all truth "complexes_main")
PA_CX <- c(k562 = "CORUM", hepg2 = "complexes_main")
PA_CX_LABEL <- c(k562 = "CORUM complexes", hepg2 = "Human complexes (armA_cp_human main set, as the global-temperature ladder)")
# truths of one human dataset (D = wl_load(ds)); the TF-to-gene and co-membership lines are the ones pa_human.R used before the extension, moved here unchanged
pa_human_truths <- function(ds, D, say = function(...) invisible(NULL)) {
  genes <- D$genes; un <- v2e_universe("DoRothEA_AB", genes); rs <- un$primary
  e <- list(i = un$i[rs], j = un$j[rs], label = un$label[rs]); e$pidx <- pa_pidx(e$i, e$j)
  if (ds == "k562") pl <- D$pooled$DoRothEA_AB else {
    source("analysis/human_truths.R"); none <- stats::setNames(character(0), character(0)); reg <- dorothea_sets(genes, c("A", "B")); cp <- comembership_pairs(reg, none, genes)
    pl <- wl_pooled_from("DoRothEA_AB", cp$i, cp$j, cp$label); say(sprintf("HepG2 DoRothEA A-B co-membership built: %d regulons, %d genes in them", length(reg$members), length(cp$genes_in))); rm(cp) }
  cx <- D$pooled[[PA_CX[[ds]]]]; stopifnot(!is.null(cx))
  say(sprintf("restricted TF-to-gene %d pairs (%d positive, %d regulators, %d known genes); co-membership %d pairs (%d positive); complexes (%s) %d pairs (%d positive)",
              sum(rs), sum(e$label), length(un$tfs), length(un$known), length(pl$label), sum(pl$label), PA_CX[[ds]], length(cx$label), sum(cx$label)))
  list(un = un, rs = rs, e = e, pl = pl, cx = cx) }
# the three read-outs (AUPR / base) of a packed score vector (gl_ut order) or of a G x G matrix
pa_pt_vec <- function(v, TR) c(pa_ratio(v[TR$e$pidx], TR$e$label), pa_ratio(v[TR$pl$pidx], TR$pl$label), pa_ratio(v[TR$cx$pidx], TR$cx$label))
pa_pt_mat <- function(S, TR) c(pa_ratio(S[cbind(TR$e$i, TR$e$j)], TR$e$label), pa_ratio(S[cbind(TR$pl$i, TR$pl$j)], TR$pl$label), pa_ratio(S[cbind(TR$cx$i, TR$cx$j)], TR$cx$label))
# one point row of a human panel (r = the three read-outs)
pa_hrow <- function(ds, id, label, family, ladder, value, r, src) data.frame(dataset = ds, truth_tf_gene = "DoRothEA A-B", truth_comembership = "DoRothEA A-B regulons",
  truth_complexes = PA_CX_LABEL[[ds]], method_id = id, method_label = label, family = family, ladder = ladder, ladder_value = value, tf_gene_aupr_over_base = r[1],
  comembership_aupr_over_base = r[2], complexes_aupr_over_base = r[3], source_file = src, stringsAsFactors = FALSE)
pa_hfinish <- function(P, TR) { P$n_pairs_tf_gene <- length(TR$e$label); P$n_pos_tf_gene <- sum(TR$e$label); P$n_pairs_comembership <- length(TR$pl$label); P$n_pos_comembership <- sum(TR$pl$label)
  P$n_pairs_complexes <- length(TR$cx$label); P$n_pos_complexes <- sum(TR$cx$label)
  P$provenance <- ifelse(grepl("^rebuilt", P$source_file), "rebuilt (no pair-score cache)", "cached pair scores, rescored"); P }
# stored reference values: points already in results/pareto/pareto_points.csv (before this extension), and one R9 / raw / pooled row of a ladder surface
pa_stored_point <- function(ds, id) { p <- utils::read.csv(file.path(PA$out, "pareto_points.csv"), stringsAsFactors = FALSE); p <- p[p$dataset == ds & p$method_id == id, ]; stopifnot(nrow(p) == 1L)
  c(p$tf_gene_aupr_over_base, p$comembership_aupr_over_base) }
pa_surface <- function(file, ds, truth) { sa <- utils::read.csv(file, stringsAsFactors = FALSE, check.names = FALSE)
  sa <- sa[sa$dataset == ds & sa$rule == "R9" & sa$truth == truth & sa$scope == "raw" & sa$metric == "pooled_aupr_over_base", ]; if (nrow(sa) == 1L) sa else NULL }
PA_SURF <- c(global = "results/global_temp_ladder/surface_all.csv", local = "results/width_ladder/surface_all.csv")
pa_gate <- function(check, recomputed, expected, tol = 1e-9) data.frame(check = check, recomputed = recomputed, expected = expected, tol = tol, stringsAsFactors = FALSE)
pa_gate_finish <- function(g, ds, tag, say) { g$abs_diff <- abs(g$recomputed - g$expected); g$pass <- is.finite(g$abs_diff) & g$abs_diff <= g$tol; g$dataset <- ds
  print(g, digits = 10, row.names = FALSE)
  if (!all(g$pass)) { gl_wcsv(g, file.path(PA$out, sprintf("gate_%s_FAILED.csv", tag))); say("GATE FAILED"); quit(status = 1) }
  gl_wcsv(g, file.path(PA$out, sprintf("gate_%s.csv", tag))); say(sprintf("GATE PASSED: %d checks, max abs diff %.3g", nrow(g), max(g$abs_diff))); invisible(g) }
