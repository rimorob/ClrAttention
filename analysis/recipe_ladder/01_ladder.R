#!/usr/bin/env Rscript
# DIAGNOSTIC (descriptive, exploratory; M3D and EcoMAC are tuning sets; nothing here is a method, a test or a claim). PI question: why does MI -> CLR improve direct
# TF-to-target edges while CLR -> aCLR -> tcaCLR -> tcaCLR2 makes them worse? Step-by-step ladder of the tcaCLR recipe on the SAME universe, pairs and metrics as the
# direct-edge diagnostic (analysis/direct_edge_diag/lib.R: orig_ratio = pooled AUPR ratio with ap_fast; tf_rows = per-TF AUROC, TFs with >= 5 targets, TF excluded;
# rz_hub_stratify hub-controlled ratio with the stratifier H = q_i + q_j of the registered operator's stationary mass, the same for every stage). No new operator or scorer:
# MI / CLR from the ClrAttention fit (as 01_build_scores.R), operator rz_operator (checked equal to the package operator), lazy walk gl_make_P / gl_walk (squaring chain;
# gate below), sk_a3r. Run:   OMP_NUM_THREADS=8 nice -n 19 Rscript analysis/recipe_ladder/01_ladder.R --matrix m3d|ecomac [--threads 8]
#
# STAGE DEFINITIONS (each is a G x G symmetric pair-score matrix, diagonal 0, read at the universe pairs (i < j)):
#  S0  raw MI: fit$mi (B-spline MI, bins "hg", transform none).
#  S1  CLR before clipping: z = row z-score of MI (zero diagonal, mean over all G entries, sd with G-1; gl_unclipped_clr), pair score (z_ij + z_ji)/sqrt(2), no clip.
#  S2  CLR as registered: fit$clr_scores = (max(0, z_ij) + max(0, z_ji))/sqrt(2).
#  S3  softmax weights, one step, symmetrised: (A + A^T)/2 with A = rz_operator(S2) (per-gene temperature, top-50 positive partners, keff 10, row-stochastic).
#  S4_tN  walk P^N symmetric read-out (P^N + (P^N)^T)/2, P = 0.5 I + 0.5 A, N in 1,2,3,4,6,9,13,18,25 (S4_t9 = aCLR). Note S3 and S4_t1 have the same ranking (P off-diagonal = 0.5 A).
#  S5 (t = 9): sub-steps of tcaCLR. L = log P^9 over reachable off-diagonal entries (P^9 = 0 -> unreachable, NA).
#   S5a  log P^9 symmetrised: mean of the finite entries of (L_ij, L_ji) (geometric-mean read-out); pairs unreachable both ways get min - 1.
#   S5b  row z of L (directed, reachable entries, mean and sd over the row's reachable entries, NA -> 0) WITHOUT clip, pair score (Z_ij + Z_ji)/sqrt(2).
#   S5c  the same z WITH clip at 0 (Z+ = max(Z, 0)), pair score (Z+_ij + Z+_ji)/2. Rank-identical to S5d by construction (the factor 1/2 vs 1/sqrt(2) only rescales).
#   S5d  Stouffer combination (Z+_ij + Z+_ji)/sqrt(2) = tcaCLR as registered (sk_a3r(P^9)).
#   S5x  (extra) row z of the symmetrised log S5a (no clip), Stouffer: tests "z of a symmetric log" vs "z of the directed log".
#  S6  tcaCLR2: sk_a3r(P^t2), t2 from the edge rule (M3D 25, EcoMAC 18; results/tcaclr2/edge_m3d_tf_regulons.tsv, results/tcaclr2_scoreboard/edge_ecomac.tsv).
#  V1..V5  ONE-STEP-OUT variants of tcaCLR (t = 9; EXPLORATORY, on spent truths; ledger.csv): each changes one step, the rest is the registered chain.
#   V1  hard top-10: A_ij = 1/10 on each gene's 10 strongest positive CLR partners (fewer positives: 1/n_pos), instead of the temperature softmax.
#   V2  softmax with ONE global temperature (weights exp((s - max s)/tau) over each gene's top-50 positive scores; tau by bisection so the mean over rows of exp(entropy) = 10).
#   V3  no lazy self-weight: P = A (alpha = 1).
#   V4  PMI correction before the second CLR: sk_a3r(P^9 with column j divided by pi_j), pi = rz_stationary of the registered P (log(P_ij / pi_j), then row z, clip, Stouffer).
#   V5  no second CLR: PMI_ij = log(P^9_ij / pi_j), globally z-scored over the reachable off-diagonal entries (unreachable -> the minimum z), pair score (Z_ij + Z_ji)/sqrt(2), no clip.
# GATE (stops before the variants): S2, S4_t9, S5d, S6 reproduce the stored pooled ratios of results/direct_edge_diag/gate_direct_edge.csv (CLR, aCLR, tcaCLR, tcaCLR2).
# HEAD METRICS are on the universe pairs of each truth (the head of the pooled ranking), as the direct-edge diagnostic. hub5 = the 5 genes with the highest MI row mean.
source("analysis/direct_edge_diag/lib.R")
suppressPackageStartupMessages(source("analysis/scoreboard/sb_lib.R")); sb_source(); source("analysis/tcaclr_depth/grid_lib.R")
O <- tsb_args(list(matrix = "", threads = 8L, out = "results/recipe_ladder")); ds <- O$matrix; stopifnot(ds %in% c("m3d", "ecomac")); threads <- min(8L, O$threads)
dir.create(O$out, recursive = TRUE, showWarnings = FALSE)
say <- tsb_say(file.path(O$out, sprintf("ladder_%s.log", ds)))
EDGE <- list(m3d = "results/tcaclr2/edge_m3d_tf_regulons.tsv", ecomac = file.path(TSB$out, "edge_ecomac.tsv")); t2 <- tsb_edge_read(EDGE[[ds]])$t2
D <- sb_load_ecoli(ds); X <- D$X; genes <- D$genes; U <- D$U; G <- length(genes); rm(D)
fit <- ClrAttention$new(X)$estimate_mi(bins = "hg", transform = "none", threads = threads); fit$calibrate(method = "normal", combine = "stouffer")
M <- fit$mi; C <- fit$clr_scores; fit$build_operator(alpha = 0.5, softmax_keff = 10, softmax_cap = 50L); A_pkg <- fit$operator; fit$release(); rm(fit, X)
stopifnot(max(abs(M - t(M))) < 1e-12); diag(M) <- 0; diag(C) <- 0
A <- rz_operator(C); stopifnot(max(abs(A - A_pkg)) < 1e-12); rm(A_pkg)
P <- rz_lazy_P(A); q <- rz_stationary(P); H <- outer(q, q, "+")
hmi <- rowSums(M) / G; hub5 <- order(-hmi)[1:5]; say(sprintf("%s: G = %d, t2 = %d; hub5 (highest MI row mean): %s", ds, G, t2, paste(genes[hub5], collapse = ", ")))
b1921 <- match("b1921", genes); UT <- gl_ut(G); hh_rank <- rank(hmi[UT$ri] + hmi[UT$cj])
KS <- c(50L, 100L, 500L, 1000L)
## per-truth fixed objects (universe pairs, two-hop flags)
TR <- lapply(names(U), function(tr) { u <- U[[tr]]; i <- u$i; j <- u$j; lab <- u$label; isTF <- logical(G); isTF[u$tfs] <- TRUE
  Adj <- Matrix::sparseMatrix(i = c(i[lab == 1], j[lab == 1]), j = c(j[lab == 1], i[lab == 1]), x = 1, dims = c(G, G)); two <- as.logical(((Adj %*% Adj) > 0)[cbind(i, j)])
  list(u = u, i = i, j = j, lab = lab, br = mean(lab), isTF = isTF, two = two, hub5_univ = mean(i %in% hub5 | j %in% hub5)) }); names(TR) <- names(U)
VEC <- list(); ROWS <- list(); PRED <- list()          # universe score vectors per truth and stage; metric rows; predecessor of each stage
eval_stage <- function(name, S, pred = NA_character_, label = name) {
  S[!is.finite(S)] <- 0; diag(S) <- 0; SH <- rz_hub_stratify(S, H)
  hubsp <- stats::cor(rank(S[UT$ut]), hh_rank)
  for (tr in names(TR)) { T <- TR[[tr]]; u <- T$u; i <- T$i; j <- T$j; lab <- T$lab; v <- S[cbind(i, j)]; VEC[[tr]][[name]] <<- v
    pt <- tf_rows(S, u, G); o <- order(v, decreasing = TRUE, method = "radix")
    r <- data.frame(dataset = ds, truth = tr, stage = name, label = label, pred = pred, ratio = ap_fast(v, lab) / T$br, median_auroc = stats::median(pt$auroc), n_tfs_auroc = nrow(pt),
                    hubctrl_ratio = ap_fast(SH[cbind(i, j)], lab) / T$br, hub_spearman_allpairs = hubsp, stringsAsFactors = FALSE)
    for (k in KS) r[[paste0("p", k)]] <- mean(lab[o[1:k]])
    for (k in c(100L, 1000L)) { tp <- o[1:k]; tfm <- c(i[tp][T$isTF[i[tp]]], j[tp][T$isTF[j[tp]]]); tb <- table(tfm)
      r[[paste0("n_tf_top", k)]] <- length(tb); r[[paste0("b1921_share_top", k)]] <- mean(i[tp] == b1921 | j[tp] == b1921); r[[paste0("max_tf_share_top", k)]] <- max(tb) / k
      r[[paste0("hub5_share_top", k)]] <- mean(i[tp] %in% hub5 | j[tp] %in% hub5) }
    r$hub5_share_universe <- T$hub5_univ; r$hub_spearman_universe <- stats::cor(rank(v), rank(hmi[i] + hmi[j]))
    ROWS[[length(ROWS) + 1L]] <<- r }
  PRED[[name]] <<- pred; say(sprintf("%-14s SC ratio %.3f  all ratio %.3f", name, ROWS[[length(ROWS) - 1L]]$ratio, ROWS[[length(ROWS)]]$ratio)); invisible(NULL)
}
## ---- S0..S3 ---------------------------------------------------------------------------------------------------------------------------
eval_stage("S0_MI", M, NA, "raw MI"); eval_stage("S1_CLR_unclipped", gl_unclipped_clr(M), "S0_MI", "CLR before clipping")
eval_stage("S2_CLR", C, "S1_CLR_unclipped", "CLR (clip, Stouffer) = registered"); eval_stage("S3_A_sym", (A + t(A)) / 2, "S2_CLR", "softmax weights A, (A+A')/2")
## ---- S4, S5, S6 along the walk -----------------------------------------------------------------------------------------------------------
DEPTHS <- sort(unique(c(1L, 2L, 3L, 4L, 6L, 9L, 13L, 18L, 25L, t2))); prevS4 <- "S3_A_sym"; unreach <- NA_real_
gl_walk(P, DEPTHS, function(t, Pt) {
  nm <- sprintf("S4_t%d", t); eval_stage(nm, (Pt + t(Pt)) / 2, prevS4, sprintf("walk P^%d symmetric", t)); prevS4 <<- nm
  if (t == 9L) {
    L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L); unreach <<- mean(!fin[row(fin) != col(fin)])
    A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin)
    eval_stage("S5a_logP_sym", a, "S4_t9", "log P^9 symmetrised (reachable)")
    Zb <- gl_zmat(Pt); eval_stage("S5b_rowz_noclip", (Zb + t(Zb)) / sqrt(2), "S5a_logP_sym", "row z of log P^9, no clip, Stouffer")
    Zc <- pmax(Zb, 0); eval_stage("S5c_rowz_clip", (Zc + t(Zc)) / 2, "S5b_rowz_noclip", "row z clipped at 0, mean read-out (rank = S5d)"); rm(Zb, Zc)
    eval_stage("S5d_tcaCLR", sk_a3r(Pt), "S5c_rowz_clip", "Stouffer = tcaCLR (registered)")
    Zs <- gl_zmat(exp(a)); eval_stage("S5x_symlog_rowz", (Zs + t(Zs)) / sqrt(2), "S5a_logP_sym", "(extra) row z of symmetrised log, no clip, Stouffer"); rm(Zs, a, L)
  }
  if (t == t2) eval_stage("S6_tcaCLR2", sk_a3r(Pt), "S5d_tcaCLR", sprintf("tcaCLR2 (t2 = %d)", t2))
  invisible(gc(verbose = FALSE)) })
say(sprintf("unreachable off-diagonal share of P^9: %.5f", unreach))
## ---- gate ------------------------------------------------------------------------------------------------------------------------------------
st <- do.call(rbind, ROWS); GD <- utils::read.csv("results/direct_edge_diag/gate_direct_edge.csv", stringsAsFactors = FALSE)
gm <- c(CLR = "S2_CLR", aCLR = "S4_t9", tcaCLR = "S5d_tcaCLR", tcaCLR2 = "S6_tcaCLR2"); gr <- list()
for (m in names(gm)) for (tr in names(TR)) { stored <- GD$stored[GD$dataset == ds & GD$truth == tr & GD$method == m & GD$metric == "tf_aupr_ratio"]; mine <- st$ratio[st$stage == gm[[m]] & st$truth == tr]
  gr[[length(gr) + 1L]] <- data.frame(dataset = ds, truth = tr, method = m, stage = gm[[m]], recomputed = mine, stored = stored, abs_diff = abs(mine - stored), printed3_equal = round(mine, 3) == round(stored, 3), pass = abs(mine - stored) <= 1e-7, stringsAsFactors = FALSE) }
gr <- do.call(rbind, gr); print(gr, digits = 7, row.names = FALSE)
utils::write.csv(gr, file.path(O$out, sprintf("gate_%s.csv", ds)), row.names = FALSE)
if (!all(gr$pass)) { utils::write.csv(st, file.path(O$out, sprintf("stage_metrics_%s_GATE_FAILED.csv", ds)), row.names = FALSE); say("GATE FAILED"); quit(status = 1) }
say("GATE PASSED")
## ---- head composition: pairs entering the top 1000 vs the predecessor and vs S2 --------------------------------------------------------------
enter_stats <- function(tr, nm, ref) { T <- TR[[tr]]; if (is.na(ref)) return(c(NA, NA, NA)); k <- 1000L
  tn <- order(VEC[[tr]][[nm]], decreasing = TRUE, method = "radix")[1:k]; tr0 <- order(VEC[[tr]][[ref]], decreasing = TRUE, method = "radix")[1:k]; en <- setdiff(tn, tr0); nt <- T$lab[en] == 0
  c(length(en), if (length(en)) mean(T$lab[en]) else NA_real_, if (any(nt)) mean(T$two[en][nt]) else NA_real_) }
add_enter <- function(st) { for (r in seq_len(nrow(st))) { a <- enter_stats(st$truth[r], st$stage[r], st$pred[r]); b <- enter_stats(st$truth[r], st$stage[r], if (st$stage[r] %in% c("S0_MI", "S1_CLR_unclipped", "S2_CLR")) NA_character_ else "S2_CLR")
    st$enter_n[r] <- a[1]; st$enter_frac_true[r] <- a[2]; st$enter_frac_nontrue_twohop[r] <- a[3]; st$enter_vsS2_frac_true[r] <- b[2]; st$enter_vsS2_frac_nontrue_twohop[r] <- b[3] }
  st$base_rate <- vapply(st$truth, function(x) TR[[x]]$br, 0); st$twohop_nontrue_universe <- vapply(st$truth, function(x) mean(TR[[x]]$two[TR[[x]]$lab == 0]), 0)
  st$d_ratio <- st$ratio - st$ratio[match(paste(st$truth, st$pred), paste(st$truth, st$stage))]; st }
st <- add_enter(st); utils::write.csv(st, file.path(O$out, sprintf("stage_metrics_%s.csv", ds)), row.names = FALSE)
## ---- rank trace: top-30 b1921 pairs of tcaCLR and the true targets of b1921 ---------------------------------------------------------------------
if (!is.na(b1921)) { tr <- "SC"; T <- TR[[tr]]; stg <- names(VEC[[tr]]); ix <- which(T$i == b1921 | T$j == b1921)
  RK <- lapply(VEC[[tr]], function(v) rank(-v, ties.method = "min")); RKrow <- lapply(VEC[[tr]], function(v) { r <- numeric(length(v)); r[ix] <- rank(-v[ix], ties.method = "min"); r })
  oth <- ifelse(T$i == b1921, T$j, T$i); sel <- ix[order(VEC[[tr]][["S5d_tcaCLR"]][ix], decreasing = TRUE)][1:30]
  mk <- function(sel) { d <- data.frame(other = genes[oth[sel]], true_edge = T$lab[sel], two_hop = T$two[sel], stringsAsFactors = FALSE)
    for (s in stg) d[[paste0("rank_", s)]] <- RK[[s]][sel]; for (s in c("S0_MI", "S2_CLR", "S5d_tcaCLR")) d[[paste0("rowrank_", s)]] <- RKrow[[s]][sel]; d }
  d30 <- mk(sel); d30 <- cbind(dataset = ds, tf = "b1921", tcaCLR_rank_within_b1921 = 1:30, d30)
  tg <- ix[T$lab[ix] == 1]; dtg <- cbind(dataset = ds, tf = "b1921", mk(tg[order(VEC[[tr]][["S5d_tcaCLR"]][tg], decreasing = TRUE)]))
  utils::write.csv(d30, file.path(O$out, sprintf("rank_trace_b1921_top30_%s.csv", ds)), row.names = FALSE); utils::write.csv(dtg, file.path(O$out, sprintf("rank_trace_b1921_targets_%s.csv", ds)), row.names = FALSE)
  say(sprintf("rank trace written: %d b1921 universe pairs, %d true targets", length(ix), length(tg))) }
## ---- softmax mass diagnostics (registered operator A of S2) --------------------------------------------------------------------------------------
npos <- rowSums(C > 0); neffA <- exp(-rowSums(ifelse(A > 0, A * log(A), 0))); maxC <- apply(C, 1, max); maxA <- apply(A, 1, max); sumTop <- vapply(seq_len(G), function(g) { r <- C[g, ]; sum(sort(r[r > 0], decreasing = TRUE)[1:min(50, sum(r > 0))]) }, 0)
isTFg <- logical(G); isTFg[U$SC$tfs] <- TRUE
rowd <- data.frame(gene = genes, is_tf = isTFg, n_pos_clr = npos, n_cand = pmin(npos, 50L), eff_partners = neffA, max_clr = maxC, max_weight = maxA, top50_clr_mass = sumTop, mi_row_mean = hmi, stationary_q = q)
utils::write.csv(rowd, file.path(O$out, sprintf("softmax_rows_%s.csv", ds)), row.names = FALSE)
ss <- function(sel, nm) { d <- rowd[sel, ]; act <- d$n_pos_clr > 10; data.frame(dataset = ds, rows = nm, n_rows = nrow(d), n_pos_median = stats::median(d$n_pos_clr), n_pos_q10 = unname(stats::quantile(d$n_pos_clr, 0.1)), n_pos_q90 = unname(stats::quantile(d$n_pos_clr, 0.9)),
    share_rows_le10_pos = mean(d$n_pos_clr <= 10), share_rows_zero_pos = mean(d$n_pos_clr == 0), eff_median = stats::median(d$eff_partners[d$n_pos_clr > 0]), eff_min = min(d$eff_partners[d$n_pos_clr > 0]), eff_max = max(d$eff_partners),
    max_clr_median = stats::median(d$max_clr), max_clr_sd = stats::sd(d$max_clr), max_clr_min = min(d$max_clr), max_clr_max = max(d$max_clr), max_weight_median = stats::median(d$max_weight), max_weight_sd = stats::sd(d$max_weight),
    cor_maxclr_maxweight_pearson = stats::cor(d$max_clr, d$max_weight), cor_maxclr_maxweight_spearman = stats::cor(d$max_clr, d$max_weight, method = "spearman"),
    cor_active_rows_pearson = stats::cor(d$max_clr[act], d$max_weight[act]), cor_active_rows_spearman = stats::cor(d$max_clr[act], d$max_weight[act], method = "spearman"), n_active_rows_gt10_pos = sum(act),
    cor_top50mass_vs_stationary_spearman = stats::cor(d$top50_clr_mass, d$stationary_q, method = "spearman"), cor_maxclr_vs_stationary_spearman = stats::cor(d$max_clr, d$stationary_q, method = "spearman"), stringsAsFactors = FALSE) }
sm <- rbind(ss(rep(TRUE, G), "all genes"), ss(isTFg, "TFs (SC)"), ss(!isTFg, "non-TFs")); utils::write.csv(sm, file.path(O$out, sprintf("softmax_summary_%s.csv", ds)), row.names = FALSE); print(t(sm[1, ]))
## ---- one-step-out variants (EXPLORATORY) --------------------------------------------------------------------------------------------------------
topmat <- function(cap) { idx <- matrix(NA_integer_, G, cap); sc <- matrix(NA_real_, G, cap)
  for (g in seq_len(G)) { r <- C[g, ]; r[g] <- -Inf; o <- order(r, decreasing = TRUE)[seq_len(min(cap, G - 1L))]; o <- o[r[o] > 0]; if (length(o)) { idx[g, seq_along(o)] <- o; sc[g, seq_along(o)] <- r[o] } }
  list(idx = idx, sc = sc) }
Tm <- topmat(50L)
fromW <- function(W) { A2 <- matrix(0, G, G); ok <- !is.na(Tm$idx); A2[cbind(row(Tm$idx)[ok], Tm$idx[ok])] <- W[ok]; gl_finish_A(A2) }
V1A <- { A2 <- matrix(0, G, G); for (g in seq_len(G)) { k <- which(!is.na(Tm$idx[g, ]))[seq_len(min(10L, sum(!is.na(Tm$idx[g, ]))))]; if (length(k)) A2[g, Tm$idx[g, k]] <- 1 / length(k) }; gl_finish_A(A2) }
effv <- function(tau) { w <- exp((Tm$sc - apply(Tm$sc, 1, max, na.rm = TRUE)) / tau); w[is.na(w)] <- 0; has <- rowSums(w) > 0; w <- w / pmax(rowSums(w), 1e-300); exp(-rowSums(ifelse(w > 0, w * log(w), 0)))[has] }
lo <- log(1e-4); hi <- log(1e4); for (it in 1:80) { mid <- (lo + hi) / 2; if (mean(effv(exp(mid))) < 10) lo <- mid else hi <- mid }; tau <- exp((lo + hi) / 2)
w2 <- exp((Tm$sc - apply(Tm$sc, 1, max, na.rm = TRUE)) / tau); w2[is.na(w2)] <- 0; V2A <- fromW(w2 / pmax(rowSums(w2), 1e-300)); ev <- effv(tau)
vinfo <- data.frame(dataset = ds, tau_global = tau, eff_mean = mean(ev), eff_min = min(ev), eff_q10 = unname(stats::quantile(ev, 0.1)), eff_median = stats::median(ev), eff_q90 = unname(stats::quantile(ev, 0.9)), eff_max = max(ev),
                    registered_eff_median = stats::median(neffA[npos > 0]), max_weight_median_V2 = stats::median(apply(V2A, 1, max)), max_weight_median_registered = stats::median(maxA), max_weight_median_V1 = stats::median(apply(V1A, 1, max)),
                    cor_maxclr_maxweight_V2_spearman = stats::cor(maxC, apply(V2A, 1, max), method = "spearman"), cor_maxclr_maxweight_V2_pearson = stats::cor(maxC, apply(V2A, 1, max)))
utils::write.csv(vinfo, file.path(O$out, sprintf("variant_info_%s.csv", ds)), row.names = FALSE); print(t(vinfo)); rm(Tm)
nsv <- length(ROWS)
runv <- function(name, label, Aop, alpha, readout) { Pv <- if (alpha == 1) Matrix::Matrix(Aop, sparse = TRUE) else rz_lazy_P(Aop, alpha)
  gl_walk(Pv, 9L, function(t, Pt) eval_stage(name, readout(Pt), "S5d_tcaCLR", label)); invisible(gc(verbose = FALSE)) }
runv("V1_hard_top10", "hard top-10 weights", V1A, 0.5, sk_a3r); runv("V2_global_temp", "softmax, one global temperature", V2A, 0.5, sk_a3r); runv("V3_no_lazy", "no lazy self-weight (alpha = 1)", A, 1, sk_a3r)
pcol <- rep(q, each = G); runv("V4_PMI_then_CLR", "PMI-corrected P^9 before the second CLR", A, 0.5, function(Pt) sk_a3r(Pt / pcol))
runv("V5_PMI_global_z", "PMI of P^9, global z, no second CLR", A, 0.5, function(Pt) { PM <- log(Pt / pcol); PM[!is.finite(PM)] <- NA_real_; diag(PM) <- NA_real_
  Z <- (PM - mean(PM, na.rm = TRUE)) / stats::sd(PM, na.rm = TRUE); Z[is.na(Z)] <- min(Z, na.rm = TRUE); Z <- (Z + t(Z)) / sqrt(2); diag(Z) <- 0; Z })
all <- do.call(rbind, ROWS); vr <- all[all$stage %in% c("V1_hard_top10", "V2_global_temp", "V3_no_lazy", "V4_PMI_then_CLR", "V5_PMI_global_z"), ]
ref <- all[all$stage == "S5d_tcaCLR", ]; vr$ratio_tcaCLR <- ref$ratio[match(vr$truth, ref$truth)]; vr$d_ratio_vs_tcaCLR <- vr$ratio - vr$ratio_tcaCLR
vr$ratio_CLR <- all$ratio[all$stage == "S2_CLR"][match(vr$truth, all$truth[all$stage == "S2_CLR"])]
for (tr in names(TR)) for (nm in unique(vr$stage)) { r <- which(vr$truth == tr & vr$stage == nm); a <- enter_stats(tr, nm, "S5d_tcaCLR"); vr$enter_n[r] <- a[1]; vr$enter_frac_true[r] <- a[2]; vr$enter_frac_nontrue_twohop[r] <- a[3] }
utils::write.csv(vr, file.path(O$out, sprintf("variants_%s.csv", ds)), row.names = FALSE)
say(sprintf("done; peak RSS %.1f GB", tsb_hwm()))
