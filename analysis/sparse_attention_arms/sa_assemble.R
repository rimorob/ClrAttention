#!/usr/bin/env Rscript
# Assembly (plan sections 3 to 5): Q = TF-to-gene ratio x co-membership ratio, regret = 1 - Q / Q_best, tables, the five predictions marked held / failed, the reading of
# section 5 applied literally, and report.md. Q_best = best Q over the fixed reference set {CLR, registered local, UT, one global temperature with 10 mean partners (V2),
# symmetrised-log, flat-50, tcaCLR2} and all arms of this study that were scored after passing Stage 1 (the scale-ladder rungs and the higher-criticism comparator are not in it).
# Sensitivity: Q_best = best rung of the stored global-temperature and local-width ladders. Reads only result tables.
#   Rscript analysis/sparse_attention_arms/sa_assemble.R
suppressPackageStartupMessages(source("analysis/sparse_attention_arms/sa_lib.R"))
ALLD <- c("m3d", "ecomac", "k562", "hepg2"); AR_ <- commandArgs(TRUE)   # optional dry run: <comma list of datasets> <output dir>; default all four, results dir
DSS <- if (length(AR_)) strsplit(AR_[1], ",")[[1]] else ALLD; OUTD <- if (length(AR_) > 1) AR_[2] else SA$out; dir.create(OUTD, recursive = TRUE, showWarnings = FALSE)
DSL <- c(m3d = "M3D", ecomac = "EcoMAC", k562 = "K562", hepg2 = "HepG2"); EC <- c("m3d", "ecomac")
rd <- function(f) utils::read.csv(file.path(SA$out, f), stringsAsFactors = FALSE, check.names = FALSE)
pp <- utils::read.csv("results/pareto/pareto_points.csv", stringsAsFactors = FALSE); st1 <- rd("stage1_gate.csv"); sup <- rd("stage1_support.csv")
REF <- c(CLR = "CLR (2007 reference)", local = "tcaCLR local (registered)", `G_T+0.00` = "UT: softmax at unit temperature over top 50 (global ladder log2 tau 0)", V2 = "One global temperature, 10 mean partners",
         symlog = "tcaCLR symmetrised-log", FLAT50 = "Flat-50 attention", tcaCLR2 = "tcaCLR2 (walk depth from spectral edge)")
REFN <- c(CLR = 0, local = 2, `G_T+0.00` = 1, V2 = 2, symlog = NA, FLAT50 = 1, tcaCLR2 = NA)
M <- list()
for (ds in DSS) { P <- rd(sprintf("points_%s.csv", ds))
  for (id in names(REF)) { s <- pp[pp$dataset == ds & pp$method_id == id, ]; stopifnot(nrow(s) == 1L)
    M[[length(M) + 1L]] <- data.frame(dataset = ds, id = id, arm = REF[[id]], version = "", tau = NA, role = "reference", n_constants = REFN[[id]], constants = "", tf = s$tf_gene_aupr_over_base, cm = s$comembership_aupr_over_base,
                                      cx = if (ds %in% EC) NA else s$complexes_aupr_over_base, stringsAsFactors = FALSE) }
  A <- P[P$role %in% c("arm", "ladder", "comparator"), ]; sc_ <- st1$scored_as[match(A$id, st1$id)]; A$role[!is.na(sc_) & grepl("^scale-ladder rung tau 1", sc_)] <- "ladder"   # tau = 1 rung of an arm that failed the gate: not an arm
  M[[length(M) + 1L]] <- data.frame(dataset = ds, id = A$id, arm = A$arm, version = A$version, tau = A$tau, role = A$role, n_constants = A$n_constants, constants = A$constants, tf = A$tf_gene_aupr_over_base, cm = A$comembership_aupr_over_base,
                                    cx = if (ds %in% EC) NA else A$complexes_aupr_over_base, stringsAsFactors = FALSE)
  for (id in c("CLR", "local", "FLAT50", "UT_c")) { r <- P[P$id == id, ]; s <- pp[pp$dataset == ds & pp$method_id == c(CLR = "CLR", local = "local", FLAT50 = "FLAT50", UT_c = "G_T+0.00")[[id]], ]
    M[[length(M) + 1L]] <- data.frame(dataset = ds, id = paste0(id, "_recomputed"), arm = "recomputed through the study scorer", version = "", tau = NA, role = "gate check", n_constants = NA, constants = "", tf = r$tf_gene_aupr_over_base, cm = r$comembership_aupr_over_base, cx = NA, stringsAsFactors = FALSE) } }
M <- do.call(rbind, M); M$Q <- M$tf * M$cm; M <- M[!duplicated(paste(M$dataset, M$id)), ]
lad <- pp[grepl("^G_T|^L_W", pp$method_id), ]; lad$Q <- lad$tf_gene_aupr_over_base * lad$comembership_aupr_over_base; qlad <- tapply(lad$Q, lad$dataset, max)
arms_scored <- M$role == "arm"; best <- vapply(DSS, function(ds) max(M$Q[M$dataset == ds & (M$role == "reference" | arms_scored)]), 0)
M$Q_best <- best[M$dataset]; M$regret <- 1 - M$Q / M$Q_best; M$regret_vs_ladder_best <- 1 - M$Q / qlad[M$dataset]; M$Q_best_ladder <- qlad[M$dataset]
M$method <- ifelse(M$role %in% c("arm", "ladder", "comparator"), paste0(M$arm, " (", M$version, ifelse(M$role == "ladder", paste0(", logits s/", M$tau, ifelse(M$tau == 1, "; arm failed the gate", "")), ""), ")"), M$arm)
out <- M[M$role != "gate check", c("dataset", "arm", "version", "tau", "id", "role", "tf", "cm", "cx", "Q", "regret", "regret_vs_ladder_best", "Q_best", "n_constants")]
names(out)[7:9] <- c("tf_gene_aupr_over_base", "comembership_aupr_over_base", "complexes_aupr_over_base"); names(out)[names(out) == "Q_best"] <- "Q_best_in_reference_set_and_arms"
gl_wcsv(out, file.path(OUTD, "stage2_scores.csv"))
## ---- regret summary -------------------------------------------------------------------------------------------------------------------------------------
keyid <- unique(M$id[M$role %in% c("reference", "arm", "ladder", "comparator")]); S <- do.call(rbind, lapply(keyid, function(id) { d <- M[M$id == id, ]; r <- stats::setNames(rep(NA_real_, 4), ALLD); r[d$dataset] <- d$regret
  rl <- stats::setNames(rep(NA_real_, 4), ALLD); rl[d$dataset] <- d$regret_vs_ladder_best
  data.frame(id = id, method = d$method[1], role = d$role[1], n_constants = d$n_constants[1], constants = d$constants[1], regret_m3d = r[["m3d"]], regret_ecomac = r[["ecomac"]], regret_k562 = r[["k562"]], regret_hepg2 = r[["hepg2"]],
             max_regret = if (anyNA(r[DSS])) NA_real_ else max(r[DSS]), mean_regret = if (anyNA(r[DSS])) NA_real_ else mean(r[DSS]), n_datasets = sum(!is.na(r)), max_regret_vs_ladder_best = if (anyNA(rl[DSS])) NA_real_ else max(rl[DSS]),
             mean_regret_vs_ladder_best = if (anyNA(rl[DSS])) NA_real_ else mean(rl[DSS]), stringsAsFactors = FALSE) }))
S$order <- match(S$role, c("reference", "arm", "comparator", "ladder")); S <- S[order(S$order, S$id), ]; S$order <- NULL; rownames(S) <- NULL; gl_wcsv(S, file.path(OUTD, "regret_summary.csv"))
cons <- rbind(data.frame(id = SA_ARMS$id, arm = SA_ARMS$arm, version = SA_ARMS$version, tau = SA_ARMS$tau, role = SA_ARMS$role, n_constants = SA_ARMS$n_constants, constants = SA_ARMS$constants),
  data.frame(id = names(REF), arm = unname(REF), version = "", tau = NA, role = "reference", n_constants = REFN, constants = c("none", "effective partners 10, cap 50", "cap 50 (temperature 1 is the unit)", "temperature (from 10 mean partners), cap 50", "not counted", "cap 50", "not counted")))
gl_wcsv(cons, file.path(OUTD, "constants.csv"))
## ---- helpers -------------------------------------------------------------------------------------------------------------------------------------------------
pct <- function(x, d = 1) ifelse(is.na(x), "NA", sprintf(paste0("%.", d, "f%%"), 100 * x)); f2 <- function(x, d = 2) ifelse(is.na(x), "NA", sprintf(paste0("%.", d, "f"), x))
mdt <- function(df) { df[] <- lapply(df, as.character); paste(c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"), apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))), collapse = "\n") }
g <- function(id, ds, col) M[[col]][M$id == id & M$dataset == ds]; sv <- function(ds, id, col) sup[[col]][sup$dataset == ds & sup$id == id]
scored <- function(id) any(M$id == id & M$dataset == "m3d"); ART <- c("SM_c", "SM_u", "EN_c", "EN_u", "ASH_c", "ASH_u", "LF_c", "LF_u", "BJ_c", "BJ_u")
Sm <- function(id) S[S$id == id, ]; UTm <- Sm("G_T+0.00")
## ---- predictions (section 4), clause by clause ---------------------------------------------------------------------------------------------------------------
V <- list(); clause <- function(p, text, ok, detail) V[[length(V) + 1L]] <<- data.frame(prediction = p, clause = text, result = ifelse(is.na(ok), "not evaluable", ifelse(ok, "held", "failed")), detail = detail, stringsAsFactors = FALSE)
loc_eff <- vapply(EC, function(ds) utils::read.csv(sprintf("results/hc_eig_scoring/effective_partners_%s.csv", ds))$median[1], 0)   # registered local: exactly 10
for (id in c("SM_c", "SM_u")) { med <- c(sv("m3d", id, "support_median"), sv("ecomac", id, "support_median")); eff <- c(sv("m3d", id, "eff_median"), sv("ecomac", id, "eff_median")); lab <- SA_ARMS$version[SA_ARMS$id == id]
  clause(1, sprintf("sparsemax (%s): median support 1 to 3 on both E. coli sets", lab), all(med >= 1 & med <= 3), sprintf("M3D %g, EcoMAC %g", med[1], med[2]))
  clause(1, sprintf("sparsemax (%s): sharper than local (median effective partners below %g)", lab, loc_eff[1]), all(eff < loc_eff), sprintf("M3D %.2f, EcoMAC %.2f", eff[1], eff[2]))
  r <- Sm(id); rg <- unlist(r[, paste0("regret_", DSS)]); clause(1, sprintf("sparsemax (%s): regret above 10 percent on at least two datasets", lab), if (nrow(r) && !anyNA(rg)) sum(rg > 0.10) >= 2 else NA,
    if (nrow(r)) paste0(paste(sprintf("%s %s", DSL[DSS], pct(rg)), collapse = ", "), if (r$role == "ladder") " (from the descriptive tau 1 rung; the arm failed the gate)" else "") else "not scored (failed the Stage 1 gate)") }
for (id in c("EN_c", "EN_u")) { med <- c(sv("m3d", id, "support_median"), sv("ecomac", id, "support_median")); lab <- SA_ARMS$version[SA_ARMS$id == id]; sid <- sub("EN", "SM", id)
  clause(1, sprintf("1.5-entmax (%s): median support 3 to 10 on both E. coli sets", lab), all(med >= 3 & med <= 10), sprintf("M3D %g, EcoMAC %g", med[1], med[2]))
  r <- Sm(id); rs <- Sm(sid); ok <- if (nrow(r) && nrow(rs) && !is.na(r$mean_regret) && !is.na(rs$mean_regret)) (r$mean_regret <= rs$mean_regret && r$mean_regret >= UTm$mean_regret) else NA
  clause(1, sprintf("1.5-entmax (%s): mean regret between UT and sparsemax (%s)", lab, lab), ok, sprintf("mean regret: UT %s, entmax %s, sparsemax %s", pct(UTm$mean_regret), if (nrow(r)) pct(r$mean_regret) else "not scored", if (nrow(rs)) pct(rs$mean_regret) else "not scored")) }
for (fam in c("SM", "EN")) { cnt <- 0L; det <- character(); for (ds in DSS) { q <- vapply(sprintf("%s_c_t%d", fam, SA$taus), function(id) g(id, ds, "Q"), 0); qu <- g("G_T+0.00", ds, "Q"); best <- max(q); cnt <- cnt + (best >= 0.95 * qu)
    det <- c(det, sprintf("%s %.3f of UT (tau %g)", DSL[[ds]], best / qu, SA$taus[which.max(q)])) }
  clause(2, sprintf("%s ladder: tau 2 or 4 within 5 percent of UT (Q >= 0.95 Q_UT) on at least two datasets", c(SM = "sparsemax", EN = "1.5-entmax")[[fam]]), cnt >= 2, paste(det, collapse = "; ")) }
for (id in c("ASH_c", "ASH_u")) { lab <- SA_ARMS$version[SA_ARMS$id == id]; rt <- c(sv("m3d", id, "support_ratio_obs_over_perm"), sv("ecomac", id, "support_ratio_obs_over_perm")); sp_ <- c(sv("m3d", id, "separated"), sv("ecomac", id, "separated"))
  clause(3, sprintf("adaptive shrinkage (%s): observed support separates from permuted (ratio outside 0.8 to 1.25) on both E. coli sets", lab), all(sp_), sprintf("ratio M3D %s, EcoMAC %s", f2(rt[1]), f2(rt[2])))
  if (scored(id)) { rr <- vapply(DSS, function(ds) g(id, ds, "Q") / g("G_T+0.00", ds, "Q"), 0); clause(3, sprintf("adaptive shrinkage (%s): Q within 10 percent of UT on all four datasets", lab), all(abs(rr - 1) <= 0.10), paste(sprintf("%s %.3f", DSL[DSS], rr), collapse = ", "))
  } else clause(3, sprintf("adaptive shrinkage (%s): Q within 10 percent of UT on all four datasets", lab), NA, "not scored (failed the Stage 1 gate)") }
for (id in c("BJ_c", "BJ_u")) { lab <- SA_ARMS$version[SA_ARMS$id == id]; hid <- if (id == "BJ_c") "HCU" else "HCU_u"
  rr <- c(sv("m3d", id, "support_median") / sv("m3d", hid, "support_median"), sv("ecomac", id, "support_median") / sv("ecomac", hid, "support_median"))
  clause(4, sprintf("Berk-Jones (%s): median set size within 30 percent of the higher-criticism sizes on both E. coli sets", lab), all(abs(rr - 1) <= 0.30), sprintf("ratio M3D %s, EcoMAC %s (sizes %g and %g against %g and %g)", f2(rr[1]), f2(rr[2]), sv("m3d", id, "support_median"), sv("ecomac", id, "support_median"), sv("m3d", hid, "support_median"), sv("ecomac", hid, "support_median")))
  ob <- c(sv("m3d", id, "support_ratio_obs_over_perm"), sv("ecomac", id, "support_ratio_obs_over_perm")); sp_ <- c(sv("m3d", id, "separated"), sv("ecomac", id, "separated"))
  clause(4, sprintf("Berk-Jones (%s): observed not separated from permuted (ratio inside 0.8 to 1.25) on at least one E. coli set", lab), any(!sp_), sprintf("ratio M3D %s, EcoMAC %s", f2(ob[1]), f2(ob[2])))
  if (scored(id)) { qq <- vapply(DSS, function(ds) g(id, ds, "Q") / g("HCU", ds, "Q"), 0); clause(4, sprintf("Berk-Jones (%s): Q within 5 percent of higher-criticism uniform on all four datasets", lab), all(abs(qq - 1) <= 0.05), paste(sprintf("%s %.3f", DSL[DSS], qq), collapse = ", "))
  } else clause(4, sprintf("Berk-Jones (%s): Q within 5 percent of higher-criticism uniform on all four datasets", lab), NA, "not scored (failed the Stage 1 gate)") }
sa <- S[S$id %in% ART & S$role == "arm" & !is.na(S$max_regret), ]; ok5 <- if (nrow(sa)) all(sa$max_regret >= UTm$max_regret) else NA
clause(5, "no scored arm has a lower maximum regret than UT", ok5, sprintf("UT max regret %s; lowest arm max regret %s (%s)", pct(UTm$max_regret), if (nrow(sa)) pct(min(sa$max_regret)) else "none scored", if (nrow(sa)) sa$method[which.min(sa$max_regret)] else ""))
VV <- do.call(rbind, V); gl_wcsv(VV, file.path(OUTD, "predictions.csv"))
verdict <- vapply(1:5, function(p) { r <- VV$result[VV$prediction == p]; ne <- sum(r == "not evaluable"); tail_ <- if (ne) sprintf(" (%d of %d clauses not evaluable)", ne, length(r)) else ""
  if (any(r == "failed")) paste0("FAILED", tail_) else if (all(r == "not evaluable")) "NOT EVALUABLE" else paste0("HELD", tail_) }, "")
## ---- reading (section 5) -----------------------------------------------------------------------------------------------------------------------------------
rd5 <- function(maxcol, label) { d <- S[S$id %in% ART & S$role == "arm" & !is.na(S[[maxcol]]), ]; u <- UTm[[maxcol]]; d$within <- d[[maxcol]] <= u + 0.01; d$fewer <- d$n_constants < UTm$n_constants; d$both <- d$within & d$fewer
  data.frame(arm = d$method, max_regret = pct(d[[maxcol]]), UT_max_regret_plus_1pp = pct(u + 0.01), within_1pp_of_UT = d$within, constants = d$n_constants, fewer_than_UT = d$fewer, parameter_light_and_competitive = d$both) }
R5 <- rd5("max_regret"); R5s <- rd5("max_regret_vs_ladder_best"); any5 <- any(R5$parameter_light_and_competitive)
## ---- report ----------------------------------------------------------------------------------------------------------------------------------------------------
gates <- do.call(rbind, lapply(DSS, function(ds) { f <- file.path(SA$out, sprintf("gate_%s.csv", ds)); if (file.exists(f)) { x <- utils::read.csv(f); data.frame(dataset = DSL[[ds]], checks = nrow(x), all_passed = all(x$pass), max_abs_diff = sprintf("%.2g", max(x$abs_diff))) } else data.frame(dataset = DSL[[ds]], checks = NA, all_passed = FALSE, max_abs_diff = "gate file missing") }))
s1 <- do.call(rbind, lapply(SA_ARMS$id, function(id) { m <- sup[sup$id == id & sup$dataset == "m3d", ]; e <- sup[sup$id == id & sup$dataset == "ecomac", ]; a <- st1[st1$id == id, ]
  data.frame(arm = paste0(SA_ARMS$arm[SA_ARMS$id == id], " (", SA_ARMS$version[SA_ARMS$id == id], if (!is.na(SA_ARMS$tau_ladder[SA_ARMS$id == id])) paste0(", logits s/", SA_ARMS$tau_ladder[SA_ARMS$id == id]) else "", ")"),
             `M3D support obs / perm` = sprintf("%g / %g", m$support_median, m$perm_support_median_of_medians), `M3D eff. partners obs` = f2(m$eff_median), `M3D share support 1` = f2(m$share_support1), `M3D share abstain` = f2(m$share_abstain), `M3D ratio` = f2(m$support_ratio_obs_over_perm), `M3D separated` = m$separated,
             `EcoMAC support obs / perm` = sprintf("%g / %g", e$support_median, e$perm_support_median_of_medians), `EcoMAC eff. partners obs` = f2(e$eff_median), `EcoMAC share support 1` = f2(e$share_support1), `EcoMAC share abstain` = f2(e$share_abstain), `EcoMAC ratio` = f2(e$support_ratio_obs_over_perm), `EcoMAC separated` = e$separated,
             `passes gate` = a$pass_gate, check.names = FALSE) }))
hcu <- do.call(rbind, lapply(c("HCU_u"), function(id) data.frame(arm = "Higher-criticism k* (uncapped)", `M3D support obs / perm` = sprintf("%g / %g", sv("m3d", id, "support_median"), sv("m3d", id, "perm_support_median_of_medians")), `EcoMAC support obs / perm` = sprintf("%g / %g", sv("ecomac", id, "support_median"), sv("ecomac", id, "perm_support_median_of_medians")), check.names = FALSE)))
s2 <- do.call(rbind, lapply(DSS, function(ds) { d <- M[M$dataset == ds & M$role %in% c("arm", "ladder", "comparator", "reference"), ]; d <- d[order(match(d$role, c("reference", "arm", "comparator", "ladder"))), ]
  data.frame(dataset = DSL[[ds]], method = d$method, `TF-to-gene` = f2(d$tf, 3), `co-membership` = f2(d$cm, 3), complexes = f2(d$cx, 2), Q = f2(d$Q, 3), regret = pct(d$regret), check.names = FALSE) }))
rg <- S; rg <- data.frame(method = rg$method, role = rg$role, constants = rg$n_constants, M3D = pct(rg$regret_m3d), EcoMAC = pct(rg$regret_ecomac), K562 = pct(rg$regret_k562), HepG2 = pct(rg$regret_hepg2), `max regret` = pct(rg$max_regret), `mean regret` = pct(rg$mean_regret), check.names = FALSE)
cons$version <- ifelse(cons$role == "ladder", paste0(cons$version, ", logits s/", cons$tau), cons$version); cons$version[cons$id %in% c("SM_c", "EN_c")] <- paste0(cons$version[cons$id %in% c("SM_c", "EN_c")], " (also the tau 1 rung)")
pc <- cons[, c("arm", "version", "constants", "n_constants")]; names(pc) <- c("method", "version", "fixed constants beyond depth 9 and laziness 0.5", "count")
nf <- st1[st1$role == "arm" & !st1$pass_gate, ]
ur <- do.call(rbind, lapply(DSS, function(ds) { P <- rd(sprintf("points_%s.csv", ds)); data.frame(dataset = DSL[[ds]], id = P$id, unreachable = P$unreachable_share_P9, stringsAsFactors = FALSE) }))
ur <- ur[!is.na(ur$unreachable), ]; urw <- do.call(rbind, lapply(unique(ur$id), function(id) { x <- ur[ur$id == id, ]; r <- stats::setNames(rep("NA", length(DSS)), DSL[DSS]); r[x$dataset] <- sprintf("%.4f", x$unreachable); a_ <- SA_ARMS[SA_ARMS$id == id, ]
  data.frame(method = if (nrow(a_)) paste0(a_$arm, " (", a_$version, if (!is.na(a_$tau_ladder)) paste0(", logits s/", a_$tau_ladder) else "", ")") else id, t(r), check.names = FALSE) }))
gl_wcsv(ur, file.path(OUTD, "unreachable_share.csv"))
L <- c("# Sparse attention, empirical Bayes and Berk-Jones arms: results", "",
 "Exploratory and descriptive; spent truths; nothing here changes the registered tcaCLR. Plan: docs/plans/sparse_attention_eb_bj_plan.md (not edited). All numbers are read from the CSV files in this directory.", "",
 "## Gates before any scoring", "", mdt(gates), "", "Unit tests of the sort-based sparsemax and 1.5-entmax against bisection solvers: see unit_tests.csv (all within 1e-9).", "",
 "## Stage 1 (truth-free, M3D and EcoMAC): support and effective partners, observed against 10 held-out permutations", "",
 "Support = number of partners with a positive weight (an abstaining gene has support 0 and attends to itself); effective partners = exp(entropy) of the partner weights; permuted values are the median over permutations 1 to 10 of the per-permutation median. Gate: median effective partners in [1.5, 40], share of genes with support 1 at most 0.5, share abstaining at most 0.25, on both datasets (observed rows). Separation (ratio outside [0.8, 1.25]) is reported, not gated.", "", mdt(s1), "",
 "Higher-criticism reference sizes (uncapped k*, Gaussian p): " , mdt(hcu), "",
 sprintf("Arms and versions failing the gate (not scored in Stage 2): %s.", if (nrow(nf)) paste(sprintf("%s (%s)", nf$arm, nf$version), collapse = "; ") else "none"), "",
 "## Stage 2 (scoring): TF-to-gene and co-membership AUPR / base, complexes (human only), Q and regret", "", mdt(s2), "",
 "## Regret table next to the references", "", "Regret = 1 - Q / Q_best, Q_best the best Q among the seven fixed references and all scored arms on that dataset. Negative regret means the method beats every reference and arm. Ladder rungs and the higher-criticism comparator are shown but are not in Q_best.", "", mdt(rg), "",
 "## Why the sparse arms fail: share of gene pairs with P^9 exactly 0 (unreachable; the read-out sets them to 0)", "", mdt(urw), "",
 "## Reading of section 5, applied literally", "", sprintf("An arm is parameter-light and competitive if its maximum regret is at most UT's (%s) plus 1 percentage point AND it has fewer fixed constants than UT (%d).", pct(UTm$max_regret), UTm$n_constants), "", mdt(R5), "",
 if (any5) sprintf("Conclusion: %s meet(s) both conditions.", paste(R5$arm[R5$parameter_light_and_competitive], collapse = "; ")) else "Conclusion: no arm meets both conditions, so the cap (or a temperature) cannot be removed within epsilon by these rules and UT stays the reference.", "",
 "Sensitivity (reported, not a second test): regret against the best rung of the stored global-temperature and local-width ladders.", "", mdt(R5s), "",
 "## Predictions", "", paste(sprintf("%d. **%s**", 1:5, verdict), collapse = "\n"), "", "Clause by clause (rule: a prediction is FAILED if any evaluable clause failed, HELD if all evaluable clauses held; clauses on arms that failed Stage 1 and so were not scored are not evaluable; for sparsemax (capped) the regret clause uses the descriptive tau 1 rung of the scale ladder, which is the same operator). Interpretations fixed before reading results: 'within X percent' is two-sided on Q / Q_reference except prediction 2, where 'reaching within 5 percent' is Q >= 0.95 Q_UT; sparsemax and 1.5-entmax both must reach it for prediction 2; the ordering clause of prediction 1 uses mean regret over the four datasets.", "", mdt(VV), "",
 "## Parameter-count table (fixed constants counted as in section 1)", "", mdt(pc), "",
 "## Choices where the plan was silent or ambiguous (fixed before any number)", "",
 "- Empirical Bayes, adaptive shrinkage: ashr with mixcompdist = \"normal\" (the plan says normal mixture prior; the package default mixture is uniform), standard error 1, all other defaults; input = the correlation-corrected unclipped Stouffer t of part 4 (null N(0,1)); weights 1 - lfdr of the candidates; a row whose raw weights sum below 1, or whose fit failed, abstains.",
 "- Empirical Bayes, Efron local false discovery rate: package locfdr with nulltype = 2 (central matching, as the plan states; the package default is nulltype 1, maximum likelihood), plot = 0, other defaults; a row where the package stops (\"CM estimation failed\") abstains and is counted as abstaining; no fallback fit.",
 "- Berk-Jones: one-sided statistic n KL(k/n || p_(k)) over k up to 10 percent of n with k/n > p_(k), on the Gaussian upper-tail p of part 4's arm H-G; no further restriction (the higher-criticism filter p_(k) >= 1/n is not applied, as the plan names only the 10 percent restriction); k* = 0 abstains; sets ranked by p.",
 "- Capped versions: the registered top-50 positive candidates by score (equal to gt_topmat, checked); uncapped: all positive candidates. Berk-Jones and higher-criticism sets are ranked by p, not by score, as in part 4.",
 "- Held-out permutations: all ten (seeds ED seed + 7000 + p, p = 1..10), the observed rho_hat applied to each; the separation ratio uses the median over permutations of the per-permutation median support (permutation 10 alone is in stage1_support.csv). The Stage 1 gate needs both datasets to pass.",
 "- The scale-ladder rungs (tau 2 and 4) and the higher-criticism comparator are scored whatever their gate status (descriptive); tau 1 is the unit-scale arm itself.", "")
writeLines(L, file.path(OUTD, "report.md")); cat(paste(verdict, collapse = "\n"), "\n"); print(VV[, c("prediction", "clause", "result")], right = FALSE, row.names = FALSE)
