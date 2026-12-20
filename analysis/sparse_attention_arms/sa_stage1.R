#!/usr/bin/env Rscript
# Stage 1 (truth-free gate, plan section 2): support and effective-partner distributions of every arm and version on M3D and EcoMAC, observed against the 10 held-out
# permutations; separation ratio; gate. No truth file is read. Writes stage1_support.csv, stage1_gate.csv.
#   Rscript analysis/sparse_attention_arms/sa_stage1.R
suppressPackageStartupMessages(source("analysis/sparse_attention_arms/sa_lib.R"))
say <- gl_say(file.path(SA$out, "stage1.log")); say("Stage 1 (truth-free): reading per-gene tables only")
IDS <- c(SA_ARMS$id, "HCU_u"); q <- function(x, p) if (length(x)) unname(stats::quantile(x, p)) else NA_real_
getcol <- function(pg, id, what) if (id == "HCU_u") { if (what == "support") pg$kstar_hc else ifelse(pg$kstar_hc > 0, pg$kstar_hc, NA) } else pg[[paste0(what, "_", id)]]
summ <- function(pg, id) { s <- getcol(pg, id, "support"); e <- getcol(pg, id, "eff"); n <- length(s)
  data.frame(n_genes = n, support_median = stats::median(s), support_q10 = q(s, .1), support_q90 = q(s, .9), eff_median = stats::median(e, na.rm = TRUE), eff_q10 = q(e[is.finite(e)], .1), eff_q90 = q(e[is.finite(e)], .9),
             share_support1 = mean(s == 1), share_abstain = mean(s == 0), support_median_nonabstaining = stats::median(s[s > 0])) }
rows <- list()
for (ds in c("m3d", "ecomac")) {
  ob <- utils::read.csv(file.path(SA$out, "stage1", sprintf("pergene_%s_p00.csv", ds))); pp <- lapply(SA$perms, function(p) utils::read.csv(file.path(SA$out, "stage1", sprintf("pergene_%s_p%02d.csv", ds, p))))
  for (id in IDS) { so <- summ(ob, id); sp <- do.call(rbind, lapply(pp, summ, id = id)); s10 <- sp[length(pp), ]
    pm <- stats::median(sp$support_median); em <- stats::median(sp$eff_median)
    ratio <- if (pm > 0) so$support_median / pm else if (so$support_median > 0) Inf else NaN; ratio_e <- if (em > 0 && is.finite(em)) so$eff_median / em else NA_real_
    sepr <- if (is.nan(ratio)) FALSE else ratio < SA$sep_band[1] || ratio > SA$sep_band[2]
    rows[[length(rows) + 1L]] <- cbind(data.frame(dataset = ds, id = id), so, data.frame(
      perm_support_median_of_medians = pm, perm_support_median_min = min(sp$support_median), perm_support_median_max = max(sp$support_median), perm10_support_median = s10$support_median,
      perm_eff_median_of_medians = em, perm_share_support1 = stats::median(sp$share_support1), perm_share_abstain = stats::median(sp$share_abstain),
      support_ratio_obs_over_perm = ratio, support_ratio_obs_over_perm10 = if (s10$support_median > 0) so$support_median / s10$support_median else if (so$support_median > 0) Inf else NaN, eff_ratio_obs_over_perm = ratio_e,
      separated = sepr, row.names = NULL)) } }
S <- do.call(rbind, rows); A <- SA_ARMS; A <- rbind(A, data.frame(id = "HCU_u", arm = "HCU", version = "uncapped k* (not an operator)", tau = NA, n_constants = NA, constants = "", role = "comparator", label = "Higher-criticism k* (uncapped), Gaussian p of arm H-G", tau_ladder = NA))
S <- merge(S, A[, c("id", "arm", "version", "tau", "role")], by = "id", sort = FALSE); S <- S[order(S$dataset, match(S$id, IDS)), c("dataset", "arm", "version", "tau", "role", "id", setdiff(names(S), c("dataset", "arm", "version", "tau", "role", "id")))]
gl_wcsv(S, file.path(SA$out, "stage1_support.csv"))
## gate: median effective partners in [1.5, 40], share support 1 <= 0.5, share abstaining <= 0.25, on the OBSERVED rows of BOTH datasets (separation reported, not gated)
Gt <- do.call(rbind, lapply(SA_ARMS$id, function(id) { d <- S[S$id == id, ]; stopifnot(nrow(d) == 2L)
  ok <- function(r) is.finite(r$eff_median) && r$eff_median >= SA$gate$eff_lo - 1e-9 && r$eff_median <= SA$gate$eff_hi + 1e-9 &&   # 1e-9: uniform weights over exactly 40 partners give exp(entropy) = 40 up to rounding
     r$share_support1 <= SA$gate$share1_max && r$share_abstain <= SA$gate$abstain_max
  m <- d[d$dataset == "m3d", ]; e <- d[d$dataset == "ecomac", ]; a <- SA_ARMS[SA_ARMS$id == id, ]
  data.frame(id = id, arm = a$arm, version = a$version, tau = a$tau, role = a$role, m3d_eff_median = m$eff_median, ecomac_eff_median = e$eff_median, m3d_share_support1 = m$share_support1, ecomac_share_support1 = e$share_support1,
    m3d_share_abstain = m$share_abstain, ecomac_share_abstain = e$share_abstain, m3d_pass = ok(m), ecomac_pass = ok(e), pass_gate = ok(m) && ok(e),
    m3d_support_ratio = m$support_ratio_obs_over_perm, ecomac_support_ratio = e$support_ratio_obs_over_perm, m3d_separated = m$separated, ecomac_separated = e$separated,
    scored_in_stage2 = a$role %in% c("reference", "comparator", "ladder") || (ok(m) && ok(e)) || id %in% c("SM_c", "EN_c"),   # SM_c / EN_c are also the tau = 1 rungs of the plan's descriptive scale ladder (tau in 1, 2, 4), scored whatever their gate status
    stringsAsFactors = FALSE) }))
Gt$scored_as <- ifelse(Gt$role == "arm" & Gt$pass_gate, "arm (passed the gate)", ifelse(Gt$role == "arm" & Gt$scored_in_stage2, "scale-ladder rung tau 1 only (arm failed the gate)", ifelse(Gt$role == "arm", "not scored (failed the gate)", Gt$role)))
gl_wcsv(Gt, file.path(SA$out, "stage1_gate.csv")); print(Gt[, c("id", "m3d_eff_median", "ecomac_eff_median", "m3d_share_support1", "ecomac_share_support1", "m3d_share_abstain", "ecomac_share_abstain", "pass_gate", "m3d_support_ratio", "ecomac_support_ratio")], digits = 3, row.names = FALSE)
say("Stage 1 written: ", paste(Gt$id[Gt$pass_gate & Gt$role == "arm"], collapse = ", "), " pass the gate among the arms; failing arms: ", paste(Gt$id[!Gt$pass_gate & Gt$role == "arm"], collapse = ", "))
