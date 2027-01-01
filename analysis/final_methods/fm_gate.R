#!/usr/bin/env Rscript
# Gate for the package versions of the two final methods (R/final_methods.R) against the analysis code.
#   1. synthetic 300 genes: full score matrices of attention_unit_width / attention_local_width against mr_methods
#      (analysis/method_refresh/mr_lib.R): largest absolute difference at most 1e-8
#   2. M3D: point scores (TF-to-gene and co-membership area under the precision-recall curve over base rate) from the package
#      functions against results/all_partners/scores_m3d.csv (arms unit_all, local_all): relative difference at most 1e-6
#      (results/method_refresh/scores_m3d.csv holds the same two rows and is checked too)
# Exploratory truths already spent on M3D; B. subtilis is not touched. Run from the repo root at low priority:
#   OPENBLAS_NUM_THREADS=8 nice -n 19 Rscript analysis/final_methods/fm_gate.R [--threads 8] [--skip-real] [--save-S path.rds]
# CLR_LIB (optional) is a library path holding the package version to test (put first on the library path).
# Output: analysis/final_methods/out/gate_synthetic.csv, gate_m3d.csv, run.log
lib <- Sys.getenv("CLR_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
args <- commandArgs(TRUE); skip_real <- "--skip-real" %in% args
thr <- if ("--threads" %in% args) as.integer(args[which(args == "--threads") + 1L]) else 8L; stopifnot(thr <= 8L)
save_S <- if ("--save-S" %in% args) args[which(args == "--save-S") + 1L] else NULL
OUT <- "analysis/final_methods/out"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(clr)); stopifnot(packageVersion("clr") >= "0.3.0")
logf <- file.path(OUT, "run.log"); say <- function(...) { m <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
T0 <- Sys.time(); vmhwm <- function() { l <- grep("^VmHWM", readLines("/proc/self/status"), value = TRUE); as.numeric(gsub("[^0-9]", "", l)) / 1024^2 }
say(sprintf("clr %s; OpenBLAS threads %s", packageVersion("clr"), Sys.getenv("OPENBLAS_NUM_THREADS", "default")))

## ---- 1. synthetic ---------------------------------------------------------------------------------------------------------------------
# the libraries of the analysis code (signed-z plan: row z of the mutual information, operators, walk, read-outs)
suppressPackageStartupMessages({ source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R"); source("analysis/signed_z/sz_lib.R") })
source("analysis/method_refresh/mr_lib.R"); stopifnot(HCE$t == 9L, HCE$keff == 10, GL$alpha == 0.5)
src <- readLines("analysis/signed_z/sz_run.R"); k <- grep("^symlog_vec <- function", src); stopifnot(length(k) == 1L); eval(parse(text = src[k:(k + 3L)]))   # symlog_vec, unchanged
set.seed(20270101); G0 <- 300L; n0 <- 150L
fac <- matrix(rnorm(12 * n0), 12, n0); load <- matrix(0, G0, 12); load[cbind(seq_len(G0), sample(12, G0, TRUE))] <- runif(G0, 0.4, 1.2)
X0 <- load %*% fac + matrix(rnorm(G0 * n0), G0, n0); rownames(X0) <- sprintf("g%03d", seq_len(G0))
M0 <- bspline_mi(X0, bins = 10, threads = 1); U <- gl_ut(G0); G <- G0
ref <- list(); keep <- function(id, v, quiet = FALSE) ref[[id]] <<- v
mr_methods(M0, U, keep, symlog_vec)
S0 <- clr_calibrate(M0)                                       # signed Stouffer, no clipping (package)
mine <- list(unit_all = attention_unit_width(S0), local_all = attention_local_width(S0))
gs <- do.call(rbind, lapply(names(mine), function(a) { R <- mine[[a]]
  data.frame(method = a, max_abs_diff_packed = max(abs(R[U$ut] - ref[[a]])), max_abs_diff_lower_triangle = max(abs(R[U$utT] - ref[[a]])),
             asymmetry = max(abs(R - t(R))), max_abs_diagonal = max(abs(diag(R))), dimnames_kept = identical(dimnames(R), dimnames(S0)),
             score_range = diff(range(ref[[a]])), stringsAsFactors = FALSE) }))
gs$pass <- with(gs, max_abs_diff_packed <= 1e-8 & max_abs_diff_lower_triangle <= 1e-8 & asymmetry <= 1e-8 & max_abs_diagonal == 0 & dimnames_kept)
utils::write.csv(gs, file.path(OUT, "gate_synthetic.csv"), row.names = FALSE); print(gs, digits = 3)
say(sprintf("synthetic gate (300 genes): max abs difference %.3g; %s", max(gs$max_abs_diff_packed), if (all(gs$pass)) "PASSED" else "FAILED"))
if (!all(gs$pass)) quit(status = 1)
if (skip_real) quit(status = 0)

## ---- 2. M3D ---------------------------------------------------------------------------------------------------------------------------
# the truth block and fit of analysis/signed_z/sz_run.R, unchanged (only the command line, output folder and the synthetic-gate check differ)
src <- readLines("analysis/signed_z/sz_run.R"); cut <- grep("^## ---- continuity arms", src); stopifnot(length(cut) == 1L)
src <- src[seq_len(cut - 1L)]; src <- src[!grepl("gate_synthetic.csv", src, fixed = TRUE)]
src <- gsub("commandArgs(TRUE)", sprintf("c('--ds','m3d','--threads','%d','--out','%s')", thr, OUT), src, fixed = TRUE)
eval(parse(text = src)); stopifnot(ds == "m3d")
# C = package signed Stouffer scores of the fitted object (ClrAttention calibrate(combine = 'stouffer', clip = FALSE))
stopifnot(isSymmetric(unname(C)), any(C < 0)); if (!is.null(save_S)) saveRDS(C, save_S)
t1 <- Sys.time(); RU <- attention_unit_width(C, threads = NULL); tu <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
t1 <- Sys.time(); RL <- attention_local_width(C); tl <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
say(sprintf("M3D: %d genes; unit width %.0f s, local width %.0f s; process peak RSS so far %.2f GB", nrow(C), tu, tl, vmhwm()))
PK <- list(unit_all = pt(replace(RU[U$ut], !is.finite(RU[U$ut]), 0)), local_all = pt(replace(RL[U$ut], !is.finite(RL[U$ut]), 0)))
rd <- function(f) { x <- utils::read.csv(f, stringsAsFactors = FALSE); x[x$dataset == "m3d", ] }
EX <- list(all_partners = rd("results/all_partners/scores_m3d.csv"), method_refresh = rd("results/method_refresh/scores_m3d.csv"))
gate <- do.call(rbind, lapply(names(EX), function(f) do.call(rbind, lapply(names(PK), function(a) { s <- EX[[f]][EX[[f]]$arm == a, ]; stopifnot(nrow(s) == 1L)
  ex <- c(s$tf_gene_aupr_over_base, s$comembership_aupr_over_base)
  data.frame(file = sprintf("results/%s/scores_m3d.csv", f), method = a, metric = c("TF-to-gene", "co-membership"), package = PK[[a]][1:2], expected = ex, rel_diff = abs(PK[[a]][1:2] / ex - 1), stringsAsFactors = FALSE) }))))
gate$pass <- gate$rel_diff <= 1e-6; utils::write.csv(gate, file.path(OUT, "gate_m3d.csv"), row.names = FALSE); print(gate, digits = 12)
say(sprintf("M3D gate: max relative difference %.3g; %s; total %.0f s, peak RSS %.2f GB", max(gate$rel_diff), if (all(gate$pass)) "PASSED" else "FAILED",
            as.numeric(difftime(Sys.time(), T0, units = "secs")), vmhwm()))
if (!all(gate$pass)) quit(status = 1)
