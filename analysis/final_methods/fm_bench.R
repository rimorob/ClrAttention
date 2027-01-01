#!/usr/bin/env Rscript
# Run time and peak memory of the two final methods on a first-score matrix.
#   OPENBLAS_NUM_THREADS=8 nice -n 19 Rscript analysis/final_methods/fm_bench.R <S.rds | random:G> [unit|local|both]
# random:G makes a symmetric G x G matrix of standard-normal-like scores (for memory tests at sizes without data).
lib <- Sys.getenv("CLR_LIB", ""); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(clr))
a <- commandArgs(TRUE); what <- if (length(a) > 1L) a[2] else "both"
hwm <- function() as.numeric(gsub("[^0-9]", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024^2
if (grepl("^random:", a[1])) { G <- as.integer(sub("random:", "", a[1])); set.seed(1); S <- matrix(rnorm(G * G), G, G); S <- (S + t(S)) / sqrt(2); diag(S) <- 0; invisible(gc(verbose = FALSE))
} else S <- readRDS(a[1])
G <- nrow(S); mat_gb <- 8 * G^2 / 1024^3
cat(sprintf("genes %d; one matrix %.2f GB; peak after loading %.2f GB\n", G, mat_gb, hwm()))
for (m in c("unit", "local")) if (what %in% c(m, "both")) {
  t0 <- Sys.time(); R <- if (m == "unit") attention_unit_width(S) else attention_local_width(S)
  cat(sprintf("%-5s width: %.0f s; peak RSS so far %.2f GB (%.1f matrices); sum of result %.10g\n", m, as.numeric(difftime(Sys.time(), t0, units = "secs")), hwm(), hwm() / mat_gb, sum(R))); rm(R); invisible(gc(verbose = FALSE))
}
