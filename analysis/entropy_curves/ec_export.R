# Export the signed (unclipped) Stouffer first score for the entropy-curve plot. No truth is used.
#   Rscript analysis/entropy_curves/ec_export.R --ds m3d|yeast
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
O <- gl_options(commandArgs(TRUE), list(ds = "", threads = 8L, out = "results/entropy_curves")); ds <- O$ds
stopifnot(ds %in% c("m3d", "yeast"))
D <- if (ds == "m3d") hc_data(ds, 0L, FALSE) else wl_load(ds)
X <- D$X; rm(D); f <- gl_fit(X, O$threads); S <- gl_unclipped_clr(f$mi)
writeBin(as.vector(S), file.path(O$out, paste0("S_", ds, ".f32")), size = 4L)
writeLines(as.character(nrow(S)), file.path(O$out, paste0("S_", ds, ".n")))
cat(ds, "genes", nrow(S), "max asymmetry", max(abs(S - t(S))), "\n")
