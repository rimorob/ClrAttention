# Assembles results/symlog_arm/report_tables.txt from the csv outputs of sl_run.R / sl_read.R (both datasets). Run: Rscript analysis/symlog_arm/sl_tables.R
o <- "results/symlog_arm"; rd <- function(x) do.call(rbind, lapply(c("m3d", "ecomac"), function(d) utils::read.csv(file.path(o, sprintf("%s_%s.csv", x, d)), stringsAsFactors = FALSE)))
sink(file.path(o, "report_tables.txt")); options(width = 200)
cat("Units: AUPR/base = average precision divided by the positive rate of the truth. strong/confirmed = RegulonDB regulons with strong or confirmed evidence; all = all-evidence regulons.\n\n")
ce <- rd("cells"); ce <- ce[ce$scope == "raw", ]; ce$arm <- factor(ce$arm, c("CLR", "LOCAL", "SYMLOG"))
for (m in c("pooled_aupr_over_base", "tf_aupr_ratio", "tf_auroc_median")) { x <- ce[ce$metric == m, ]; w <- reshape(x[, c("dataset", "truth", "arm", "value")], idvar = c("dataset", "truth"), timevar = "arm", direction = "wide")
  w$sym_over_local <- w$value.SYMLOG / w$value.LOCAL; cat("== ", m, "\n"); print(w, digits = 4, row.names = FALSE); cat("\n") }
cat("== TF-to-gene AUPR/base with and without same-operon TF-target pairs\n"); av <- rd("edge_arm_values"); w <- reshape(av[, c("dataset", "truth", "variant", "arm", "aupr_over_base", "n_pairs", "n_pos")], idvar = c("dataset", "truth", "variant", "n_pairs", "n_pos"), timevar = "arm", direction = "wide"); print(w, digits = 4, row.names = FALSE)
cat("\n== TF-block bootstrap (1000 resamples, seed 1) ratios\n"); print(rd("edge_ratios"), digits = 4, row.names = FALSE)
cat("\n== FliZ share and distinct TFs, top 100 TF edges\n"); print(rd("fliz_share"), digits = 3, row.names = FALSE)
cat("\n== per-regulon AP paired, SYMLOG vs reference, by size bin (median of AP ratios)\n"); print(rd("regulon_paired"), digits = 4, row.names = FALSE); sink()
