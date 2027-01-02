# Development dataset M3D (spent truth: RegulonDB strong and confirmed) in the common structure, built from the code of the development scores (analysis/signed_z/sz_run.R).
# Used only by the tests; the held-out loaders do not use any of this.
ho_dev_common <- function(ds = "m3d") {
  suppressPackageStartupMessages({ source("analysis/pareto/pa_lib.R") })
  D <- wl_load(ds); u <- D$edge$SC; genes <- D$genes; Ec <- sb_load_ecoli(ds); stopifnot(identical(Ec$genes, genes), identical(rownames(Ec$X), genes))
  tg <- u$targets; edges <- data.frame(regulator = genes[as.integer(rep(names(tg), lengths(tg)))], target = genes[unlist(tg, use.names = FALSE)], stringsAsFactors = FALSE)
  reg <- Ec$bench$SC$reg; groups <- lapply(reg$members, function(ix) genes[ix]); operon <- Ec$bench$SC$operon
  T <- ho_truth("RegulonDB strong and confirmed", edges, genes, groups = groups, operon = operon)
  X <- Ec$X; profiles <- data.frame(id = sprintf("e%03d", seq_len(ncol(X))), group = NA_character_, condition = NA_character_)
  ho_common(ds, X, profiles, list(sc = T), list(main = list(truths = "sc")), hashes = data.frame(file = "development dataset", sha256 = NA)) }
