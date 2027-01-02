# Loaders of the four held-out organisms (docs/plans/heldout_plan_DRAFT.md section 4). Source after ho_lib.R, from the repository root.
# Three separate steps so that truth and expression can be handled in separate processes:
#   ho_truth_raw(org)   regulator-to-gene edges (before any restriction to measured genes), truth variants named by the plan, operon table, gene identifiers of the truth side
#   ho_expression(org)  expression matrix (genes x profiles), profile annotation; zero-variance genes removed
#   ho_assemble(org, expr, raw)  the common structure of ho_lib.R (restricts the truth to the measured genes). Generic; used on made-up data in the tests.
#   ho_load(org)        expression + truth + assemble; refuses for the four held-out organisms unless the second freeze is committed.
# B. subtilis: written from the plan and the repository notes only. Everything about the format of its files that is not stated there is an explicit argument, and a missing
# argument stops with a message (see ho_bsub_raw, ho_bsub_expression).
# every data file a loader reads (relative paths), so that the manifest of hashes (ho_frozen.R, analysis/heldout/ho_manifest.R) names each of them, including the extracted
# peak files and the tab-separated tables actually parsed, not only the archives. part = "truth" or "expr" for the separate processes; bsub: list of the file paths from the config.
ho_data_files <- function(org, part = c("all", "truth", "expr"), root = "data/heldout", athal_truth = "results/arabidopsis_truth", athal_expr = "data/arabidopsis", bsub = NULL) {
  part <- match.arg(part); r <- function(...) file.path(root, c(...)); pk <- function(d) sort(list.files(r(d), pattern = "narrowPeak$", full.names = TRUE))
  L <- switch(org,
    mtb = list(truth = r("mtb_minch/tsv/s3_Sheet1.tsv", "mtb_minch/SuppData3.xlsx", "mtb_rustad/tsv/af1_SupplementaryTableS2.tsv", "mtb_rustad/AdditionalFile1.xlsx", "mtb_genes/gene_info.csv"), expr = r("mtb_expr/log_tpm.csv", "mtb_expr/sample_table.csv")),
    paer = list(truth = c(r("paer_GSE241603/GSE241603_peaks_files.tar.gz", "paer_GSE271817/GSE271817_peaks_files.tar.gz", "paer_annot/GCF_000006765.1_ASM676v1_genomic.gff.gz", "paer_annot/operons.rda", "paer_genes/PAcompendium_geneIDs.txt"),
                         pk("paer_GSE241603/x"), pk("paer_GSE271817/x")), expr = r("paer_genes/PAcompendium.rda")),
    athal = list(truth = file.path(athal_truth, c("edges_primary_top1000_m1000to0_any.csv.gz", "edges_sensitivity_top500_m1000to0_nearest.csv.gz")), expr = file.path(athal_expr, c("ath1_rma_genes.rds", "ath1_rma_qc.tsv", "cel_manifest.tsv"))),
    bsub = list(truth = unlist(bsub[c("regulation_file", "operon_file")], use.names = FALSE), expr = unlist(bsub[c("file", "conditions_file")], use.names = FALSE)), stop("unknown organism: ", org))
  if (org %in% c("mtb", "paer") && (length(L$truth) < 6L && org == "paer")) stop("no peak files found for P. aeruginosa")
  switch(part, truth = L$truth, expr = L$expr, all = c(L$truth, L$expr)) }
ho_drop_constant <- function(X) { keep <- apply(X, 1L, function(x) diff(range(x)) > 0); list(X = X[keep, , drop = FALSE], dropped = rownames(X)[!keep]) }
ho_dedupe <- function(e) unique(e[!is.na(e$regulator) & !is.na(e$target) & nzchar(e$regulator) & nzchar(e$target), c("regulator", "target")])

## ---- M. tuberculosis -----------------------------------------------------------------------------------------------------------------------------------
# truth: Minch et al. 2015 binding (Supplementary Data 3) and Rustad et al. 2014 overexpression response (|log2 fold change| > 1 and adjusted p < 0.01); scored separately, counted once.
ho_mtb_raw <- function(root = "data/heldout") {
  rd <- function(f) strsplit(readLines(f), "\t", fixed = TRUE)
  b <- rd(file.path(root, "mtb_minch/tsv/s3_Sheet1.tsv")); b <- b[vapply(b, function(z) length(z) >= 2 && grepl("^Rv", z[1]) && grepl("^Rv", z[2]), NA)]
  bind <- ho_dedupe(data.frame(regulator = vapply(b, `[`, "", 1), target = vapply(b, `[`, "", 2)))
  s <- rd(file.path(root, "mtb_rustad/tsv/af1_SupplementaryTableS2.tsv")); hdr <- s[[9]]; g <- s[-(1:10)]; g <- g[vapply(g, function(z) length(z) >= 1 && grepl("^Rv", z[1]), NA)]
  pad <- function(z, n) c(z, rep("", max(0, n - length(z))))[seq_len(n)]; g <- lapply(g, pad, n = 416); gid <- vapply(g, `[`, "", 1)
  num <- function(cols) suppressWarnings(matrix(as.numeric(unlist(lapply(g, `[`, cols))), nrow = length(g), byrow = TRUE)); FC <- num(5:210); AP <- num(211:416); tfc <- hdr[5:210]; stopifnot(length(tfc) == 206, !anyDuplicated(tfc))
  over <- do.call(rbind, lapply(seq_along(tfc), function(k) { h <- gid[!is.na(FC[, k]) & !is.na(AP[, k]) & abs(FC[, k]) > 1 & AP[, k] < 0.01]; if (length(h)) data.frame(regulator = tfc[k], target = h) else NULL })); over <- ho_dedupe(over)
  gi <- utils::read.csv(file.path(root, "mtb_genes/gene_info.csv"))$locus_tag
  list(org = "mtb", truths = list(binding = bind, overexpression = over), truthsets = list(main = list(truths = c("binding", "overexpression"))), operon = NULL, universe = gi,
       hashes = ho_files_hash(ho_data_files("mtb", "truth", root)),
       notes = "Two truths scored separately; counted once (targets united) for regulators, clusters and inclusion; no operon table on file, so no same-operon handling.",
       flags = list(no_overlap = TRUE, not_inferred = TRUE)) }   # verified 1 January 2027 (plan section 4 item 6): all 647 profiles are RNA sequencing; the truths are ChIP sequencing and microarrays (GSE59086, not in the compendium)
ho_mtb_expression <- function(root = "data/heldout") {
  e <- utils::read.csv(file.path(root, "mtb_expr/log_tpm.csv"), row.names = 1, check.names = FALSE); X <- as.matrix(e); if (anyNA(X)) stop("NA in the M. tuberculosis expression table")
  st <- utils::read.csv(file.path(root, "mtb_expr/sample_table.csv"), check.names = FALSE); stopifnot(identical(colnames(X), st$sample))
  d <- ho_drop_constant(X); list(X = d$X, profiles = data.frame(id = colnames(X), group = st$project, condition = paste(st$project, st$condition, sep = ":")), dropped = d$dropped,
       hashes = ho_files_hash(ho_data_files("mtb", "expr", root)), notes = "Profiles grouped by the 'project' column of the sample table (study); condition = project:condition.") }

## ---- P. aeruginosa -------------------------------------------------------------------------------------------------------------------------------------
# truth: ChIP-seq peak files of two series (GSE241603, GSE271817); a gene is a target of a factor if a peak summit lies -150 to +70 of its start (strand-aware, RefSeq annotation).
ho_paer_peaks <- function(dir) { f <- list.files(dir, pattern = "narrowPeak$", full.names = TRUE)
  do.call(rbind, lapply(f, function(x) { p <- utils::read.delim(x, header = FALSE, stringsAsFactors = FALSE); data.frame(factor = sub("_peaks.*", "", basename(x)), summit = p$V2 + p$V10 + 1L) })) }
ho_paer_edges <- function(P, ga) { out <- list()
  for (f in unique(P$factor)) { s <- sort(P$summit[P$factor == f & !is.na(P$summit)]); plus <- ga$strand == "+"; wl <- ifelse(plus, ga$start - 150L, ga$end - 70L); wh <- ifelse(plus, ga$start + 70L, ga$end + 150L)
    hit <- findInterval(wh, s) - findInterval(wl - 1L, s) > 0; if (any(hit)) out[[f]] <- data.frame(regulator = f, target = ga$id[hit], stringsAsFactors = FALSE) }
  do.call(rbind, out) }
ho_paer_raw <- function(root = "data/heldout") {
  pg <- readLines(file.path(root, "paer_genes/PAcompendium_geneIDs.txt"))
  gff <- readLines(gzfile(file.path(root, "paer_annot/GCF_000006765.1_ASM676v1_genomic.gff.gz"))); gff <- strsplit(gff[!grepl("^#", gff)], "\t", fixed = TRUE)
  gff <- gff[vapply(gff, function(z) length(z) >= 9 && z[3] %in% c("gene", "pseudogene"), NA)]
  ga <- data.frame(id = sub(".*locus_tag=([^;]+).*", "\\1", vapply(gff, `[`, "", 9)), start = as.integer(vapply(gff, `[`, "", 4)), end = as.integer(vapply(gff, `[`, "", 5)), strand = vapply(gff, `[`, "", 7), stringsAsFactors = FALSE)
  ga <- ga[grepl("^PA[0-9]+$", ga$id), ]
  E1 <- ho_paer_edges(ho_paer_peaks(file.path(root, "paer_GSE241603/x")), ga); E2 <- ho_paer_edges(ho_paer_peaks(file.path(root, "paer_GSE271817/x")), ga)
  main <- ho_dedupe(rbind(E1, E2)); k1 <- paste(E1$regulator, E1$target); k2 <- paste(E2$regulator, E2$target); both_gene <- ho_dedupe(E1[k1 %in% k2, ])
  meas <- function(E, f) { t <- setdiff(intersect(E$target[E$regulator == f], pg), f); length(t) > 0 }; fs <- intersect(unique(E1$regulator), unique(E2$regulator))
  fboth <- fs[vapply(fs, function(f) meas(E1, f) && meas(E2, f), NA)]; both_factor <- main[main$regulator %in% fboth, ]
  ops <- local({ e <- new.env(); load(file.path(root, "paer_annot/operons.rda"), e); get("operons", e) }); op <- unlist(lapply(seq_along(ops), function(k) stats::setNames(rep(names(ops)[k], length(ops[[k]])), ops[[k]])))
  op <- op[!duplicated(names(op))]
  list(org = "paer", truths = list(union = main, both_series_gene = both_gene, both_series_factor = both_factor),
       truthsets = list(main = list(truths = "union"), target_in_both_series = list(truths = "both_series_gene"), factor_with_target_in_each_series = list(truths = "both_series_factor"),
                        drop_same_operon_tf_pairs = list(truths = "union", drop_operon_tf = TRUE)), operon = op, universe = pg,
       hashes = ho_files_hash(ho_data_files("paer", "truth", root)),
       notes = "Main: union of the two series, summit -150 to +70 of the start codon. Sensitivities: target in both series; factor with a target in each series; same-operon regulator-to-target pairs dropped (ADAGEpath operon table).",
       flags = list(no_overlap = TRUE, not_inferred = TRUE)) }   # verified 1 January 2027 (plan section 4 item 6): all 1,051 profiles are microarray CEL files; the truth is ChIP sequencing
ho_paer_expression <- function(root = "data/heldout") {   # loads the compendium's R data file (data frame: geneID + one column per CEL file); only expression is touched here
  e <- new.env(); load(file.path(root, "paer_genes/PAcompendium.rda"), e); d <- get("PAcompendium", e); X <- as.matrix(d[, -1L, drop = FALSE]); rownames(X) <- d[[1L]]
  if (anyNA(X)) stop("NA in the P. aeruginosa compendium"); dd <- ho_drop_constant(X)
  list(X = dd$X, profiles = data.frame(id = colnames(X), group = NA_character_, condition = NA_character_), dropped = dd$dropped, hashes = ho_files_hash(ho_data_files("paer", "expr", root)),
       notes = "No study or condition record on file (profiles are named by CEL file): half-samples are random halves of the profiles, and averaging per condition is not available.") }

## ---- Arabidopsis ---------------------------------------------------------------------------------------------------------------------------------------
# truth: DAP-seq edges built by analysis/arabidopsis_truth/at_truth_grid.py under docs/plans/arabidopsis_truth_rule.md (primary and the pre-declared sensitivity rule)
ho_athal_raw <- function(root = "results/arabidopsis_truth") {
  rd <- function(f) { e <- utils::read.csv(f, stringsAsFactors = FALSE); ho_dedupe(data.frame(regulator = e$regulator, target = e$target)) }
  f1 <- file.path(root, "edges_primary_top1000_m1000to0_any.csv.gz"); f2 <- file.path(root, "edges_sensitivity_top500_m1000to0_nearest.csv.gz"); p <- rd(f1); s <- rd(f2)
  list(org = "athal", truths = list(primary = p, top500_nearest = s), truthsets = list(main = list(truths = "primary"), top500_nearest_gene = list(truths = "top500_nearest")), operon = NULL,
       universe = sort(unique(c(p$regulator, p$target))), hashes = ho_files_hash(ho_data_files("athal", "truth", athal_truth = root)), notes = "Primary: one native-DNA experiment per factor, top 1,000 peaks, 0 to 1,000 bp downstream of the summit, any gene. Sensitivity: top 500 peaks, nearest gene.",
       flags = list(no_overlap = TRUE, not_inferred = TRUE)) }
ho_athal_expression <- function(root = "data/arabidopsis") {
  X <- readRDS(file.path(root, "ath1_rma_genes.rds")); if (anyNA(X)) stop("NA in the Arabidopsis matrix"); qc <- utils::read.delim(file.path(root, "ath1_rma_qc.tsv")); stopifnot(identical(colnames(X), qc$gsm))
  d <- ho_drop_constant(X); list(X = d$X, profiles = data.frame(id = qc$gsm, group = qc$series, condition = NA_character_), dropped = d$dropped,
       hashes = ho_files_hash(ho_data_files("athal", "expr", athal_expr = root)), notes = "Profiles grouped by GEO series (31). No condition record, so averaging per condition is not available.") }

## ---- B. subtilis: from the plan only; every unknown about the files is an argument --------------------------------------------------------------------------
.need <- function(x, what) if (is.null(x) || (length(x) == 1L && is.na(x))) stop("B. subtilis loader: '", what, "' must be given (the format is not stated in the plan or the repository notes)", call. = FALSE)
# A delimited table read with explicit separator, quoting and comment character; every row must have the same number of fields (no silent padding or truncation).
ho_read_table <- function(file, sep, quote, comment = "", what = "table", header = TRUE, as_character = FALSE, text_cols = character(0)) {
  if (!file.exists(file)) stop(what, " file not found: ", file, call. = FALSE)
  nf <- utils::count.fields(file, sep = sep, quote = quote, comment.char = comment, blank.lines.skip = TRUE)
  if (!length(nf) || anyNA(nf) || length(unique(nf)) != 1L) { tb <- table(nf, useNA = "ifany"); stop(what, " file ", file, ": rows do not all have the same number of fields (", paste0(names(tb), " fields in ", tb, " rows", collapse = "; "), "); check the separator and the quoting", call. = FALSE) }
  d <- utils::read.delim(file, sep = sep, header = FALSE, stringsAsFactors = FALSE, quote = quote, comment.char = comment, check.names = FALSE, fill = FALSE, colClasses = "character")   # read as text: the header is checked before R can rename repeats
  if (header) { h <- trimws(unlist(d[1L, ], use.names = FALSE)); if (anyDuplicated(h)) stop(what, " file ", file, ": duplicated column names in the header: ", paste(utils::head(unique(h[duplicated(h)]), 10), collapse = ", "), call. = FALSE); d <- d[-1L, , drop = FALSE]; names(d) <- h; rownames(d) <- NULL }
  if (!as_character) { cn <- setdiff(names(d), text_cols); d[cn] <- lapply(d[cn], utils::type.convert, as.is = TRUE) }
  d }
# Regulator and target names of a truth against the measured genes, by exact name: prints (returns) the unmatched ones and stops when more than `limit` of either set is unmatched.
ho_match_check <- function(edges, genes, what, limit = 0.2, show = 25L, stop_on = TRUE) {
  regs <- unique(edges$regulator); tg <- unique(edges$target); ur <- setdiff(regs, genes); ut <- setdiff(tg, genes); fr <- length(ur) / length(regs); ft <- length(ut) / length(tg)
  txt <- c(sprintf("%s: regulators not among the measured genes: %d of %d (%.1f%%)%s", what, length(ur), length(regs), 100 * fr, if (length(ur)) paste0(": ", paste(utils::head(ur, show), collapse = ", "), if (length(ur) > show) ", ..." else "") else ""),
           sprintf("%s: targets not among the measured genes: %d of %d (%.1f%%)%s", what, length(ut), length(tg), 100 * ft, if (length(ut)) paste0(": ", paste(utils::head(ut, show), collapse = ", "), if (length(ut) > show) ", ..." else "") else ""))
  if (fr > limit || ft > limit) { if (stop_on) stop(paste(txt, collapse = "\n"), "\nMore than ", 100 * limit, "% do not match by exact name; fix the gene identifiers before going on.", call. = FALSE)
    txt <- c(txt, sprintf("WARNING (%s, a variant: the limit of %.0f%% stops the main truth only): more than %.0f%% do not match by exact name", what, 100 * limit, 100 * limit)) }
  list(text = txt, n_reg_unmatched = length(ur), n_tgt_unmatched = length(ut)) }
# regulation_file: one row per regulator-to-gene link (rows of one link may repeat). cols: names of the columns holding the regulator, the regulated gene, the regulator type and the cited sources (source may be NA when unknown).
# tf_types / sigma_types / rna_types: values of the type column that mean transcription factor, sigma factor, regulatory RNA. source_sep: separator inside the sources field. nicolas_ids: the identifiers
# that the sources column uses for the Nicolas et al. 2012 study. quote: the quoting characters ("" for none), always explicit; comment: comment character ("" for none).
# Returns one row per unique (regulator, target, class). Sources are united over all rows of the link (plan section 4 item 7). nicolas_only: no row without a source and every cited source is the Nicolas study.
# untraceable: a row without a source and nothing but the Nicolas study otherwise (or no source at all). A link with any source other than Nicolas is neither.
ho_bsub_links <- function(regulation_file = NULL, cols = NULL, sep = NULL, tf_types = NULL, sigma_types = NULL, rna_types = NULL, source_sep = NULL, nicolas_ids = NULL, quote = NULL, comment = "", header = TRUE) {
  for (a in c("regulation_file", "cols", "sep", "quote", "tf_types", "sigma_types", "rna_types")) .need(get(a), a); .need(cols[["regulator"]], "cols['regulator']"); .need(cols[["target"]], "cols['target']"); .need(cols[["type"]], "cols['type']")
  d <- ho_read_table(regulation_file, sep, quote, comment, "regulation", header, as_character = TRUE); miss <- setdiff(stats::na.omit(unname(cols)), names(d))
  if (length(miss)) stop("columns not in the regulation file: ", paste(miss, collapse = ", "), "; found: ", paste(names(d), collapse = ", "), call. = FALSE)
  x <- data.frame(regulator = trimws(d[[cols[["regulator"]]]]), target = trimws(d[[cols[["target"]]]]), type = trimws(d[[cols[["type"]]]]), stringsAsFactors = FALSE)
  x$class <- ifelse(x$type %in% tf_types, "tf", ifelse(x$type %in% sigma_types, "sigma", ifelse(x$type %in% rna_types, "rna", "other")))
  key <- paste(x$regulator, x$target, x$class, sep = "\r"); first <- !duplicated(key); u <- x[first, c("regulator", "target", "class")]; u$n_rows <- as.integer(table(factor(key, unique(key))))
  if (!is.na(cols["source"]) && nzchar(cols[["source"]])) { .need(source_sep, "source_sep"); .need(nicolas_ids, "nicolas_ids")
    src <- strsplit(ifelse(is.na(d[[cols[["source"]]]]), "", as.character(d[[cols[["source"]]]])), source_sep, fixed = TRUE); src <- lapply(src, function(z) { z <- trimws(z); z[nzchar(z)] })
    g <- split(seq_along(src), factor(key, unique(key))); un <- lapply(g, function(i) unique(unlist(src[i]))); any_untr <- vapply(g, function(i) any(lengths(src[i]) == 0L), NA); all_nic <- vapply(un, function(z) all(z %in% nicolas_ids), NA)
    u$n_sources <- lengths(un)[unique(key)]; u$nicolas_only <- unname((!any_untr & lengths(un) > 0L & all_nic)[unique(key)]); u$untraceable <- unname((any_untr & all_nic)[unique(key)])
  } else { u$n_sources <- NA_integer_; u$nicolas_only <- NA; u$untraceable <- NA }
  rownames(u) <- NULL; u }
ho_bsub_raw <- function(regulation_file = NULL, cols = NULL, sep = NULL, tf_types = NULL, sigma_types = NULL, rna_types = NULL, source_sep = NULL, nicolas_ids = NULL, operon_file = NULL, operon_cols = NULL, operon_sep = "\t", universe = NULL, quote = NULL, comment = "", ...) {
  x <- ho_bsub_links(regulation_file, cols, sep, tf_types, sigma_types, rna_types, source_sep, nicolas_ids, quote = quote, comment = comment, ...); E <- function(d) ho_dedupe(d[, c("regulator", "target")])
  tf <- x[x$class == "tf", ]; all3 <- x[x$class %in% c("tf", "sigma", "rna"), ]; truths <- list(tf = E(tf), with_sigma_and_rna = E(all3))
  ts <- list(main = list(truths = "tf"), sigma_and_rna_added = list(truths = "with_sigma_and_rna"))
  if (!all(is.na(tf$nicolas_only))) { truths$tf_without_nicolas_only <- E(tf[!tf$nicolas_only, ]); ts$without_nicolas_only_links <- list(truths = "tf_without_nicolas_only") }
  op <- NULL; if (!is.null(operon_file)) { .need(operon_cols, "operon_cols (gene, operon)"); o <- ho_read_table(operon_file, operon_sep, quote, comment, "operon")
    miss <- setdiff(unname(operon_cols), names(o)); if (length(miss)) stop("columns not in the operon file: ", paste(miss, collapse = ", "), call. = FALSE)
    op <- stats::setNames(as.character(o[[operon_cols[["operon"]]]]), trimws(o[[operon_cols[["gene"]]]])); op <- op[!duplicated(names(op)) & nzchar(op)]; ts$drop_same_operon_tf_pairs <- list(truths = "tf", drop_operon_tf = TRUE) }
  list(org = "bsub", truths = truths, truthsets = ts, operon = op, universe = universe, links = x, hashes = ho_files_hash(c(regulation_file, operon_file)),
       notes = "SubtiWiki links: main analysis = transcription factors only; sigma factors and regulatory RNAs added as a sensitivity; links whose only cited source is the Nicolas study removed as a sensitivity (sources united over all rows of a link; a link with an untraceable row is not Nicolas-only).",
       flags = list(no_overlap = NA, not_inferred = NA, item7 = TRUE)) }   # plan section 4 item 7 replaces both flags for B. subtilis
# expression: a table with one row per gene (identifier column id_col) and one numeric column per array; orient = "genes_by_arrays" (first column = gene) or "arrays_by_genes" (first column = array). transform: "none" (the published
# log scale) or "log2". The conditions file is required: every array must be found in it exactly once (no unmatched array, no duplicated array name).
ho_bsub_expression <- function(file = NULL, sep = NULL, id_col = NULL, orient = NULL, transform = NULL, conditions_file = NULL, conditions_cols = NULL, quote = NULL, comment = "", conditions_sep = NULL, header = TRUE) {
  for (a in c("file", "sep", "id_col", "orient", "transform", "quote", "conditions_file")) .need(get(a), a); .need(conditions_cols, "conditions_cols (array, condition)"); if (is.null(conditions_sep)) conditions_sep <- sep
  d <- ho_read_table(file, sep, quote, comment, "expression", header, text_cols = id_col); if (!id_col %in% names(d)) stop("id column '", id_col, "' not in the expression file; found: ", paste(utils::head(names(d), 10), collapse = ", "), call. = FALSE)
  ids <- as.character(d[[id_col]]); M <- as.matrix(d[, names(d) != id_col, drop = FALSE]); if (!is.numeric(M)) stop("the expression columns are not all numeric", call. = FALSE)
  X <- if (orient == "genes_by_arrays") { rownames(M) <- ids; M } else if (orient == "arrays_by_genes") { rownames(M) <- ids; t(M) } else stop("orient must be 'genes_by_arrays' or 'arrays_by_genes'", call. = FALSE)
  if (anyDuplicated(colnames(X))) stop("duplicated array names in the expression file: ", paste(utils::head(unique(colnames(X)[duplicated(colnames(X))]), 10), collapse = ", "), call. = FALSE)
  if (anyDuplicated(rownames(X))) stop("duplicated gene identifiers in the expression file: ", paste(utils::head(unique(rownames(X)[duplicated(rownames(X))]), 10), collapse = ", "), call. = FALSE)
  if (transform == "log2") X <- log2(X) else if (transform != "none") stop("transform must be 'none' or 'log2'"); if (anyNA(X) || any(!is.finite(X))) stop("missing or non-finite expression values; decide their handling before release", call. = FALSE)
  cf <- ho_read_table(conditions_file, conditions_sep, quote, comment, "conditions", header, as_character = TRUE); miss <- setdiff(unname(conditions_cols), names(cf)); if (length(miss)) stop("columns not in the conditions file: ", paste(miss, collapse = ", "), "; found: ", paste(names(cf), collapse = ", "), call. = FALSE)
  an <- trimws(cf[[conditions_cols[["array"]]]]); if (anyDuplicated(an)) stop("duplicated array names in the conditions file: ", paste(utils::head(unique(an[duplicated(an)]), 10), collapse = ", "), call. = FALSE)
  um <- setdiff(colnames(X), an); if (length(um)) stop(length(um), " array(s) of the expression file are not in the conditions file: ", paste(utils::head(um, 10), collapse = ", "), call. = FALSE)
  cond <- trimws(cf[[conditions_cols[["condition"]]]])[match(colnames(X), an)]; if (anyNA(cond) || any(!nzchar(cond))) stop("an array has an empty condition in the conditions file", call. = FALSE)
  dd <- ho_drop_constant(X); list(X = dd$X, profiles = data.frame(id = colnames(X), group = cond, condition = cond), dropped = dd$dropped, hashes = ho_files_hash(c(file, conditions_file)),
       notes = "Half-samples by condition (whole conditions).") }

# B. subtilis: the names-only step (ho_bsub_names.R) wrote the measured genes and the number of arrays; scoring must agree with it (constant genes are removed by the same rule in both)
ho_bsub_names_check <- function(H, dir = "results/heldout/bsub_names", config_sha) {
  f <- file.path(dir, c("genes.txt", "genes_all.txt", "meta.csv")); if (!all(file.exists(f))) stop("REFUSED: the names-only step has not been run (", dir, ")", call. = FALSE)
  m <- utils::read.csv(f[3]); g <- readLines(f[1], warn = FALSE); ga <- readLines(f[2], warn = FALSE)
  if (!identical(as.character(m$config_sha256), config_sha)) stop("REFUSED: the names-only files were made with another config", call. = FALSE)
  if (ncol(H$X) != m$n_arrays) stop("REFUSED: number of profiles (", ncol(H$X), ") differs from the names-only step (", m$n_arrays, ")", call. = FALSE)
  if (!identical(rownames(H$X), g)) stop("REFUSED: the measured genes differ from the names-only step (", length(rownames(H$X)), " against ", length(g), " genes)", call. = FALSE)
  if (!setequal(c(rownames(H$X), H$dropped_constant_genes), ga)) stop("REFUSED: genes including the constant ones differ from the names-only step", call. = FALSE)
  invisible(TRUE) }

## ---- generic ---------------------------------------------------------------------------------------------------------------------------------------------
ho_truth_raw <- function(org, ...) switch(org, mtb = ho_mtb_raw(...), paer = ho_paer_raw(...), athal = ho_athal_raw(...), bsub = ho_bsub_raw(...), stop("unknown organism: ", org))
ho_expression <- function(org, ...) switch(org, mtb = ho_mtb_expression(...), paer = ho_paer_expression(...), athal = ho_athal_expression(...), bsub = ho_bsub_expression(...), stop("unknown organism: ", org))
# Truth alone (no expression): the structure on the truth's own gene identifiers, for counts and clusters
ho_truth_only <- function(raw, genes = raw$universe) {
  if (is.null(genes)) stop("no gene universe for the truth-only structure; give one"); genes <- unique(genes)
  truths <- lapply(names(raw$truths), function(k) ho_truth(k, raw$truths[[k]], genes, operon = raw$operon)); names(truths) <- names(raw$truths); truths }
# Restrict the truth to the measured genes of the expression matrix and build the common structure
ho_assemble <- function(org, expr, raw) {
  genes <- rownames(expr$X); main_truths <- raw$truthsets[[1]]$truths   # the 20% limit stops the main truth only; variants print a warning
  for (k in names(raw$truths)) { m <- ho_match_check(raw$truths[[k]], genes, paste0(org, " truth '", k, "'"), stop_on = k %in% main_truths); for (l in m$text) message(l) }
  truths <- lapply(names(raw$truths), function(k) ho_truth(k, raw$truths[[k]], genes, operon = raw$operon)); names(truths) <- names(raw$truths)
  H <- ho_common(org, expr$X, expr$profiles, truths, raw$truthsets, hashes = rbind(cbind(raw$hashes, part = "truth"), cbind(expr$hashes, part = "expression")), notes = c(raw$notes, expr$notes), inclusion_flags = raw$flags)
  H$dropped_constant_genes <- expr$dropped; H }
ho_load <- function(org, expr_args = list(), raw_args = list()) {
  if (org %in% HO_ORGS) ho_require_frozen_state(org)
  expr <- do.call(ho_expression, c(list(org), expr_args)); raw <- do.call(ho_truth_raw, c(list(org), raw_args)); ho_assemble(org, expr, raw) }
# Averaging per condition (sensitivity analysis of plan section 4, item 2): profiles of one condition replaced by their mean
ho_average_conditions <- function(H) { cond <- H$profiles$condition; if (is.null(cond) || anyNA(cond)) stop("no condition record for ", H$org, ": averaging per condition is not available")
  u <- unique(cond); X <- vapply(u, function(c) rowMeans(H$X[, cond == c, drop = FALSE]), numeric(nrow(H$X))); rownames(X) <- H$genes
  H$X <- X; H$profiles <- data.frame(id = u, group = H$profiles$group[match(u, cond)], condition = u); H }
