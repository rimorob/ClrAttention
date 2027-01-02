# TEMPLATE for docs/plans/heldout_bsub_config.R (that file is NOT created here). Copy it there, replace every NA / NULL with the value that the released B. subtilis files require, and commit it.
# The counts script (ho_bsub_counts.R) and the scoring script (ho_score.R) both read this one file; its sha256 is recorded by the counts script and scoring requires the same hash.
# Every entry below is a format detail that the plan and the repository notes do not state. Nothing here has been checked against a real file.
list(
  raw_args = list(
    regulation_file = NA,                                   # path of the SubtiWiki regulation table, one row per regulator-to-gene link (rows of one link may repeat)
    cols = c(regulator = NA, target = NA, type = NA, source = NA),   # column names: regulator, regulated gene, regulator type, cited sources (source = NA if the table has none: the Nicolas share is then "NOT DECIDED")
    sep = NA,                                               # field separator, e.g. "\t" or ","
    quote = NA,                                             # quoting characters, "" for none, "\"" for double quotes; always explicit
    comment = "",                                           # comment character, "" for none
    tf_types = NA,                                          # values of the type column that mean transcription factor
    sigma_types = NA,                                       # ... sigma factor
    rna_types = NA,                                         # ... regulatory RNA
    source_sep = NA,                                        # separator inside the sources field (needed when cols["source"] is given)
    nicolas_ids = NA,                                       # identifiers that the sources field uses for the Nicolas et al. 2012 study (all spellings)
    operon_file = NULL,                                     # optional operon table (gene, operon); NULL for none
    operon_cols = NULL,                                     # c(gene = NA, operon = NA)
    operon_sep = "\t"),
  expr_args = list(
    file = NA,                                              # expression table of the Nicolas et al. arrays
    sep = NA, quote = NA, comment = "",
    id_col = NA,                                            # column with the gene identifier (or the array name if orient = "arrays_by_genes")
    orient = NA,                                            # "genes_by_arrays" or "arrays_by_genes"
    transform = NA,                                         # "none" (already on the log scale) or "log2"
    conditions_file = NA,                                   # required: one row per array
    conditions_cols = c(array = NA, condition = NA),
    conditions_sep = NULL))                                 # NULL = same as sep
# (the measured genes and the number of arrays are written by analysis/heldout/ho_bsub_names.R from the expression table; no entry here)
