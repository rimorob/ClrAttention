# Shared helpers of docs/plans/depth_per_dataset_plan.md (with its amendments). EXPLORATORY; spent truths only. Source from the repo root.
# Operators, walk, read-outs and truths are the existing code: the two co-primary arms of analysis/signed_z/sz_run.R (signed Stouffer score).
# No B. subtilis or Arabidopsis file is read by anything here.
suppressPackageStartupMessages({ source("analysis/pareto/pa_lib.R"); source("analysis/human_truths.R"); source("analysis/signed_z/sz_lib.R") })
DP <- list(out = "results/depth_per_dataset", depths = c(1L, 2L, 3L, 4L, 6L, 9L, 12L, 18L, 24L, 32L, 48L, 64L, 96L, 128L), ops = c("unit", "local"),
           arm = c(unit = "unit_signed", local = "local_symlog_signed"), ds = c("yeast", "kemmeren", "m3d", "ecomac", "k562", "hepg2"),
           organism = c(yeast = "fungus", kemmeren = "fungus", m3d = "bacterium", ecomac = "bacterium", k562 = "human", hepg2 = "human"),
           nsplit = 8L, seed = 20261223L, perms = 5L)
stouffer <- function(Z) { S <- (Z + t(Z)) * (1 / sqrt(2)); diag(S) <- 0; S }

# lazy operator of one co-primary arm from the signed Stouffer score S (unit_arm / local_arm of sz_run.R)
dp_P <- function(op, S) {
  if (op == "unit") return(gt_make_P(gt_topmat(S), 1))
  G <- nrow(S); A <- gl_operator_A(S, HCE$keff, HCE$cap); Matrix::Diagonal(G, 1 - GL$alpha) + GL$alpha * Matrix::Matrix(A, sparse = TRUE)
}
# packed pair scores of one P^t: unit = row z of log P^t; local = symmetrised-log read-out (symlog_vec of sz_run.R, unchanged)
dp_read <- function(op, Pt, U) {
  if (op == "unit") { Z <- gl_zmat(Pt); v <- pd_vecs_no(Z, U) } else {
    L <- log(Pt); L[!is.finite(L)] <- NA_real_; diag(L) <- NA_real_; fin <- !is.na(L)
    A1 <- L; A1[!fin] <- 0; nn <- fin + t(fin); a <- (A1 + t(A1)) / nn; a[nn == 0] <- NA_real_; mn <- min(a, na.rm = TRUE); a[is.na(a)] <- mn - 1; rm(A1, nn, fin, L)
    Zs <- gl_zmat(exp(a)); Sx <- (Zs + t(Zs)) / sqrt(2); diag(Sx) <- 0; v <- Sx[U$ut]; rm(Zs, a, Sx) }
  v[!is.finite(v)] <- 0; v
}
pd_vecs_no <- function(Z, U) (Z[U$ut] + Z[U$utT]) / sqrt(2)   # = pd_vecs(Z, U)$no

# truths of one dataset: the truth block of analysis/signed_z/sz_run.R, unchanged, as a function
dp_truth <- function(ds, D) {
  human <- ds %in% c("k562", "hepg2"); ecoli <- ds %in% c("m3d", "ecomac"); none <- stats::setNames(character(0), character(0))
  G <- D$G; U <- D$U; genes <- D$genes; say <- function(...) invisible(NULL)
  if (ecoli) {
    u <- D$edge$SC; pl <- D$pooled$SC
    rs <- pa_restrict(u, G); E <- list(i = u$i[rs], j = u$j[rs], label = u$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- u$tfs
    Ec <- sb_load_ecoli(ds); stopifnot(identical(Ec$genes, genes)); reg <- Ec$bench$SC$reg; grp <- reg$members; cp <- comembership_pairs(reg, Ec$bench$SC$operon, genes); rm(Ec)
  } else if (human) {
    TR <- pa_human_truths(ds, D, say); E <- TR$e; pl <- TR$pl; tfs <- TR$un$tfs
    reg <- dorothea_sets(genes, c("A", "B")); grp <- reg$members; cp <- comembership_pairs(reg, none, genes)
  } else {
    un <- v2e_universe("DREAM5_net4", genes); rs <- un$primary; E <- list(i = un$i[rs], j = un$j[rs], label = un$label[rs]); E$pidx <- pa_pidx(E$i, E$j); tfs <- un$tfs; pl <- D$pooled$complexes_main
    spec <- GT[[WLD[[ds]]$gt]]
    if (ds == "yeast") { dd <- "docs/complex_confirm_selections"; tc_hash_guard(file.path(dd, "yeast_complexes.sha256"), c("yeast_complexes_members.tsv", "yeast_complexes_excluded_pairs.tsv"))
      tr <- tc_read_truth(file.path(dd, "yeast_complexes_members.tsv"), file.path(dd, "yeast_complexes_excluded_pairs.tsv")); Tm0 <- tc_build_truths(tr, genes, "net4")$main
    } else { tc_hash_guard(file.path(spec$dir, spec$sha), c(spec$members, spec$excluded)); tr <- tc_read_truth(file.path(spec$dir, spec$members), file.path(spec$dir, spec$excluded)); Tm0 <- tc_build_truths(tr, genes, "plan")$main }
    grp <- Tm0$sets; cp <- Tm0; rm(Tm0, tr)
  }
  k1 <- pa_pidx(pmin(cp$i, cp$j), pmax(cp$i, cp$j)); mm <- match(pl$pidx, k1)
  stopifnot(length(k1) == length(pl$pidx), !anyNA(mm), all(as.integer(cp$label[mm]) == as.integer(pl$label)))
  isTF <- logical(G); isTF[tfs] <- TRUE; own <- ifelse(isTF[E$i], E$i, E$j); ownpos <- match(own, tfs); stopifnot(!anyNA(ownpos))
  n_reg_pos <- length(unique(ownpos[E$label == 1L]))
  pos_rows <- which(pl$label == 1L); rr <- vector("list", length(grp)); gg <- vector("list", length(grp))
  for (g in seq_along(grp)) { m <- sort(unique(grp[[g]])); if (length(m) < 2L) next; ix <- which(upper.tri(matrix(TRUE, length(m), length(m))), arr.ind = TRUE)
    key <- pa_pidx(m[ix[, 1]], m[ix[, 2]]); r <- match(key, pl$pidx); ok <- !is.na(r); rr[[g]] <- r[ok]; gg[[g]] <- rep.int(g, sum(ok)) }
  rr <- unlist(rr); gg <- unlist(gg); stopifnot(all(pl$label[rr] == 1L), all(pos_rows %in% rr)); o <- order(rr); rr <- rr[o]; gg <- gg[o]; rm(o)
  sigs <- vapply(split(gg, rr), function(z) paste(z, collapse = ","), ""); stopifnot(identical(as.integer(names(sigs)), pos_rows))
  usig <- unique(sigs); sig_of_pos <- match(sigs, usig); K <- length(grp); Kp <- max(lengths(strsplit(usig, ",", fixed = TRUE)))
  Mp <- matrix(K + 1L, length(usig), Kp); sl <- strsplit(usig, ",", fixed = TRUE); for (k in seq_along(sl)) { v <- as.integer(sl[[k]]); Mp[k, seq_along(v)] <- v }
  genes_in <- sort(unique(unlist(grp))); gl_l <- lapply(genes_in, function(a) integer(0)); gi_pos <- integer(G); gi_pos[genes_in] <- seq_along(genes_in)
  for (g in seq_along(grp)) for (a in unique(grp[[g]])) gl_l[[gi_pos[a]]] <- c(gl_l[[gi_pos[a]]], g)
  Kg <- max(lengths(gl_l)); Mg <- matrix(K + 1L, length(genes_in), Kg); for (k in seq_along(gl_l)) Mg[k, seq_along(gl_l[[k]])] <- gl_l[[k]]
  stopifnot(all(pl$i %in% genes_in), all(pl$j %in% genes_in))
  list(E = E, pl = pl, tf = list(label = as.integer(E$label), i = as.integer(E$i), j = as.integer(E$j), ownpos = ownpos, n_tf = length(tfs), n_reg_pos = n_reg_pos, names = genes[tfs]),
       co = list(label = as.integer(pl$label), i = as.integer(pl$i), j = as.integer(pl$j), pos_rows = pos_rows, sig_of_pos = sig_of_pos, Mp = Mp, genes_in = genes_in, Mg = Mg, K = K, names = names(grp)))
}
