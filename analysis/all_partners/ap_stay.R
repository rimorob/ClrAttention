#!/usr/bin/env Rscript
# Exploratory diagnostic asked for by the PI after the partner-limit scores (26 Dec 2026): does the 50% stay probability make the ribosome sensitive to the tail?
# Local width, symmetrised-log; top 50 or every gene. Stay probability s crossed with expected moves m = (1 - s) t, so laziness is separated from walk length.
# Spent yeast truths only; not for choosing a setting.   Rscript analysis/all_partners/ap_stay.R --ds yeast|kemmeren --threads 8 --out results/all_partners/stay
src <- readLines("analysis/signed_z/sz_run.R"); cut <- grep("^## ---- continuity arms", src); stopifnot(length(cut) == 1L)
eval(parse(text = src[seq_len(cut - 1L)])); stopifnot(O$out == "results/all_partners/stay", ds %in% c("yeast", "kemmeren"))
rm(C); S <- stouffer(sz_normal_z(M)); rm(M); invisible(gc(verbose = FALSE))
rg <- if (ds == "kemmeren") grep("cytoplasmic ribosomal", group_names) else match(c("CPX-1601", "CPX-1599"), group_names); stopifnot(length(rg) == 2L, !anyNA(rg))
drop <- pos_rows[apply(Mp, 1, function(r) any(r %in% rg))[sig_of_pos]]; kp <- setdiff(seq_along(pl$label), drop); rib <- sort(unique(unlist(grp[rg])))
GR <- expand.grid(stay = c(0, 0.25, 0.5, 0.75), moves = c(3, 4.5, 9)); GR$t <- GR$moves / (1 - GR$stay); GR <- GR[abs(GR$t - round(GR$t)) < 1e-9, ]
res <- list()
for (part in c("top50", "all")) {
  A <- gl_operator_A(S, HCE$keff, if (part == "top50") HCE$cap else G - 1L)
  for (s in unique(GR$stay)) { P <- (1 - s) * A; diag(P) <- diag(P) + s; ts <- as.integer(round(GR$t[GR$stay == s]))
    gl_walk(P, ts, function(t, Pt) { v <- symlog_vec(Pt); v[!is.finite(v)] <- 0; p <- pt(v); x <- v[pl$pidx]
      res[[length(res) + 1L]] <<- data.frame(dataset = ds, partners = part, stay = s, t = t, moves = (1 - s) * t, tf_gene = p[1], comembership = p[2],
        comembership_no_ribosome = pa_ratio(x[kp], pl$label[kp]), ribosome_mass_outside = 1 - mean(rowSums(Pt[rib, rib])))
      print(res[[length(res)]], row.names = FALSE); gl_wcsv(do.call(rbind, res), file.path(O$out, sprintf("stay_%s.csv", ds))) }) } }
