// Compiled helpers of the held-out test (docs/plans/heldout_plan_DRAFT.md). Label- and score-agnostic arithmetic only.
//  * wap_cpp   : weighted average precision over the positive rate, the arithmetic of analysis/direct_edge_defect/lib.R wap() (tie blocks end together)
//  * ut_pack   : packed upper triangle (column-major, rows < column) of the sub-matrix S[gin, gin]
//  * co_labels / co_weights : co-membership pairs of the genes of the groups, in the same packed order, from group lists in compressed form
#include <Rcpp.h>
#include <algorithm>
#include <vector>
using namespace Rcpp;

// o: 1-based order (descending score); last: 1 where a tie block ends (in sorted order); y: 0/1 in the ORIGINAL order; w: weights in the ORIGINAL order
// [[Rcpp::export]]
double wap_cpp(IntegerVector o, RawVector last, RawVector y, NumericVector w) {
  const R_xlen_t n = o.size();
  double cw = 0, cp = 0, tpPrev = 0, sum = 0, sw = 0, swy = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    const R_xlen_t k = o[i] - 1;
    const double wi = w[k];
    cw += wi; sw += wi;
    if (y[k]) { cp += wi; swy += wi; }
    if (last[i]) {
      if (cw > 0) sum += (cp - tpPrev) * cp / cw;
      tpPrev = cp;
    }
  }
  if (!(swy > 0)) return NA_REAL;
  return (sum / swy) / (swy / sw);
}

// S: G x G numeric matrix; gin: 1-based gene indices (length m). Returns S[gin[a], gin[b]] for a < b, ordered by b then a.
// [[Rcpp::export]]
NumericVector ut_pack(NumericMatrix S, IntegerVector gin) {
  const R_xlen_t m = gin.size();
  NumericVector out((m * (m - 1)) / 2);
  R_xlen_t p = 0;
  for (R_xlen_t b = 1; b < m; ++b) {
    const double* col = &S(0, gin[b] - 1);
    for (R_xlen_t a = 0; a < b; ++a) out[p++] = col[gin[a] - 1];
  }
  return out;
}

// Group lists in compressed form: gene a (0-based position in gin) belongs to groups gmem[gstart[a] .. gstart[a+1]-1] (0-based group ids, ascending).
// [[Rcpp::export]]
RawVector co_labels(IntegerVector gstart, IntegerVector gmem) {
  const int m = gstart.size() - 1;
  RawVector out((static_cast<R_xlen_t>(m) * (m - 1)) / 2);
  R_xlen_t p = 0;
  for (int b = 1; b < m; ++b) {
    for (int a = 0; a < b; ++a) {
      int ia = gstart[a], ea = gstart[a + 1], ib = gstart[b], eb = gstart[b + 1];
      unsigned char pos = 0;
      while (ia < ea && ib < eb) { if (gmem[ia] == gmem[ib]) { pos = 1; break; } if (gmem[ia] < gmem[ib]) ++ia; else ++ib; }
      out[p++] = pos;
    }
  }
  return out;
}

// Weight of each pair under a resample with group counts cnt (0 = group not drawn): a positive pair takes the largest count among the groups
// it shares; any other pair takes the product of the largest counts of its two genes (analysis/signed_z/sz_boot.R w_co). mask (1 keep, 0 drop) multiplies.
// [[Rcpp::export]]
NumericVector co_weights(IntegerVector gstart, IntegerVector gmem, NumericVector cnt, RawVector mask) {
  const int m = gstart.size() - 1;
  std::vector<double> mx(m, 0.0);
  for (int a = 0; a < m; ++a) for (int k = gstart[a]; k < gstart[a + 1]; ++k) mx[a] = std::max(mx[a], cnt[gmem[k]]);
  NumericVector out((static_cast<R_xlen_t>(m) * (m - 1)) / 2);
  R_xlen_t p = 0;
  for (int b = 1; b < m; ++b) {
    for (int a = 0; a < b; ++a) {
      int ia = gstart[a], ea = gstart[a + 1], ib = gstart[b], eb = gstart[b + 1];
      bool pos = false; double best = 0;
      while (ia < ea && ib < eb) {
        if (gmem[ia] == gmem[ib]) { pos = true; best = std::max(best, cnt[gmem[ia]]); ++ia; ++ib; }
        else if (gmem[ia] < gmem[ib]) ++ia; else ++ib;
      }
      out[p] = mask[p] ? (pos ? best : mx[a] * mx[b]) : 0.0;
      ++p;
    }
  }
  return out;
}
