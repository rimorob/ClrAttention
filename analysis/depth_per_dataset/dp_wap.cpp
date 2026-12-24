#include <Rcpp.h>
using namespace Rcpp;
// Weighted average precision over the weighted positive rate (wap of analysis/direct_edge_defect/lib.R) for every column of O.
// O: each column is one score's pair order, largest first, 1-based; negative = last pair of its tie block. y: 0/1 labels; w: pair weights.
// [[Rcpp::export]]
NumericVector dp_wap(const IntegerMatrix& O, const IntegerVector& y, const NumericVector& w) {
  const int n = O.nrow(), m = O.ncol();
  double sw = 0, swy = 0;
  for (int i = 0; i < n; ++i) { sw += w[i]; swy += w[i] * y[i]; }
  NumericVector out(m);
  for (int k = 0; k < m; ++k) {
    const int* o = &O(0, k);
    double cw = 0, cp = 0, prev = 0, ap = 0;
    for (int i = 0; i < n; ++i) {
      const int r = o[i]; const int j = (r < 0 ? -r : r) - 1;
      cw += w[j]; if (y[j]) cp += w[j];
      if (r < 0 && cw > 0) { ap += (cp - prev) * cp / cw; prev = cp; }
    }
    out[k] = (ap / swy) / (swy / sw);
  }
  return out;
}
