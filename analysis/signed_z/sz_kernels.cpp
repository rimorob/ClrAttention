// Kernel sums for the signed-z / empirical-z plan (docs/plans/signed_z_and_ecdf_plan.md). Column i of every input holds gene i's mutual-information row.
// Normal distribution function by linear interpolation on a 1/512 grid over [-8.3, 8.3]; terms further out count as 0 or 1 (plan amendment 1, point 7).
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include <omp.h>
using namespace Rcpp;

namespace {
const double LIM = 8.3;
const double STEP = 1.0 / 512.0;
struct Tables {
  std::vector<double> cdf, pdf;
  Tables() {
    const int n = static_cast<int>(2 * LIM / STEP) + 3;
    cdf.resize(n); pdf.resize(n);
    for (int k = 0; k < n; ++k) {
      const double u = -LIM + k * STEP;
      cdf[k] = 0.5 * std::erfc(-u / std::sqrt(2.0));
      pdf[k] = std::exp(-0.5 * u * u) / std::sqrt(2.0 * M_PI);
    }
  }
  static double interp(const std::vector<double>& t, double u) {
    const double x = (u + LIM) / STEP;
    const int k = static_cast<int>(x);
    return t[k] + (x - k) * (t[k + 1] - t[k]);
  }
};
// gene i's values without the diagonal entry, cube-rooted, sorted; ord[r] = original column of rank r
void load_sorted(const double* col, int G, int i, std::vector<double>& y, std::vector<int>& ord) {
  std::vector<double> v(G);
  int m = 0;
  for (int j = 0; j < G; ++j) if (j != i) { ord[m] = j; v[j] = std::cbrt(col[j]); ++m; }
  std::sort(ord.begin(), ord.end(), [&v](int a, int b) { return v[a] < v[b]; });
  for (int r = 0; r < m; ++r) y[r] = v[ord[r]];
}
}

// Smoothed empirical z: upper-tail mass p_ij = (1/n) sum_k Phi((y_ik - y_ij)/h_i), own kernel included. Returns p (G x G, column i = row i, diagonal 0.5).
// [[Rcpp::export]]
NumericMatrix sz_smooth_p(NumericMatrix M, NumericVector h, int threads) {
  const int G = M.ncol();
  NumericMatrix P(G, G);
  const Tables T;
  const double* in = M.begin();
  double* out = P.begin();
  const double* hh = h.begin();
#pragma omp parallel num_threads(threads)
  {
    const int n = G - 1;
    std::vector<double> y(n);
    std::vector<int> ord(n);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < G; ++i) {
      load_sorted(in + static_cast<size_t>(i) * G, G, i, y, ord);
      const double hi = hh[i], w = LIM * hi, inv = 1.0 / hi;
      double* res = out + static_cast<size_t>(i) * G;
      int lo = 0, up = 0;   // y[lo..up) is inside the window
      for (int r = 0; r < n; ++r) {
        const double q = y[r];
        while (lo < n && y[lo] < q - w) ++lo;
        while (up < n && y[up] <= q + w) ++up;
        double s = static_cast<double>(n - up);
        for (int k = lo; k < up; ++k) s += Tables::interp(T.cdf, std::max(-LIM, std::min(LIM, (y[k] - q) * inv)));
        res[ord[r]] = s / n;
      }
      res[i] = 0.5;
    }
  }
  return P;
}

// Leave-one-out adaptive smoothed z (Abramson): pilot density with h_i, lambda_k = (f_k/g)^(-1/2), p_ij = (1/(n-1)) sum_{k != j} Phi((y_ik - y_ij)/(h_i lambda_k)).
// Returns z directly (the smaller tail is carried in log space). G x G, column i = row i, diagonal 0.
// [[Rcpp::export]]
NumericMatrix sz_adaptive_z(NumericMatrix M, NumericVector h, int threads) {
  const int G = M.ncol();
  NumericMatrix Z(G, G);
  const Tables T;
  const double* in = M.begin();
  double* out = Z.begin();
  const double* hh = h.begin();
#pragma omp parallel num_threads(threads)
  {
    const int n = G - 1;
    std::vector<double> y(n), f(n), inv(n), term(n);
    std::vector<int> ord(n);
#pragma omp for schedule(dynamic, 4)
    for (int i = 0; i < G; ++i) {
      load_sorted(in + static_cast<size_t>(i) * G, G, i, y, ord);
      const double hi = hh[i], w = LIM * hi, ih = 1.0 / hi;
      double slog = 0.0;
      int lo = 0, up = 0;
      for (int r = 0; r < n; ++r) {
        const double q = y[r];
        while (lo < n && y[lo] < q - w) ++lo;
        while (up < n && y[up] <= q + w) ++up;
        double s = 0.0;
        for (int k = lo; k < up; ++k) s += Tables::interp(T.pdf, std::max(-LIM, std::min(LIM, (y[k] - q) * ih)));
        f[r] = s / (n * hi);
        slog += std::log(f[r]);
      }
      const double g = std::exp(slog / n);
      for (int k = 0; k < n; ++k) inv[k] = std::sqrt(f[k] / g) * ih;   // 1 / (h_i lambda_k)
      double* res = out + static_cast<size_t>(i) * G;
      for (int r = 0; r < n; ++r) {
        const double q = y[r];
        double s = 0.0;
        for (int k = 0; k < n; ++k) s += Tables::interp(T.cdf, std::max(-LIM, std::min(LIM, (y[k] - q) * inv[k])));
        s -= 0.5;   // own kernel removed: Phi(0)
        const bool upper = s <= 0.5 * (n - 1);          // which tail is the smaller one
        double tail = upper ? s : (n - 1) - s;
        double logp;
        if (tail >= 1e-4) {
          logp = std::log(tail / (n - 1));
        } else {
          double mx = -INFINITY;
          for (int k = 0; k < n; ++k) {
            if (k == r) { term[k] = -INFINITY; continue; }
            term[k] = R::pnorm5((y[k] - q) * inv[k], 0.0, 1.0, upper ? 1 : 0, 1);
            if (term[k] > mx) mx = term[k];
          }
          double acc = 0.0;
          for (int k = 0; k < n; ++k) if (k != r) acc += std::exp(term[k] - mx);
          logp = mx + std::log(acc) - std::log(static_cast<double>(n - 1));
        }
        // z = qnorm(1 - p): upper tail p -> qnorm(log p, lower = FALSE); lower tail 1 - p -> qnorm(log(1 - p), lower = TRUE)
        res[ord[r]] = R::qnorm5(logp, 0.0, 1.0, upper ? 0 : 1, 1);
      }
      res[i] = 0.0;
    }
  }
  return Z;
}

// Kernel-density CLR of the archived clr.m ('kde'): per row (zero diagonal included, n = G) a Gaussian kernel density on 1000 equally spaced points from the row
// minimum to maximum, normalised to sum 1; F_i(I_ij) = summed mass up to the first grid point at or above I_ij. Returns log F (column i = row i).
// [[Rcpp::export]]
NumericMatrix sz_clrm_logF(NumericMatrix M, NumericVector h, int threads) {
  const int G = M.ncol(), NG = 1000;
  NumericMatrix L(G, G);
  const double* in = M.begin();
  double* out = L.begin();
  const double* hh = h.begin();
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> grid(NG), p(NG), x(G);
#pragma omp for schedule(dynamic, 8)
    for (int i = 0; i < G; ++i) {
      const double* col = in + static_cast<size_t>(i) * G;
      std::copy(col, col + G, x.begin());
      std::sort(x.begin(), x.end());
      const double a = x[0], b = x[G - 1], hi = hh[i], inv = 1.0 / hi;
      for (int g = 0; g < NG; ++g) grid[g] = a + g * (b - a) / (NG - 1);
      grid[NG - 1] = b;
      double total = 0.0;
      for (int g = 0; g < NG; ++g) {
        // data further than 39 bandwidths add exactly zero in double precision
        const auto lo = std::lower_bound(x.begin(), x.end(), grid[g] - 39.0 * hi);
        const auto up = std::upper_bound(lo, x.end(), grid[g] + 39.0 * hi);
        double s = 0.0;
        for (auto it = lo; it != up; ++it) { const double u = (grid[g] - *it) * inv; s += std::exp(-0.5 * u * u); }
        p[g] = s; total += s;
      }
      double acc = 0.0;
      for (int g = 0; g < NG; ++g) { acc += p[g] / total; p[g] = acc; }
      double* res = out + static_cast<size_t>(i) * G;
      for (int j = 0; j < G; ++j) {
        int k = static_cast<int>(std::lower_bound(grid.begin(), grid.end(), col[j]) - grid.begin());
        if (k >= NG) k = NG - 1;
        res[j] = std::log(p[k]);
      }
    }
  }
  return L;
}
