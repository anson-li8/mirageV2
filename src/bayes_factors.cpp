#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>

using namespace Rcpp;

// Helper to compute log integrand
inline double log_integrand(double aa, int x, int T, double N1, double N0,
                            double shape, double scale) {
  if (aa <= 0.0) return R_NegInf;
  double p = (aa * N1) / (aa * N1 + N0);
  if (p < 0.0) p = 0.0;
  if (p > 1.0) p = 1.0;
  double log_binom = R::dbinom(x, T, p, 1);
  double log_gamma = R::dgamma(aa, shape, scale, 1);
  return log_binom + log_gamma;
}

double compute_log_integral(int x, int T, double N1, double N0,
                            double shape, double scale) {
  double lower = (shape < 1.0) ? 1e-8 : 0.0;
  double upper = 100.0;  // Original mirage limit
  int n = 1000;  // Must be even

  // Coarse pass over [lower, upper] to find where the integrand peaks
  double h = (upper - lower) / n;
  std::vector<double> coarse(n + 1);
  double M = R_NegInf;
  int peak = 0;
  for (int i = 0; i <= n; ++i) {
    coarse[i] = log_integrand(lower + i * h, x, T, N1, N0, shape, scale);
    if (coarse[i] > M) {
      M = coarse[i];
      peak = i;
    }
  }
  if (M == R_NegInf) return R_NegInf;

  // Keep the part of the range where the integrand is within exp(-50) of its
  // peak, plus one coarse step on each side. With large counts the peak is
  // narrower than a coarse step, so integrating the full range would miss it.
  int lo = peak;
  int hi = peak;
  while (lo > 0 && coarse[lo - 1] > M - 50.0) --lo;
  while (hi < n && coarse[hi + 1] > M - 50.0) ++hi;
  double a = lower + std::max(lo - 1, 0) * h;
  double b = lower + std::min(hi + 1, n) * h;

  // Fine pass: composite Simpson's rule on [a, b], shifted by the largest
  // value for log-sum-exp stability
  h = (b - a) / n;
  std::vector<double> fine(n + 1);
  M = R_NegInf;
  for (int i = 0; i <= n; ++i) {
    fine[i] = log_integrand(a + i * h, x, T, N1, N0, shape, scale);
    if (fine[i] > M) M = fine[i];
  }

  double sum = 0.0;
  for (int i = 0; i <= n; ++i) {
    double val = std::exp(fine[i] - M);
    if (i == 0 || i == n) {
      sum += val;
    } else if (i % 2 == 1) {
      sum += 4.0 * val;
    } else {
      sum += 2.0 * val;
    }
  }
  double integral = (h / 3.0) * sum;

  if (integral <= 0.0) return R_NegInf;
  return M + std::log(integral);
}

// [[Rcpp::export]]
NumericVector calc_log_bf_var_cpp(IntegerVector var_case,
                                  IntegerVector var_contr,
                                  NumericVector gamma_vec,
                                  NumericVector sigma_vec,
                                  double N1,
                                  double N0) {
  int n = var_case.size();
  NumericVector log_bf(n);

  for (int i = 0; i < n; ++i) {
    int x = var_case[i];
    int T = x + var_contr[i];
    if (T == 0) {
      log_bf[i] = 0.0;
      continue;
    }

    double shape = gamma_vec[i] * sigma_vec[i];
    double scale = 1.0 / sigma_vec[i];

    double log_marg1 = compute_log_integral(x, T, N1, N0, shape, scale);
    double p0 = N1 / (N1 + N0);
    double log_marg0 = R::dbinom(x, T, p0, 1);

    log_bf[i] = log_marg1 - log_marg0;
  }
  return log_bf;
}
