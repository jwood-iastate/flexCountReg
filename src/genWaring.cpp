#include <Rcpp.h>
#include <algorithm>
#include <cmath>

using Rcpp::NumericVector;

// Stirling correction lgamma(x) - [(x - 0.5) log(x) - x + 0.5 log(2 pi)],
// for x >= 15 (truncation error below 1e-15)
static double stirling_corr(double x) {
  const double z = 1.0 / x;
  const double z2 = z * z;
  return z * (1.0 / 12.0 - z2 * (1.0 / 360.0 - z2 * (1.0 / 1260.0 -
    z2 * (1.0 / 1680.0 - z2 / 1188.0))));
}

// lgamma(r + p) + lgamma(r + q) - lgamma(r) - lgamma(r + p + q) for r > 0
// and p, q >= 0. The four lgamma values can each be far larger than the
// result (about 1e20 * log(1e20) when an argument is 1e20), so their direct
// sum loses every digit. Here r is first shifted to at least 15 with
// lgamma(x) = lgamma(x + 1) - log(x), and in Stirling's formula for the
// shifted terms the large parts cancel algebraically, which leaves log1p()
// terms of the size of the result.
static double lgamma_cross_diff(double r, double p, double q) {
  double out = 0.0;
  while (r < 15.0) {
    out -= std::log1p((p / r) * (q / (r + p + q)));
    r += 1.0;
  }
  out += (r - 0.5) * std::log1p((p / r) * (q / (r + p + q))) -
    p * std::log1p(q / (r + p)) - q * std::log1p(p / (r + q));
  out += (stirling_corr(r + p) - stirling_corr(r)) +
    (stirling_corr(r + q) - stirling_corr(r + p + q));
  return out;
}

// PMF of the generalized Waring distribution
// [[Rcpp::export]]
NumericVector genWaring_cpp(NumericVector x, NumericVector mean, NumericVector k, NumericVector p, bool log_prob = false) {
  int nx = x.size();
  int nmean = mean.size();
  int nk = k.size();
  int np = p.size();
  
  if (nmean != 1 && nmean != nx) {
    Rcpp::stop("mean must be of length 1 or the same length as x");
  }
  if (nk != 1 && nk != nx) {
    Rcpp::stop("k must be of length 1 or the same length as x");
  }
  if (np != 1 && np != nx) {
    Rcpp::stop("p must be of length 1 or the same length as x");
  }
  
  NumericVector result(nx);
  
  for (int i = 0; i < nx; ++i) {
    double current_mean = (nmean == 1) ? mean[0] : mean[i];
    double current_k = (nk == 1) ? k[0] : k[i];
    double current_p = (np == 1) ? p[0] : p[i];
    
    // Update conditions to account for invalid parameters
    // or likelihood
    if (!R_finite(current_mean) || current_mean <= 0) {
      Rcpp::stop("mu must be finite and greater than 0");
    }
    
    if (!R_finite(current_k) || current_k <= 0) {
      Rcpp::stop("k must be finite and greater than 0");
    }
    
    if (!R_finite(current_p) || current_p <= 1) {
      Rcpp::stop("rho must be finite and greater than 1");
    }
    
    if (Rcpp::NumericVector::is_na(x[i])) {
      result[i] = NA_REAL;
      continue;
    }
    if (!R_finite(x[i]) || x[i] < 0 || x[i] != std::floor(x[i])) {
      result[i] = log_prob ? R_NegInf : 0.0;
      continue;
    }
    
    // Compute alpha on the log scale to avoid intermediate overflow/underflow.
    const double log_a =
      std::log(current_mean) +
      std::log(current_p - 1.0) -
      std::log(current_k);
    
    const double a = std::exp(log_a);
    
    if (!R_finite(a) || a <= 0.0) {
      Rcpp::stop(
        "Derived alpha is not finite and positive due to numerical "
        "overflow or underflow"
      );
    }
    
    // The PMF is symmetric in a and k. With lo <= hi the smaller and larger
    // of the two, it is grouped so that no term is a small difference of
    // large ones, whatever the size of a, k and rho:
    //   P(0) = G(r + a) G(r + k) / [G(r) G(r + a + k)], with r = rho, and
    //   P(y) / P(0) = (hi)_y / (a + k + rho)_y * (lo)_y / y!
    // where (lo)_y / y! = 1 / [y B(lo, y)] for y > 0.
    const double lo = std::min(a, current_k);
    const double hi = std::max(a, current_k);
    const double y = x[i];

    double lp = lgamma_cross_diff(current_p, hi, lo);
    if (y > 0.0) {
      lp += lgamma_cross_diff(hi, y, lo + current_p) -
        R::lbeta(lo, y) - std::log(y);
    }
    result[i] = log_prob ? lp : std::exp(lp);
  }
  
  return result;
}
