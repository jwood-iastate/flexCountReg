// Probability mass function of a Poisson-binomial count: the number of
// successes in independent Bernoulli trials with success probabilities p_i.
// Row i stands for w_i independent trials with probability p_i (integer
// frequency weights), so the result has sum(w) + 1 entries, P(Z = 0..sum(w)).
//
// The distribution is built one trial at a time by the recursion
//   f_new(k) = f(k) (1 - p) + f(k - 1) p,
// updated in place from the top down. The cost is O(N^2 / 2) for N trials.
// All terms are non-negative, so there is no cancellation.
//
// Inputs are validated in R: p in [0, 1], w non-negative whole numbers, both
// of the same length.
// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>

// [[Rcpp::export(name = ".fcr_poisbinom_pmf_cpp")]]
Rcpp::NumericVector fcr_poisbinom_pmf(Rcpp::NumericVector p,
                                      Rcpp::IntegerVector w) {
  const R_xlen_t n = p.size();
  R_xlen_t total = 0;
  for (R_xlen_t i = 0; i < n; ++i) total += w[i];
  Rcpp::NumericVector f(total + 1, 0.0);
  f[0] = 1.0;
  R_xlen_t top = 0;  // largest count with positive probability so far
  for (R_xlen_t i = 0; i < n; ++i) {
    const double pi = p[i];
    const double qi = 1.0 - pi;
    for (int r = 0; r < w[i]; ++r) {
      ++top;
      f[top] = f[top - 1] * pi;
      for (R_xlen_t k = top - 1; k > 0; --k) {
        f[k] = f[k] * qi + f[k - 1] * pi;
      }
      f[0] *= qi;
    }
    if ((i & 255) == 0) Rcpp::checkUserInterrupt();
  }
  return f;
}
