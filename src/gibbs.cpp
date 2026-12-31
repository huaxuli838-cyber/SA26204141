#include <Rcpp.h>

// [[Rcpp::export]]
Rcpp::NumericMatrix gibbs_cpp(int steps, int n, double a, double b,
                             double y0) {
  if (steps < 1 || n < 0 || !R_FINITE(a+b) || a <= 0 || b <= 0 || !(y0 >= 0 && y0 <= 1))
    Rcpp::stop("Invalid Gibbs arguments");
  Rcpp::NumericMatrix chain(steps, 2);
  double y = y0;
  for (int t = 0; t < steps; ++t) {
    const double x = R::rbinom(n, y);
    y = R::rbeta(x + a, n - x + b);
    chain(t, 0) = x;
    chain(t, 1) = y;
  }
  return chain;
}
