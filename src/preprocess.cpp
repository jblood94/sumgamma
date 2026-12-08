// =============================================================================
// File: src/preprocess.cpp
// Description:
//   Zero-dependency C++ replacements for:
//     1. data.table parameter aggregation & sorting (aggregate_gamma_params_cpp)
//     2. statmod::gauss.quad Legendre quadrature nodes/weights (gauss_legendre_cpp)
//     3. collapse::fsum + sequence mixture CDF/PDF evaluation (psumgamma_mix_cpp)
// =============================================================================

#include <Rcpp.h>
#include <Rmath.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>

using namespace Rcpp;

// 1. Replaces data.table(alpha, tau)[, .(alpha = sum(alpha)), keyby = tau]
// [[Rcpp::export]]
List aggregate_gamma_params_cpp(NumericVector alpha_in, NumericVector tau_in,
                                double rel_tol = 1e-14) {
  const size_t n = alpha_in.size();
  if (n == 0) stop("alpha and tau must be non-empty.");
  
  std::vector<size_t> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
    return tau_in[a] < tau_in[b];
  });
  
  std::vector<double> alpha_out;
  std::vector<double> tau_out;
  alpha_out.reserve(n);
  tau_out.reserve(n);
  
  double cur_tau = tau_in[idx[0]];
  double cur_alpha = alpha_in[idx[0]];
  
  for (size_t i = 1; i < n; ++i) {
    double t = tau_in[idx[i]];
    double a = alpha_in[idx[i]];
    if (std::abs(t - cur_tau) <= rel_tol * cur_tau) {
      cur_alpha += a;
    } else {
      tau_out.push_back(cur_tau);
      alpha_out.push_back(cur_alpha);
      cur_tau = t;
      cur_alpha = a;
    }
  }
  tau_out.push_back(cur_tau);
  alpha_out.push_back(cur_alpha);
  
  return List::create(
    Named("alpha") = wrap(alpha_out),
    Named("tau")   = wrap(tau_out)
  );
}

// 2. Replaces statmod::gauss.quad(nn) mapped to [0, 1] (weights sum to 2)
// [[Rcpp::export]]
List gauss_legendre_cpp(int n) {
  NumericVector x(n);
  NumericVector w(n);
  const int m = (n + 1) / 2;
  
  for (int i = 0; i < m; ++i) {
    // Initial Chebyshev-type root approximation on (-1, 1)
    double z = std::cos(M_PI * (i + 0.75) / (n + 0.5));
    double pp = 0.0;
    for (int iter = 0; iter < 50; ++iter) {
      double p1 = 1.0;
      double p2 = 0.0;
      for (int j = 1; j <= n; ++j) {
        double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
      }
      pp = n * (z * p1 - p2) / (z * z - 1.0);
      double dz = p1 / pp;
      z -= dz;
      if (std::abs(dz) < 1e-15) break;
    }
    // Map nodes from [-1, 1] to [0, 1], keeping weights on [-1, 1] scale (sum = 2)
    x[i]         = 0.5 * (1.0 - z);
    x[n - 1 - i] = 0.5 * (1.0 + z);
    double weight = 2.0 / ((1.0 - z * z) * pp * pp);
    w[i]         = weight;
    w[n - 1 - i] = weight;
  }
  return List::create(Named("nodes") = x, Named("weights") = w);
}
