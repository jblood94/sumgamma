// =============================================================================
// File: src/mixture_fft.cpp
// Package: sumgamma
// Description:
//   1. 80-bit extended-precision (`long double`) Radix-2 FFT generator for
//      Moschopoulos (1985) infinite gamma-mixture weights (`compute_w_fft_ld`).
//   2. Fast, zero-allocation C++ evaluators for the truncated infinite mixture
//      CDF/Survival function (`psumgamma_mix_cpp`) and PDF (`dsumgamma_mix_cpp`).
// =============================================================================

#include <Rcpp.h>
#include <Rmath.h>
#include <vector>
#include <complex>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace Rcpp;

// -----------------------------------------------------------------------------
// fft_radix2_ld:
//   In-place iterative Cooley-Tukey Radix-2 FFT over 80-bit `long double`.
//   Uses a precomputed half-circle twiddle table `twiddles` (of size n / 2)
//   so that forward (invert = false) and inverse (invert = true) transforms
//   share the exact same trigonometric evaluations without recurrence drift.
// -----------------------------------------------------------------------------
static void fft_radix2_ld(std::vector<std::complex<long double>>& a,
                          const std::vector<std::complex<long double>>& twiddles,
                          bool invert) {
  const size_t n = a.size();
  
  // 1. Bit-reversal permutation
  for (size_t i = 1, j = 0; i < n; ++i) {
    size_t bit = n >> 1;
    for (; j & bit; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) std::swap(a[i], a[j]);
  }
  
  // 2. Butterfly stages using precomputed 80-bit twiddle table
  for (size_t len = 2; len <= n; len <<= 1) {
    const size_t half = len >> 1;
    const size_t step = n / len;
    
    for (size_t i = 0; i < n; i += len) {
      for (size_t j = 0, k = 0; j < half; ++j, k += step) {
        std::complex<long double> w = twiddles[k];
        if (invert) w = std::conj(w);
        
        std::complex<long double> u = a[i + j];
        std::complex<long double> v = a[i + j + half] * w;
        a[i + j] = u + v;
        a[i + j + half] = u - v;
      }
    }
  }
  
  // 3. Rescale by 1 / n for inverse transform
  if (invert) {
    const long double inv_n = 1.0L / static_cast<long double>(n);
    for (std::complex<long double>& x : a) {
      x *= inv_n;
    }
  }
}

// -----------------------------------------------------------------------------
// compute_w_fft_ld:
//   Computes the first M mixture weights w_k of the Moschopoulos gamma-sum
//   expansion via an 80-bit extended-precision FFT.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector compute_w_fft_ld(int M, NumericVector logv, NumericVector alpha,
                               NumericVector logtaun, double rel_tol = 1e-17) {
  const int N = alpha.size();
  
  // Round FFT length up to the next power of 2
  size_t n_fft = 1;
  while (n_fft < static_cast<size_t>(M)) n_fft <<= 1;
  
  const double* p_logv = REAL(logv);
  const double* p_alpha = REAL(alpha);
  const double* p_logtaun = REAL(logtaun);
  
  std::vector<std::complex<long double>> buf(n_fft, std::complex<long double>(0.0L, 0.0L));
  long double g0 = 0.0L;
  
  std::vector<long double> v(N);
  std::vector<long double> current_val(N);
  
  for (int i = 0; i < N; ++i) {
    long double a_i = static_cast<long double>(p_alpha[i]);
    g0 += a_i * static_cast<long double>(p_logtaun[i]);
    v[i] = std::exp(static_cast<long double>(p_logv[i]));
    current_val[i] = a_i * v[i];
  }
  buf[0] = std::complex<long double>(g0, 0.0L);
  
  // Active-set shrinking: since tau is sorted ascending,
  // v[i] = 1 - tau[i]/tau0 is sorted descending (v[N-1] = 0).
  int active_N = N;
  while (active_N > 0 && current_val[active_N - 1] <= 0.0L) {
    --active_N;
  }
  
  for (size_t k = 1; k < n_fft && active_N > 0; ++k) {
    long double s_k = 0.0L;
    for (int i = 0; i < active_N; ++i) {
      s_k += current_val[i];
      current_val[i] *= v[i];
      if (current_val[i] < 1e-300L) current_val[i] = 0.0L;
    }
    buf[k] = std::complex<long double>(s_k / static_cast<long double>(k), 0.0L);
    
    // Shrink active_N from the right as faster-decaying components hit 0
    while (active_N > 0 && current_val[active_N - 1] <= 0.0L) {
      --active_N;
    }
  }
  
  // Precompute 80-bit twiddle factors exp(-2*pi*i*j / n_fft) for j = 0 .. n_fft/2 - 1
  const size_t half_fft = n_fft >> 1;
  std::vector<std::complex<long double>> twiddles(half_fft);
  const long double pi_ld = std::acos(-1.0L);
  const long double ang = -2.0L * pi_ld / static_cast<long double>(n_fft);
  const long double s_half = std::sin(0.5L * ang);
  const std::complex<long double> w_step(-2.0L * s_half * s_half, std::sin(ang));
  
  std::complex<long double> w_cur(1.0L, 0.0L);
  for (size_t j = 0; j < half_fft; ++j) {
    if ((j & 255) == 0 && j > 0) {
      long double theta = ang * static_cast<long double>(j);
      w_cur = std::complex<long double>(std::cos(theta), std::sin(theta));
    }
    twiddles[j] = w_cur;
    w_cur += w_cur * w_step;
  }
  
  // Forward 80-bit FFT: G = FFT(g)
  fft_radix2_ld(buf, twiddles, false);
  
  // Subtract max_real before exponentiating to prevent overflow/underflow
  long double max_real = buf[0].real();
  for (size_t k = 1; k < n_fft; ++k) {
    if (buf[k].real() > max_real) max_real = buf[k].real();
  }
  
  for (size_t k = 0; k < n_fft; ++k) {
    long double mag = std::exp(buf[k].real() - max_real);
    long double phase = buf[k].imag();
    buf[k] = std::complex<long double>(mag * std::cos(phase), mag * std::sin(phase));
  }
  
  // Inverse 80-bit FFT: w = Re(IFFT(exp(G)))
  fft_radix2_ld(buf, twiddles, true);
  
  // Locate mode k_peak and peak weight w_max
  size_t k_peak = 0;
  long double w_max = 0.0L;
  for (int k = 0; k < M; ++k) {
    if (buf[k].real() > w_max) {
      w_max = buf[k].real();
      k_peak = static_cast<size_t>(k);
    }
  }
  
  // Zero out weights below rel_tol * w_max and clip right tail once it hits floor
  const long double eps_ld = std::numeric_limits<long double>::epsilon();
  const long double eff_tol = std::max(static_cast<long double>(rel_tol), 100.0L * eps_ld);
  const long double thresh = eff_tol * w_max;
  long double sum_w = 0.0L;
  bool tail_cut = false;
  
  for (int k = 0; k < M; ++k) {
    long double wk = buf[k].real();
    if (static_cast<size_t>(k) > k_peak && wk < thresh) {
      tail_cut = true;
    }
    if (tail_cut || wk < thresh) {
      buf[k] = std::complex<long double>(0.0L, 0.0L);
    } else {
      sum_w += wk;
    }
  }
  
  NumericVector out(M);
  double* p_out = REAL(out);
  const long double inv_sum_w = 1.0L / sum_w;
  for (int k = 0; k < M; ++k) {
    p_out[k] = static_cast<double>(buf[k].real() * inv_sum_w);
  }
  
  return out;
}

// -----------------------------------------------------------------------------
// psumgamma_mix_cpp:
//   Evaluates the truncated infinite Gamma mixture CDF (lower_tail = true) or
//   Survival function (lower_tail = false) across vector `x_in` using the
//   exact incomplete-gamma recurrence relation.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector psumgamma_mix_cpp(NumericVector x_in, NumericVector w_in,
                                NumericVector cw_lower, NumericVector cw_upper,
                                double sumalpha, int i0, double tau0,
                                bool lower_tail = true, bool log_p = false) {
  const int n_x = x_in.size();
  const int k_w = w_in.size();
  const double* p_w = REAL(w_in);
  const double* p_cwl = REAL(cw_lower);
  const double* p_cwu = REAL(cw_upper);
  const double scale0 = 1.0 / tau0;
  const int lt_flag = lower_tail ? 1 : 0;
  
  NumericVector out(n_x);
  for (int idx = 0; idx < n_x; ++idx) {
    double xi = x_in[idx];
    if (R_IsNA(xi) || R_IsNaN(xi)) {
      out[idx] = NA_REAL;
      continue;
    }
    if (xi <= 0.0) {
      double pv = lower_tail ? 0.0 : 1.0;
      out[idx] = log_p ? std::log(pv) : pv;
      continue;
    }
    if (!R_finite(xi)) {
      double pv = lower_tail ? 1.0 : 0.0;
      out[idx] = log_p ? std::log(pv) : pv;
      continue;
    }
    
    double lambda = xi * tau0;
    double a_min = R::qpois(1e-16, lambda, 1, 0);
    double a_max = R::qpois(1e-16, lambda, 0, 0);
    
    // Clamp in double BEFORE casting to int32_t to avoid signed overflow UB
    const double kw_d = static_cast<double>(k_w);
    const double i0_d = static_cast<double>(i0);
    
    double jm_d = std::floor(a_min - sumalpha) - 4.0 - i0_d;
    jm_d = std::min(kw_d, std::max(1.0, jm_d));
    int jm = static_cast<int>(jm_d);
    
    double jM_d = std::ceil(a_max - sumalpha) + 6.0 - i0_d;
    jM_d = std::max(jm_d, std::min(kw_d, jM_d));
    int jM = static_cast<int>(jM_d);
    
    double acc = lower_tail ? p_cwl[jm - 1] : p_cwu[jM];
    for (int j = jm - 1; j < jM; ++j) {
      double shape_j = sumalpha + static_cast<double>(i0 - 1 + j);
      acc += p_w[j] * R::pgamma(xi, shape_j, scale0, lt_flag, 0);
    }
    out[idx] = log_p ? std::log(std::max(1e-300, acc)) : acc;
  }
  return out;
}

// -----------------------------------------------------------------------------
// dsumgamma_mix_cpp:
//   Evaluates the exact truncated infinite Gamma mixture PDF (or log-PDF)
//   using 1 call to R::dgamma per x and the exact recurrence relation.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector dsumgamma_mix_cpp(NumericVector x_in, NumericVector w_in,
                                double sumalpha, int i0, double tau0,
                                bool log_d = false) {
  const int n_x = x_in.size();
  const int k_w = w_in.size();
  const double* p_w = REAL(w_in);
  const double scale0 = 1.0 / tau0;
  
  NumericVector out(n_x);
  for (int idx = 0; idx < n_x; ++idx) {
    double xi = x_in[idx];
    if (R_IsNA(xi) || R_IsNaN(xi)) {
      out[idx] = NA_REAL;
      continue;
    }
    if (xi <= 0.0 || !R_finite(xi)) {
      out[idx] = log_d ? R_NegInf : 0.0;
      continue;
    }
    
    double lambda = xi * tau0;
    double a_min = R::qpois(1e-16, lambda, 1, 0);
    double a_max = R::qpois(1e-16, lambda, 0, 0);
    
    // Clamp in double BEFORE casting to int32_t to avoid signed overflow UB
    const double kw_d = static_cast<double>(k_w);
    const double i0_d = static_cast<double>(i0);
    
    double jm_d = std::floor(a_min - sumalpha) - 4.0 - i0_d;
    jm_d = std::min(kw_d, std::max(1.0, jm_d));
    int jm = static_cast<int>(jm_d);
    
    double jM_d = std::ceil(a_max - sumalpha) + 6.0 - i0_d;
    jM_d = std::max(jm_d, std::min(kw_d, jM_d));
    int jM = static_cast<int>(jM_d);
    
    int j_peak = static_cast<int>(std::round(lambda - sumalpha)) - i0 + 1;
    int j_mid = std::min(jM - 1, std::max(jm - 1, j_peak));
    
    double shape_mid = sumalpha + static_cast<double>(i0 - 1 + j_mid);
    double dg_mid = R::dgamma(xi, shape_mid, scale0, 0);
    
    double acc = p_w[j_mid] * dg_mid;
    
    // Step upward from j_mid + 1 to jM - 1
    double dg_cur = dg_mid;
    double a_cur = shape_mid;
    for (int j = j_mid + 1; j < jM; ++j) {
      dg_cur *= (lambda / a_cur);
      a_cur += 1.0;
      acc += p_w[j] * dg_cur;
    }
    
    // Step downward from j_mid - 1 down to jm - 1
    dg_cur = dg_mid;
    a_cur = shape_mid;
    for (int j = j_mid - 1; j >= jm - 1; --j) {
      a_cur -= 1.0;
      dg_cur *= (a_cur / lambda);
      acc += p_w[j] * dg_cur;
    }
    
    out[idx] = log_d ? std::log(std::max(1e-300, acc)) : acc;
  }
  return out;
}