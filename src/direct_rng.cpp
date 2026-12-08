#include <Rcpp.h>
#include <vector>
#include <thread>
#include <random>
#include <algorithm>
#include <cstdint>

using namespace Rcpp;

// -----------------------------------------------------------------------------
// rsumgamma_direct_cpp:
//   Exact, thread-safe parallel Monte Carlo sampler for X = sum Gamma(alpha_i, tau_i).
//   Uses C++17 std::thread and thread-local std::mt19937_64 + std::gamma_distribution
//   (never calls R::rgamma from worker threads).
//
//   `seeds_in` should be an IntegerVector of length 2 * n_threads generated
//   from R's RNG so that R's `set.seed()` controls reproducibility.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector rsumgamma_direct_cpp(int n, NumericVector alpha_in, NumericVector tau_in,
                                   IntegerVector seeds_in, int n_threads = 1) {
  if (n <= 0) return NumericVector(0);
  
  const size_t K = static_cast<size_t>(alpha_in.size());
  const double* p_alpha = REAL(alpha_in);
  const double* p_tau   = REAL(tau_in);
  
  std::vector<double> alpha(p_alpha, p_alpha + K);
  std::vector<double> scale(K);
  for (size_t i = 0; i < K; ++i) {
    scale[i] = 1.0 / p_tau[i];
  }
  
  NumericVector out(n);
  double* p_out = REAL(out);
  
  // Avoid thread-spawn overhead for small workloads
  int threads_use = std::max(1, n_threads);
  if (static_cast<double>(n) * static_cast<double>(K) < 100000.0) {
    threads_use = 1;
  }
  threads_use = std::min(threads_use, n);
  
  auto worker = [&](int tid, int j_start, int j_end) {
    // Combine two 32-bit R integers into a 64-bit seed per thread
    uint64_t s_hi = static_cast<uint32_t>(seeds_in[2 * tid]);
    uint64_t s_lo = static_cast<uint32_t>(seeds_in[2 * tid + 1]);
    uint64_t seed64 = (s_hi << 32) | s_lo;
    if (seed64 == 0) seed64 = 0x9e3779b97f4a7c15ULL ^ static_cast<uint64_t>(tid + 1);
    
    std::mt19937_64 rng(seed64);
    
    // Construct Gamma distributions once per thread so cached normals aren't wasted
    std::vector<std::gamma_distribution<double>> dists;
    dists.reserve(K);
    for (size_t i = 0; i < K; ++i) {
      dists.emplace_back(alpha[i], scale[i]);
    }
    
    // Tile samples in 16K blocks (128 KB) for L2 cache residency
    constexpr int BLOCK_SIZE = 16384;
    for (int b_start = j_start; b_start < j_end; b_start += BLOCK_SIZE) {
      int b_end = std::min(j_end, b_start + BLOCK_SIZE);
      std::fill(p_out + b_start, p_out + b_end, 0.0);
      
      for (size_t i = 0; i < K; ++i) {
        auto& g_dist = dists[i];
        for (int j = b_start; j < b_end; ++j) {
          p_out[j] += g_dist(rng);
        }
      }
    }
  };
  
  if (threads_use == 1) {
    worker(0, 0, n);
  } else {
    std::vector<std::thread> pool;
    pool.reserve(threads_use);
    int chunk = n / threads_use;
    int rem   = n % threads_use;
    int cur   = 0;
    
    for (int t = 0; t < threads_use; ++t) {
      int sz = chunk + (t < rem ? 1 : 0);
      pool.emplace_back(worker, t, cur, cur + sz);
      cur += sz;
    }
    for (auto& th : pool) {
      th.join();
    }
  }
  
  return out;
}
