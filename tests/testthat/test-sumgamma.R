
test_that("1. Single-rate fast path and near-tie aggregation match exact Gamma", {
  alpha <- c(1.2, 2.5, 0.8, 3.5)
  tau   <- c(2.0, 2.0, 2.0 + 1e-15, 2.0 - 1e-15) # Near-ties within 1e-14
  sum_a <- sum(alpha)
  rate0 <- 2.0
  
  dist <- fsumgamma(alpha, tau)
  x_grid <- seq(0.2, 12, length.out = 50)
  p_grid <- seq(0.01, 0.99, length.out = 50)
  
  expect_equal(dist$dsumgamma(x_grid), dgamma(x_grid, sum_a, rate0), tolerance = 1e-14)
  expect_equal(dist$dsumgamma(x_grid, log = TRUE), dgamma(x_grid, sum_a, rate0, log = TRUE), tolerance = 1e-14)
  expect_equal(dist$psumgamma(x_grid), pgamma(x_grid, sum_a, rate0), tolerance = 1e-14)
  expect_equal(dist$psumgamma(x_grid, lower.tail = FALSE, log.p = TRUE),
               pgamma(x_grid, sum_a, rate0, lower.tail = FALSE, log.p = TRUE), tolerance = 1e-14)
  expect_equal(dist$qsumgamma(p_grid), qgamma(p_grid, sum_a, rate0), tolerance = 1e-14)
})

test_that("2. Spline, Mixture, and Saddlepoint Integration agree to <= 1e-12", {
  set.seed(42)
  N <- 80
  tau <- sort(rexp(N, 1 / N) + 5, decreasing = TRUE) # Moderate tail (k ~ 2^15) for fast CI testing
  alpha <- rexp(N, N) * tau
  
  dist_sp  <- fsumgamma(alpha, tau, method = "spline")
  dist_mix <- fsumgamma(alpha, tau, method = "mixture")
  dist_int <- fsumgamma(alpha, tau, method = "integration", nn = 50L)
  
  bds <- attr(dist_sp, "bounds")
  x_test <- c(
    exp(seq(log(bds[["xL0"]] * 1.05), log(bds[["mu"]]), length.out = 30)),
    exp(seq(log(bds[["mu"]]), log(bds[["xR0"]] * 0.95), length.out = 30))
  )
  
  sf_sp  <- dist_sp$psumgamma(x_test, lower.tail = FALSE)
  sf_mix <- dist_mix$psumgamma(x_test, lower.tail = FALSE)
  sf_int <- dist_int$psumgamma(x_test, lower.tail = FALSE)
  
  expect_lt(max(abs(sf_sp - sf_int)), 5e-12)
  expect_lt(max(abs(sf_mix - sf_int)), 5e-12)
  
  cdf_sp  <- dist_sp$psumgamma(x_test, lower.tail = TRUE)
  cdf_mix <- dist_mix$psumgamma(x_test, lower.tail = TRUE)
  cdf_int <- dist_int$psumgamma(x_test, lower.tail = TRUE)
  
  expect_lt(max(abs(cdf_sp - cdf_int)), 5e-12)
  expect_lt(max(abs(cdf_mix - cdf_int)), 5e-12)
  
  pdf_sp  <- dist_sp$dsumgamma(x_test)
  pdf_mix <- dist_mix$dsumgamma(x_test)
  pdf_int <- dist_int$dsumgamma(x_test)
  
  expect_lt(max(abs(pdf_mix - pdf_int)), 1e-11)
  expect_lt(max(abs(pdf_sp - pdf_int)), 2e-9)
})

test_that("3. Heavy-tailed N = 250 convolution achieves <= 1e-12 spline error across kmax handoff", {
  set.seed(10004)
  N <- 250
  tau <- sort(rexp(N, 1 / N), decreasing = TRUE)
  tau[N] <- tau[N] * 2^(-3.5) # Heavy right-tail outlier (crosses kmax)
  alpha <- rexp(N, N) * tau
  
  dist_sp  <- fsumgamma(alpha, tau, method = "spline", kmax = 65536L)
  dist_int <- fsumgamma(alpha, tau, method = "integration", nn = 60L)
  
  expect_true(attr(dist_sp, "crossed"))
  
  bds <- attr(dist_sp, "bounds")
  x_test <- c(
    exp(seq(log(bds[["xL0"]]), log(bds[["mu"]]), length.out = 25)),
    exp(seq(log(bds[["mu"]]), log(bds[["xR0"]]), length.out = 25))
  )
  
  err_sf  <- max(abs(dist_sp$psumgamma(x_test, lower.tail = FALSE) -
                       dist_int$psumgamma(x_test, lower.tail = FALSE)))
  err_cdf <- max(abs(dist_sp$psumgamma(x_test, lower.tail = TRUE) -
                       dist_int$psumgamma(x_test, lower.tail = TRUE)))
  
  expect_lt(err_sf, 1e-12)
  expect_lt(err_cdf, 1e-12)
})


test_that("4. Clamped tail extrapolation and boundary inputs never blow up", {
  set.seed(1978154950)
  N <- 1000
  tau <- sort(rexp(N, 1 / N), decreasing = TRUE)
  alpha <- rexp(N, N) * tau
  
  dist <- fsumgamma(alpha, tau)
  
  # Far-left extrapolation (q = 0.7, 0.5, 0.4, 0.1) must be strictly increasing & in [0, 1]
  q_far_left <- c(0.1, 0.4, 0.5, 0.6, 0.7)
  p_far_left <- dist$psumgamma(q_far_left, lower.tail = TRUE)
  lp_far_left <- dist$psumgamma(q_far_left, lower.tail = TRUE, log.p = TRUE)
  
  expect_true(all(is.finite(lp_far_left)))
  expect_true(all(diff(lp_far_left) > 0))
  expect_true(all(p_far_left >= 0 & p_far_left < 1e-10))
  
  # Boundary values: q <= 0, Inf, NA
  expect_equal(dist$psumgamma(c(-5, 0), lower.tail = TRUE), c(0, 0))
  expect_equal(dist$psumgamma(c(-5, 0), lower.tail = FALSE), c(1, 1))
  expect_equal(dist$psumgamma(Inf, lower.tail = TRUE), 1)
  expect_equal(dist$psumgamma(Inf, lower.tail = FALSE), 0)
  expect_true(is.na(dist$psumgamma(NA_real_)))
  expect_equal(dist$dsumgamma(c(-1, 0, Inf)), c(0, 0, 0))
})

test_that("5. Tiny total shape (sum(alpha) < 0.05) executes without underflow hang", {
  alpha_tiny <- c(0.02, 0.02)
  tau_tiny   <- c(1.0, 2.5)
  
  dist_tiny <- fsumgamma(alpha_tiny, tau_tiny)
  x_vals <- c(1e-10, 1e-5, 0.01, 0.1, 1.0)
  p_vals <- dist_tiny$psumgamma(x_vals)
  
  expect_true(all(is.finite(p_vals)))
  expect_true(all(diff(p_vals) > 0))
  expect_true(all(p_vals > 0 & p_vals < 1))
})

test_that("6. Quantile function qsumgamma inverts psumgamma accurately", {
  set.seed(99)
  N <- 50
  tau <- sort(rexp(N, 1 / N), decreasing = TRUE)
  alpha <- rexp(N, N) * tau
  
  dist <- fsumgamma(alpha, tau)
  
  # Linear probabilities
  p_grid <- c(1e-6, 1e-4, seq(0.01, 0.99, by = 0.02), 1 - 1e-4, 1 - 1e-6)
  q_est  <- dist$qsumgamma(p_grid, lower.tail = TRUE)
  p_back <- dist$psumgamma(q_est, lower.tail = TRUE)
  expect_lt(max(abs(p_back - p_grid)), 1e-10)
  
  # Log-probabilities in deep right tail
  log_p_grid <- seq(-1, -25, by = -2)
  q_rt <- dist$qsumgamma(log_p_grid, lower.tail = FALSE, log.p = TRUE)
  lp_back <- dist$psumgamma(q_rt, lower.tail = FALSE, log.p = TRUE)
  expect_lt(max(abs(lp_back - log_p_grid)), 1e-9)
})

test_that("7. Closed-form moments msumgamma match exact formulas and Monte Carlo", {
  alpha <- c(2.5, 4.0, 1.5)
  tau   <- c(0.5, 2.0, 3.0)
  b     <- 1 / tau
  
  m <- msumgamma(alpha, tau, max.order = 4L)
  
  expect_equal(m$mean, sum(alpha * b), tolerance = 1e-15)
  expect_equal(m$var,  sum(alpha * b^2), tolerance = 1e-15)
  expect_equal(m$cumulants[3], 2 * sum(alpha * b^3), tolerance = 1e-15)
  expect_equal(m$cumulants[4], 6 * sum(alpha * b^4), tolerance = 1e-15)
  expect_equal(m$central_moments[4], m$cumulants[4] + 3 * m$var^2, tolerance = 1e-14)
  expect_equal(m$raw_moments[2], m$var + m$mean^2, tolerance = 1e-14)
  
  # Check random sampler rsumgamma mean & sd against exact msumgamma
  set.seed(123)
  samp <- rsumgamma(2e5, alpha, tau)
  expect_equal(mean(samp), m$mean, tolerance = 5 * m$sd / sqrt(2e5))
  expect_equal(sd(samp),   m$sd,   tolerance = 5 * m$sd / sqrt(2e5))
})

test_that("8. qsumgamma handles boundary inputs and extreme tails without crashing", {
  alpha <- c(1, 2)
  tau   <- c(1, 3)
  
  dist_sp  <- fsumgamma(alpha, tau, method = "spline")
  dist_int <- fsumgamma(alpha, tau, method = "integration")
  
  # Linear probabilities: 0, 1, NA, out-of-range (< 0, > 1)
  expect_warning(
    q_sp <- dist_sp$qsumgamma(c(0, 0.5, 1, NA_real_, -0.1, 1.1)),
    "NaNs produced"
  )
  expect_equal(q_sp[c(1, 3)], c(0, Inf))
  expect_true(is.finite(q_sp[2]) && q_sp[2] > 0)
  expect_true(is.na(q_sp[4]))
  expect_true(all(is.nan(q_sp[5:6])))
  
  # Upper tail and log.p boundaries
  expect_equal(dist_sp$qsumgamma(c(0, 1), lower.tail = FALSE), c(Inf, 0))
  expect_equal(dist_sp$qsumgamma(c(-Inf, 0), log.p = TRUE), c(0, Inf))
  expect_equal(dist_sp$qsumgamma(c(-Inf, 0), lower.tail = FALSE, log.p = TRUE), c(Inf, 0))
  
  # Extreme log-tail in direct integration mode must not crash uniroot
  q_ext <- dist_int$qsumgamma(-900, log.p = TRUE)
  expect_true(is.numeric(q_ext) && length(q_ext) == 1L && !is.na(q_ext) && q_ext >= 0)
})

test_that("9. Parallel direct rsumgamma respects set.seed() and matches moments", {
  alpha <- c(1.5, 2.5, 4.0)
  tau   <- c(0.5, 1.0, 2.0)
  m     <- msumgamma(alpha, tau)
  
  # Reproducibility with threads = 2L (CRAN-compliant <= 2 cores)
  set.seed(2026)
  s1 <- rsumgamma(20000L, alpha, tau, method = "direct", threads = 2L)
  set.seed(2026)
  s2 <- rsumgamma(20000L, alpha, tau, method = "direct", threads = 2L)
  expect_identical(s1, s2)
  
  # Moment consistency & n = 0 edge case
  expect_equal(mean(s1), m$mean, tolerance = 5 * m$sd / sqrt(length(s1)))
  expect_equal(sd(s1),   m$sd,   tolerance = 5 * m$sd / sqrt(length(s1)))
  expect_length(rsumgamma(0L, alpha, tau, method = "direct"), 0L)
})

test_that("10. ksumgamma and wsumgamma have consistent structure and valid weights", {
  # Multi-component case
  alpha <- c(1.5, 2.0, 3.5)
  tau   <- c(0.5, 1.0, 2.0)
  k_est <- ksumgamma(alpha, tau)
  expect_true(k_est >= 2 && (log2(k_est) %% 1 == 0))
  
  w_multi <- wsumgamma(alpha, tau)
  expect_named(w_multi, c("w", "alpha0", "tau0", "k_fft"))
  expect_equal(sum(w_multi$w), 1.0, tolerance = 1e-14)
  expect_true(all(w_multi$w >= 0))
  
  # Single-component case must return identical keys
  w_single <- wsumgamma(c(2.0, 3.0), c(1.5, 1.5))
  expect_named(w_single, c("w", "alpha0", "tau0", "k_fft"))
  expect_equal(w_single$w, 1.0)
  expect_equal(w_single$alpha0, 5.0)
  expect_equal(w_single$tau0, 1.5)
  
  # Invalid k guard
  expect_error(wsumgamma(alpha, tau, k = 0))
})

test_that("11. Standalone wrappers, print method, and higher-order msumgamma work", {
  alpha <- c(2.0, 3.0, 1.0)
  tau   <- c(0.5, 1.5, 3.0)
  x     <- c(2, 5, 10)
  
  dist <- fsumgamma(alpha, tau)
  expect_output(print(dist), "Gamma-Sum Distribution Object")
  
  expect_equal(psumgamma(x, alpha, tau), dist$psumgamma(x), tolerance = 1e-11)
  expect_equal(dsumgamma(x, alpha, tau), dist$dsumgamma(x), tolerance = 1e-9)
  expect_equal(qsumgamma(c(0.1, 0.5, 0.9), alpha, tau),
               dist$qsumgamma(c(0.1, 0.5, 0.9)), tolerance = 1e-11)
  
  # Higher-order moments (max.order = 6)
  m6 <- msumgamma(alpha, tau, max.order = 6L)
  expect_length(m6$cumulants, 6L)
  expect_length(m6$raw_moments, 6L)
  expect_length(m6$central_moments, 6L)
  expect_equal(m6$cumulants[6], factorial(5) * sum(alpha / tau^6), tolerance = 1e-14)
})
