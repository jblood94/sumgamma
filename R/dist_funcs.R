# =============================================================================
# File: R/dist_funcs.R
# Package: sumgamma
# Description:
#   1. Standalone base-R style distribution functions (`dsumgamma`, `psumgamma`,
#      `qsumgamma`, `rsumgamma`).
#   2. Exact O(K) closed-form cumulants, moments, skewness, and kurtosis
#      calculator (`msumgamma`).
#   3. FFT mixture sizing (`ksumgamma`) and 80-bit weight extraction (`wsumgamma`).
# =============================================================================

#' Density, Distribution Function, Quantile Function, and Random Generation
#' for the Sum of Independent Gamma Random Variables
#'
#' One-shot \code{stats}-style wrappers around \code{\link{fsumgamma}} for the
#' convolution \eqn{X = \sum_{i=1}^K \text{Gamma}(\alpha_i, \tau_i)}, plus
#' parallel direct Monte Carlo sampling in \code{rsumgamma}.
#'
#' @param x,q Numeric vector of quantiles.
#' @param p Numeric vector of probabilities.
#' @param n Integer number of random observations to generate.
#' @param alpha Numeric vector of positive shape parameters.
#' @param tau Numeric vector of positive rate parameters (\eqn{1 / \text{scale}}).
#' @param log,log.p Logical; if \code{TRUE}, probabilities/densities are
#'   given as \eqn{\log(p)}.
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are
#'   \eqn{P(X \le x)}, otherwise \eqn{P(X > x)}.
#' @param method Character string specifying the evaluation method:
#'   \itemize{
#'     \item For \code{dsumgamma} and \code{psumgamma}, defaults to \code{"auto"},
#'       which uses \code{"integration"} for \eqn{\le 25} points and
#'       \code{"spline"} otherwise; also accepts \code{"spline"},
#'       \code{"mixture"}, or \code{"integration"}.
#'     \item For \code{qsumgamma}, defaults to \code{"spline"} and accepts any
#'       method supported by \code{\link{fsumgamma}} (\code{"spline"},
#'       \code{"auto"}, \code{"mixture"}, \code{"integration"}).
#'     \item For \code{rsumgamma}, defaults to \code{"spline"} and accepts
#'       \code{"spline"}, \code{"mixture"}, \code{"integration"}, or
#'       \code{"direct"}.
#'   }
#' @param threads Integer number of C++17 worker threads to use when
#'   \code{rsumgamma(..., method = "direct")} is selected (default \code{1L}).
#'
#' @details
#' For \code{dsumgamma} and \code{psumgamma} with \code{method = "auto"},
#' vectors of length \eqn{\le 25} are evaluated directly via saddlepoint
#' contour integration (zero setup cost and accurate in deep tails), while
#' longer vectors build an adaptive \code{"spline"} representation. If you are
#' evaluating a vector of length \eqn{> 25} in the extreme tails
#' (\eqn{p < 10^{-15}}) with \code{log.p = TRUE} or \code{log = TRUE}, pass
#' \code{method = "integration"} explicitly.
#'
#' In \code{rsumgamma}, \code{method = "direct"} draws exact independent
#' samples by summing \eqn{K} Gamma draws per replicate using thread-local
#' C++17 \code{std::mt19937_64} generators seeded from R's RNG (respecting
#' \code{set.seed()}).
#'
#' @return
#' \itemize{
#'   \item \code{dsumgamma} returns a numeric vector of densities (or log-densities).
#'   \item \code{psumgamma} returns a numeric vector of probabilities (or log-probabilities).
#'   \item \code{qsumgamma} returns a numeric vector of quantiles.
#'   \item \code{rsumgamma} returns a numeric vector of \code{n} random draws.
#' }
#'
#' @examples
#' alpha <- c(1.5, 2.0, 3.5)
#' tau   <- c(0.5, 1.0, 2.0)
#' dsumgamma(c(2, 5, 10), alpha, tau)
#' psumgamma(c(2, 5, 10), alpha, tau, lower.tail = FALSE)
#' qsumgamma(c(0.05, 0.5, 0.95), alpha, tau)
#' set.seed(1)
#' head(rsumgamma(100, alpha, tau, method = "direct"))
#'
#' @name sumgamma_direct
#' @export
dsumgamma <- function(x, alpha, tau, log = FALSE, method = "auto") {
  m_use <- if (method == "auto") {
    if (length(x) <= 25L) "integration" else "spline"
  } else {
    method
  }
  fsumgamma(alpha, tau, method = m_use)$dsumgamma(x, log = log)
}

#' @rdname sumgamma_direct
#' @export
psumgamma <- function(q, alpha, tau, lower.tail = TRUE, log.p = FALSE, method = "auto") {
  m_use <- if (method == "auto") {
    if (length(q) <= 25L) "integration" else "spline"
  } else {
    method
  }
  fsumgamma(alpha, tau, method = m_use)$psumgamma(q, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname sumgamma_direct
#' @export
qsumgamma <- function(p, alpha, tau, lower.tail = TRUE, log.p = FALSE, method = "spline") {
  fsumgamma(alpha, tau, method = method)$qsumgamma(p, lower.tail = lower.tail, log.p = log.p)
}

#' @rdname sumgamma_direct
#' @export
rsumgamma <- function(n, alpha, tau,
                      method = c("spline", "mixture", "integration", "direct"),
                      threads = 1L) {
  method <- match.arg(method)
  if (method == "direct") {
    stopifnot(
      is.numeric(alpha), is.numeric(tau),
      length(alpha) == length(tau), length(alpha) >= 1L,
      all(is.finite(alpha) & alpha > 0),
      all(is.finite(tau) & tau > 0),
      n >= 0L, threads >= 1L
    )
    if (n == 0L) return(numeric(0))
    n_th <- as.integer(min(threads, n))
    seeds <- sample.int(.Machine$integer.max, 2L * n_th, replace = TRUE)
    return(rsumgamma_direct_cpp(as.integer(n), alpha, tau, seeds, n_th))
  }
  fsumgamma(alpha, tau, method = method)$rsumgamma(n)
}

#' Exact Closed-Form Moments and Cumulants of a Sum of Independent Gamma RVs
#'
#' Computes the exact mean, variance, standard deviation, coefficient of
#' variation, skewness, excess kurtosis, cumulants, central moments, and raw
#' moments up to order \code{max.order} in \eqn{\mathcal{O}(K)} time.
#'
#' @param alpha Numeric vector of positive shape parameters.
#' @param tau Numeric vector of positive rate parameters (\eqn{1 / \text{scale}}).
#' @param max.order Integer \eqn{\ge 1}; maximum moment/cumulant order to return
#'   (default \code{4L}).
#'
#' @return A list with components \code{mean}, \code{var}, \code{sd}, \code{cv},
#'   \code{skewness}, \code{ex_kurtosis}, \code{cumulants},
#'   \code{central_moments}, and \code{raw_moments}.
#'
#' @examples
#' msumgamma(c(1.5, 2.0, 3.5), c(0.5, 1.0, 2.0), max.order = 5L)
#'
#' @export
msumgamma <- function(alpha, tau, max.order = 4L) {
  stopifnot(
    is.numeric(alpha), is.numeric(tau),
    length(alpha) == length(tau), length(alpha) >= 1L,
    all(is.finite(alpha) & alpha > 0),
    all(is.finite(tau) & tau > 0),
    max.order >= 1L
  )
  max.order <- as.integer(max.order)
  m_max <- max(4L, max.order)
  
  b <- 1.0 / tau
  
  # 1. Exact cumulants: kappa_m = (m - 1)! * sum(alpha_i * b_i^m)
  cumulants <- numeric(m_max)
  cur_power <- alpha * b
  cumulants[1L] <- sum(cur_power)
  fact <- 1.0
  for (m in 2:m_max) {
    cur_power <- cur_power * b
    if (m > 2L) fact <- fact * (m - 1L)
    cumulants[m] <- fact * sum(cur_power)
  }
  
  # 2. Exact raw moments E[X^m] via complete Bell polynomial recurrence
  raw_moments <- numeric(m_max)
  for (m in 1:m_max) {
    acc <- cumulants[m]
    if (m > 1L) {
      for (j in 1:(m - 1L)) {
        acc <- acc + choose(m - 1L, j - 1L) * cumulants[j] * raw_moments[m - j]
      }
    }
    raw_moments[m] <- acc
  }
  
  # 3. Exact central moments E[(X - mu)^m] (same recurrence with kappa_1 = 0)
  central_moments <- numeric(m_max)
  central_moments[1L] <- 0.0
  for (m in 2:m_max) {
    acc <- cumulants[m]
    if (m >= 4L) {
      for (j in 2:(m - 2L)) {
        acc <- acc + choose(m - 1L, j - 1L) * cumulants[j] * central_moments[m - j]
      }
    }
    central_moments[m] <- acc
  }
  
  mu_val  <- cumulants[1L]
  var_val <- cumulants[2L]
  sd_val  <- sqrt(var_val)
  
  list(
    mean            = mu_val,
    var             = var_val,
    sd              = sd_val,
    cv              = sd_val / mu_val,
    skewness        = cumulants[3L] / (var_val * sd_val),
    ex_kurtosis     = cumulants[4L] / (var_val * var_val),
    cumulants       = cumulants[seq_len(max.order)],
    central_moments = central_moments[seq_len(max.order)],
    raw_moments     = raw_moments[seq_len(max.order)]
  )
}

#' Estimate Required Mixture Length k for High-Precision FFT Weights
#'
#' Finds the minimum power-of-2 truncation length \eqn{k} such that the upper
#' tail of the gamma-sum distribution at \eqn{(\sum \alpha_i + k) / \tau_0}
#' is strictly less than \code{exp(log_tol)}.
#'
#' @param alpha Numeric vector of positive shape parameters.
#' @param tau Numeric vector of positive rate parameters (\eqn{1 / \text{scale}}).
#' @param log_tol Negative numeric scalar; target log-survival threshold at the
#'   truncation boundary (default \code{-35}, i.e., \eqn{\approx 6.3 \times 10^{-16}}).
#' @param nn Integer number of Gauss-Legendre quadrature nodes (default \code{40L}).
#' @param max_pow Integer maximum power of 2 to search up to (default \code{30L}).
#'
#' @return Integer (or numeric if \eqn{k > 2^{31} - 1}) scalar giving the
#'   required power-of-2 mixture size \eqn{k}.
#'
#' @examples
#' ksumgamma(c(1.5, 2.0, 3.5), c(0.5, 1.0, 2.0))
#'
#' @export
ksumgamma <- function(alpha, tau, log_tol = -35, nn = 40L, max_pow = 30L) {
  stopifnot(
    is.numeric(alpha), is.numeric(tau),
    length(alpha) == length(tau), length(alpha) >= 1L,
    all(is.finite(alpha) & alpha > 0),
    all(is.finite(tau) & tau > 0),
    log_tol < 0, max_pow >= 1L
  )
  
  agg <- aggregate_gamma_params_cpp(alpha, tau, rel_tol = 1e-14)
  alpha <- agg$alpha
  tau <- agg$tau
  N_comp <- length(alpha)
  if (N_comp == 1L) return(1L)
  
  tau0 <- tau[N_comp]
  sumalpha <- sum(alpha)
  b <- 1.0 / tau
  ab <- alpha * b
  mu <- sum(ab)
  a2 <- alpha * 0.5
  
  gl <- gauss_legendre_cpp(as.integer(nn))
  nodes_x <- gl$nodes
  nodes_w <- gl$weights
  
  eval_sf_log <- function(x) {
    psumgamma_inv_cpp(x, mu, nn, alpha, b, ab, a2, nodes_x, nodes_w,
                      log_p = TRUE, lower_tail = FALSE)
  }
  
  # Bidirectional power-of-2 search anchored at 2^16 = 65536
  k_max_cap <- 2^as.numeric(max_pow)
  k <- min(65536, k_max_cap)
  
  if (eval_sf_log((sumalpha + k) / tau0) < log_tol) {
    while (k > 2 && eval_sf_log((sumalpha + k * 0.5) / tau0) < log_tol) {
      k <- k * 0.5
    }
  } else {
    while (k < k_max_cap && eval_sf_log((sumalpha + k) / tau0) >= log_tol) {
      k <- k * 2.0
    }
  }
  
  if (k <= .Machine$integer.max) as.integer(k) else k
}

#' Compute Moschopoulos Infinite Gamma-Mixture Weights via 80-bit FFT
#'
#' Computes the mixture weights \eqn{w_j} and starting shape parameter
#' \code{alpha0} for representing \eqn{X = \sum \text{Gamma}(\alpha_i, \tau_i)}
#' as a mixture of single-rate Gamma distributions
#' \eqn{\text{Gamma}(\alpha_0 + j - 1, \, \tau_0)}.
#'
#' @param alpha Numeric vector of positive shape parameters.
#' @param tau Numeric vector of positive rate parameters (\eqn{1 / \text{scale}}).
#' @param k Optional power-of-2 FFT length. If \code{NULL} (default), estimated
#'   automatically via \code{\link{ksumgamma}}.
#' @param rel_tol Relative weight truncation floor (default \code{1e-17}).
#' @param trim Logical; if \code{TRUE} (default), strips leading and trailing
#'   zero weights and shifts \code{alpha0} to match the first active weight.
#'
#' @return A list with components:
#'   \itemize{
#'     \item \code{w}: Normalized mixture weights summing to 1.
#'     \item \code{alpha0}: Starting Gamma shape parameter for \code{w[1]}
#'       (the \eqn{j^{th}} component has shape \code{alpha0 + j - 1}).
#'     \item \code{tau0}: Shared Gamma rate parameter (\code{max(tau)}).
#'     \item \code{k_fft}: Total FFT grid size used.
#'   }
#'
#' @examples
#' w_obj <- wsumgamma(c(1.5, 2.0, 3.5), c(0.5, 1.0, 2.0))
#' str(w_obj)
#'
#' @export
wsumgamma <- function(alpha, tau, k = NULL, rel_tol = 1e-17, trim = TRUE) {
  stopifnot(
    is.numeric(alpha), is.numeric(tau),
    length(alpha) == length(tau), length(alpha) >= 1L,
    all(is.finite(alpha) & alpha > 0),
    all(is.finite(tau) & tau > 0)
  )
  
  agg <- aggregate_gamma_params_cpp(alpha, tau, rel_tol = 1e-14)
  alpha <- agg$alpha
  tau <- agg$tau
  N_comp <- length(alpha)
  sumalpha <- sum(alpha)
  tau0 <- tau[N_comp]
  
  if (N_comp == 1L) {
    return(list(w = 1.0, alpha0 = sumalpha, tau0 = tau0, k_fft = 1L))
  }
  
  if (is.null(k)) {
    k <- ksumgamma(alpha, tau)
  }
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 1 || k > .Machine$integer.max) {
    stop("`k` must be a finite scalar in [1, .Machine$integer.max].")
  }
  k_int <- as.integer(k)
  
  taun <- tau / tau0
  logv <- log1p(-taun)
  logv[N_comp] <- -700
  
  w <- compute_w_fft_ld(k_int, logv, alpha, log(taun), rel_tol = rel_tol)
  if (!any(w > 0 & is.finite(w))) {
    stop("All FFT mixture weights underflowed for the chosen `k`; increase `k`.")
  }
  
  if (trim) {
    i0 <- which.max(w > 0)
    i1 <- length(w) - which.max(w[length(w):1] > 0) + 1L
    w <- w[i0:i1]
    w <- w / sum(w)
  } else {
    i0 <- 1L
  }
  
  alpha0 <- sumalpha + i0 - 1
  list(w = w, alpha0 = alpha0, tau0 = tau0, k_fft = k_int)
}
