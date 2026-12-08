# =============================================================================
# File: R/fsumgamma.R
# Package: sumgamma
# Description:
#   Flagship distribution factory function `fsumgamma()` for the convolution of
#   arbitrary independent, non-identical Gamma random variables, plus its S3
#   print method `print.sumgamma_dist()`.
# =============================================================================

#' Construct Distribution Functions for a Sum of Independent Gamma Random Variables
#'
#' Returns density (\code{dsumgamma}), cumulative probability (\code{psumgamma}),
#' quantile (\code{qsumgamma}), and random generation (\code{rsumgamma}) closures
#' for the convolution \eqn{X = \sum_{i=1}^K \text{Gamma}(\alpha_i, \tau_i)}.
#'
#' @param alpha Numeric vector of positive shape parameters.
#' @param tau Numeric vector of positive rate parameters (\eqn{1 / \text{scale}}).
#' @param method Character string specifying the returned function representation:
#'   \itemize{
#'     \item \code{"spline"} (default): Fits adaptive Hyman monotonic cubic
#'       splines in \eqn{(\log x, \log p)} space with \eqn{\le 10^{-12}} error
#'       for \eqn{\mathcal{O}(1)} evaluation and sampling speed.
#'     \item \code{"auto"}: Uses exact \code{"mixture"} evaluation if the required
#'       FFT size \eqn{k \le k_{\max}}, and exact \code{"integration"} otherwise.
#'     \item \code{"mixture"}: Returns closures that directly evaluate the
#'       80-bit FFT Moschopoulos infinite Gamma mixture (and exact mixture
#'       sampling for \code{rsumgamma}).
#'     \item \code{"integration"}: Zero-setup closures that directly evaluate
#'       the exact saddlepoint contour integral on demand.
#'   }
#' @param nn Integer number of Gauss-Legendre quadrature nodes per half-cycle
#'   (default \code{40L}).
#' @param kmax Integer power-of-2 threshold for the FFT mixture size \eqn{k}.
#'   If \code{NULL} (default), uses \eqn{2^{21}} for \eqn{N \le 200},
#'   \eqn{2^{22}} for \eqn{N \le 1200}, and \eqn{2^{23}} for \eqn{N > 1200}.
#' @param tol Target probability-space spline tolerance (default \code{8e-13}).
#' @param verbose Logical; if \code{TRUE}, prints the selected backend and \eqn{k}.
#'
#' @section Deep-Tail Accuracy:
#' The \code{"spline"} and \code{"mixture"} methods are calibrated for the
#' standard double-precision domain \eqn{p \in [e^{-35}, \, 1 - e^{-35}]}
#' (roughly \eqn{6.3 \times 10^{-16}} to \eqn{1 - 6.3 \times 10^{-16}}).
#' Outside this range:
#' \itemize{
#'   \item \code{"spline"} extrapolates smoothly and monotonically via a
#'     \eqn{C^1} log-linear tail clamp (maintaining \eqn{< 10^{-15}} absolute
#'     error in linear probability space, though log-probabilities will diverge
#'     from the true asymptotic curve).
#'   \item \code{"mixture"} truncates its Poisson window at \code{1e-16} and
#'     will underflow to \code{0} (or \code{-690.78} in log-space).
#' }
#' For rare-event log-likelihoods or deep-tail queries where \eqn{p < 10^{-15}}
#' (down to \eqn{10^{-300}} and beyond), use \code{method = "integration"} with
#' \code{log.p = TRUE} (or \code{log = TRUE}).
#'
#' @return An object of class \code{"sumgamma_dist"} (a list containing
#'   \code{dsumgamma}, \code{psumgamma}, \code{qsumgamma}, and \code{rsumgamma}),
#'   with attributes \code{method}, \code{k}, \code{crossed}, \code{bounds},
#'   and \code{n_knots} (for \code{"spline"}).
#'
#' @examples
#' alpha <- c(1.5, 2.0, 3.5)
#' tau   <- c(0.5, 1.0, 2.0)
#' dist  <- fsumgamma(alpha, tau)
#' print(dist)
#' dist$psumgamma(c(2, 5, 10))
#' dist$qsumgamma(c(0.05, 0.5, 0.95))
#'
#' @export
fsumgamma <- function(alpha, tau,
                      method = c("spline", "auto", "mixture", "integration"),
                      nn = 40L, kmax = NULL, tol = 8e-13, verbose = FALSE) {
  method <- match.arg(method)
  stopifnot(
    is.numeric(alpha), is.numeric(tau),
    length(alpha) == length(tau), length(alpha) >= 1L,
    all(is.finite(alpha) & alpha > 0),
    all(is.finite(tau) & tau > 0)
  )
  
  # 1. Aggregate components sharing identical/near-identical rate parameters in C++
  agg <- aggregate_gamma_params_cpp(alpha, tau, rel_tol = 1e-14)
  alpha <- agg$alpha
  tau <- agg$tau
  N_comp <- length(alpha)
  sumalpha <- sum(alpha)
  tau0 <- tau[N_comp]
  
  # Fast-path: Single unique rate parameter (exact Gamma distribution)
  if (N_comp == 1L) {
    if (verbose) {
      message(sprintf("[fsumgamma] N = 1 | Exact single Gamma(shape = %g, rate = %g)",
                      sumalpha, tau0))
    }
    mu_1 <- sumalpha / tau0
    out_single <- list(
      dsumgamma = function(x, log = FALSE) dgamma(x, sumalpha, tau0, log = log),
      psumgamma = function(q, lower.tail = TRUE, log.p = FALSE) {
        pgamma(q, sumalpha, tau0, lower.tail = lower.tail, log.p = log.p)
      },
      qsumgamma = function(p, lower.tail = TRUE, log.p = FALSE) {
        qgamma(p, sumalpha, tau0, lower.tail = lower.tail, log.p = log.p)
      },
      rsumgamma = function(n) rgamma(n, sumalpha, tau0)
    )
    attr(out_single, "k") <- 1L
    attr(out_single, "crossed") <- FALSE
    attr(out_single, "bounds") <- c(
      xL0 = qgamma(-35, sumalpha, tau0, lower.tail = TRUE, log.p = TRUE),
      mu  = mu_1,
      xR0 = qgamma(-35, sumalpha, tau0, lower.tail = FALSE, log.p = TRUE)
    )
    attr(out_single, "method") <- "exact"
    class(out_single) <- "sumgamma_dist"
    return(out_single)
  }
  
  # 2. Precompute scale parameters and Gauss-Legendre quadrature rule in C++
  taun <- tau / tau0
  b <- 1.0 / tau
  ab <- alpha * b
  mu <- sum(ab)
  b2 <- b * b
  a2 <- alpha * 0.5
  sigma <- sqrt(sum(alpha * b2))
  
  gl <- gauss_legendre_cpp(as.integer(nn))
  nodes_x <- gl$nodes
  nodes_w <- gl$weights
  
  psum_inv <- function(x, lower.tail = FALSE, log.p = TRUE) {
    psumgamma_inv_cpp(x, mu, nn, alpha, b, ab, a2, nodes_x, nodes_w, log.p, lower.tail)
  }
  dsum_inv <- function(x, log = FALSE) {
    dsumgamma_inv_cpp(x, mu, nn, alpha, b, ab, a2, nodes_x, nodes_w, log)
  }
  
  # 3. Determine empirical kmax threshold and required FFT mixture size k
  if (is.null(kmax)) {
    kmax <- if (N_comp <= 200L) {
      2097152L
    } else if (N_comp <= 1200L) {
      4194304L
    } else {
      8388608L
    }
  }
  
  if (method == "integration") {
    crossed <- TRUE
    k <- NA_integer_
  } else if (method == "mixture") {
    k_cap <- max(64, as.numeric(kmax))
    if (psum_inv((sumalpha + k_cap) / tau0, FALSE, TRUE) < -35) {
      k <- k_cap
      while (k > 2 && psum_inv((sumalpha + (k <- k * 0.5)) / tau0, FALSE, TRUE) < -35) {}
      k <- as.integer(2 * k)
    } else {
      warning(sprintf("Tail exceeds kmax = %g for mixture mode; truncating at kmax.", k_cap))
      k <- as.integer(k_cap)
    }
    crossed <- FALSE
  } else {
    if (kmax >= 2 && psum_inv((sumalpha + kmax) / tau0, FALSE, TRUE) < -35) {
      k <- as.numeric(kmax)
      while (k > 2 && psum_inv((sumalpha + (k <- k * 0.5)) / tau0, FALSE, TRUE) < -35) {}
      k <- as.integer(2 * k)
      crossed <- FALSE
    } else {
      crossed <- TRUE
      k <- NA_integer_
    }
  }
  
  if (verbose) {
    message(sprintf("[fsumgamma] N = %d | method = '%s' | kmax = %g | Crossed: %s%s",
                    N_comp, method, kmax, crossed,
                    if (!crossed) sprintf(" -> Backend: 80-bit FFT Mixture (k = %d = 2^%d)", k, as.integer(log2(k)))
                    else " -> Backend: Saddlepoint Contour Integral"))
  }
  
  # 4. Set up exact backend evaluators (80-bit FFT Mixture vs. Saddlepoint Integral)
  if (!crossed) {
    logv <- log1p(-taun)
    logv[N_comp] <- -700
    w <- compute_w_fft_ld(k, logv, alpha, log(taun))
    if (!any(w > 0 & is.finite(w))) {
      stop("FFT mixture weights underflowed for the chosen k; increase kmax or use method = 'integration'.")
    }
    i0 <- which.max(w > 0)
    i1 <- length(w) - which.max(w[length(w):1] > 0) + 1L
    w <- w[i0:i1]
    w <- w / sum(w)
    cw_lower <- c(0, cumsum(w))
    cw_upper <- c(rev(cumsum(rev(w))), 0)
    k_w <- length(w)
    
    psum_exact <- function(q, lower.tail = TRUE, log.p = FALSE) {
      psumgamma_mix_cpp(q, w, cw_lower, cw_upper, sumalpha, i0, tau0, lower.tail, log.p)
    }
    dsum_exact <- function(x, log = FALSE) {
      dsumgamma_mix_cpp(x, w, sumalpha, i0, tau0, log)
    }
    eval_log_lower <- function(x) psum_exact(x, lower.tail = TRUE, log.p = TRUE)
    eval_log_upper <- function(x) psum_exact(x, lower.tail = FALSE, log.p = TRUE)
  } else {
    psum_exact <- function(q, lower.tail = TRUE, log.p = FALSE) {
      psum_inv(q, lower.tail = lower.tail, log.p = log.p)
    }
    dsum_exact <- function(x, log = FALSE) {
      dsum_inv(x, log = log)
    }
    eval_log_lower <- function(x) psum_inv(x, lower.tail = TRUE, log.p = TRUE)
    eval_log_upper <- function(x) psum_inv(x, lower.tail = FALSE, log.p = TRUE)
  }
  
  # 5. Direct non-spline evaluation modes ("integration", "mixture", "auto")
  if (method != "spline") {
    qsum_direct <- function(p, lower.tail = TRUE, log.p = FALSE) {
      lp <- if (log.p) p else suppressWarnings(log(p))
      out <- numeric(length(lp))
      has_nan <- FALSE
      for (idx in seq_along(lp)) {
        pi_raw <- p[idx]
        if (is.na(pi_raw)) { out[idx] <- NA_real_; next }
        if ((!log.p && (pi_raw < 0 || pi_raw > 1)) || (log.p && pi_raw > 0)) {
          out[idx] <- NaN; has_nan <- TRUE; next
        }
        lpi <- lp[idx]
        if (lpi == -Inf) { out[idx] <- if (lower.tail) 0.0 else Inf; next }
        if (lpi == 0.0)  { out[idx] <- if (lower.tail) Inf else 0.0; next }
        
        use_lt <- if (lower.tail) (lpi < -0.693) else (lpi >= -0.693)
        target_lp <- if (use_lt == lower.tail) lpi else log(-expm1(lpi))
        fn_obj <- function(u) psum_exact(exp(u), lower.tail = use_lt, log.p = TRUE) - target_lp
        
        step_u <- max(0.05, min(0.5, 3.0 * sigma / mu))
        u_lo <- max(-700, log(mu) - step_u)
        u_hi <- min(700,  log(mu) + step_u)
        f_lo <- fn_obj(u_lo)
        f_hi <- fn_obj(u_hi)
        
        while (is.finite(f_lo) && is.finite(f_hi) && (f_lo * f_hi > 0)) {
          if ((use_lt && f_lo > 0) || (!use_lt && f_lo < 0)) {
            if (u_lo <= -700) break
            u_hi <- u_lo; f_hi <- f_lo
            u_lo <- max(-700, u_lo - step_u); f_lo <- fn_obj(u_lo)
          } else {
            if (u_hi >= 700) break
            u_lo <- u_hi; f_lo <- f_hi
            u_hi <- min(700, u_hi + step_u); f_hi <- fn_obj(u_hi)
          }
          step_u <- step_u * 1.5
        }
        if (!is.finite(f_lo) || !is.finite(f_hi) || f_lo * f_hi > 0) {
          out[idx] <- if ((use_lt && is.finite(f_lo) && f_lo > 0) ||
                          (!use_lt && is.finite(f_lo) && f_lo < 0)) 0.0 else Inf
        } else {
          out[idx] <- exp(uniroot(fn_obj, c(u_lo, u_hi),
                                  f.lower = f_lo, f.upper = f_hi, tol = 1e-12)$root)
        }
      }
      if (has_nan) warning("NaNs produced")
      out
    }
    
    rsum_direct <- if (!crossed) {
      function(n) {
        j_idx <- findInterval(runif(n), cw_lower, rightmost.closed = TRUE)
        j_idx <- pmin(k_w, pmax(1L, j_idx))
        rgamma(n, shape = sumalpha + (i0 - 1L) + (j_idx - 1L), rate = tau0)
      }
    } else {
      function(n) qsum_direct(-rexp(n), lower.tail = TRUE, log.p = TRUE)
    }
    
    out_direct <- list(
      dsumgamma = dsum_exact,
      psumgamma = psum_exact,
      qsumgamma = qsum_direct,
      rsumgamma = rsum_direct
    )
    attr(out_direct, "k") <- k
    attr(out_direct, "crossed") <- crossed
    attr(out_direct, "method") <- if (method == "auto") {
      if (!crossed) "mixture" else "integration"
    } else {
      method
    }
    class(out_direct) <- "sumgamma_dist"
    return(out_direct)
  }
  
  # ===========================================================================
  # 6. DEFAULT METHOD = "spline": Adaptive Hyman Log-Splines (<= 10^-12 Error)
  # ===========================================================================
  min_x_lim <- max(1e-300, 1e-250 * mu)
  max_x_lim <- min(1e300,  1e250 * mu)
  
  step_L <- exp(-max(0.02, min(0.4, 3.0 * sigma / mu)))
  x_hi <- mu
  x_lo <- max(min_x_lim, mu * step_L)
  while (x_lo > min_x_lim && eval_log_lower(x_lo) > -35) {
    x_hi <- x_lo
    x_lo <- max(min_x_lim, x_lo * step_L)
  }
  lo_u <- log(x_lo); hi_u <- log(x_hi)
  if (eval_log_lower(x_lo) <= -35) {
    for (b_it in 1:5) {
      mid_u <- 0.5 * (lo_u + hi_u)
      if (eval_log_lower(exp(mid_u)) > -35) hi_u <- mid_u else lo_u <- mid_u
    }
  }
  xL0 <- exp(0.5 * (lo_u + hi_u))
  
  step_R <- exp(max(0.05, min(0.7, 3.0 * sigma / mu)))
  x_lo <- mu
  x_hi <- min(max_x_lim, mu * step_R)
  while (x_hi < max_x_lim && eval_log_upper(x_hi) > -35) {
    x_lo <- x_hi
    x_hi <- min(max_x_lim, x_hi * step_R)
  }
  lo_u <- log(x_lo); hi_u <- log(x_hi)
  if (eval_log_upper(x_hi) <= -35) {
    for (b_it in 1:5) {
      mid_u <- 0.5 * (lo_u + hi_u)
      if (eval_log_upper(exp(mid_u)) > -35) lo_u <- mid_u else hi_u <- mid_u
    }
  }
  xR0 <- exp(0.5 * (lo_u + hi_u))
  
  u_mu <- log(mu)
  u_L0 <- log(xL0)
  u_R0 <- log(xR0)
  
  p_R <- min(3.0, max(1.2, log(log(1 + 3 * sigma / mu) / max(1e-4, u_R0 - u_mu)) / log(0.25)))
  p_L <- min(3.0, max(1.2, log(log(1 + 3 * min(0.3 * mu, sigma) / mu) / max(1e-4, u_mu - u_L0)) / log(0.25)))
  
  fit_L <- build_adaptive_log_spline(u_L0, u_mu, eval_log_lower, p_exp = p_L,
                                     n_init = 51L, tol = tol,
                                     from_left = TRUE, increasing = TRUE)
  fit_R <- build_adaptive_log_spline(u_mu, u_R0, eval_log_upper, p_exp = p_R,
                                     n_init = 51L, tol = tol,
                                     from_left = FALSE, increasing = FALSE)
  
  # Share up to 2 interior knots across u_mu to lock value and 1st derivative at mu
  nL <- length(fit_L$u)
  nR <- length(fit_R$u)
  u0_ext <- if (nR >= 2L) c(fit_L$u, fit_R$u[2:min(3L, nR)]) else fit_L$u
  y0_ext <- if (nR >= 2L) c(fit_L$y, log(-expm1(fit_R$y[2:min(3L, nR)]))) else fit_L$y
  clean0 <- filter_strict_monotonic(u0_ext, y0_ext, increasing = TRUE)
  
  u1_ext <- if (nL >= 2L) c(fit_L$u[max(1L, nL - 2L):(nL - 1L)], fit_R$u) else fit_R$u
  y1_ext <- if (nL >= 2L) c(log(-expm1(fit_L$y[max(1L, nL - 2L):(nL - 1L)])), fit_R$y) else fit_R$y
  clean1 <- filter_strict_monotonic(u1_ext, y1_ext, increasing = FALSE)
  
  p0 <- make_clamped_log_spline(clean0$u, clean0$y, increasing = TRUE)
  p1 <- make_clamped_log_spline(clean1$u, clean1$y, increasing = FALSE)
  neglogpmu <- -p0(u_mu)
  
  # Build inverse quantile splines q0 and q1 combining adaptive knots + uniform grid
  x00 <- sort(unique(c(clean0$u, seq(min(clean0$u), u_mu, length.out = 1001L))))
  x11 <- sort(unique(c(clean1$u, seq(u_mu, max(clean1$u), length.out = 1001L))))
  y00 <- -p0(x00)
  y11 <- -p1(x11)
  keep00 <- c(TRUE, diff(cummin(y00)) < 0)
  keep11 <- c(TRUE, diff(cummax(y11)) > 0)
  q0 <- make_clamped_log_spline(rev(y00[keep00]), rev(x00[keep00]), increasing = FALSE)
  q1 <- make_clamped_log_spline(y11[keep11], x11[keep11], increasing = TRUE)
  
  # 1-step Newton polish helpers for 1e-15 quantile inversion accuracy
  polish_q0 <- function(neg_lp) {
    u <- q0(neg_lp)
    f <- p0(u) + neg_lp
    df <- p0(u, deriv = 1L)
    u - f / pmax(1e-12, df)
  }
  polish_q1 <- function(neg_lp) {
    u <- q1(neg_lp)
    f <- p1(u) + neg_lp
    df <- p1(u, deriv = 1L)
    u - f / pmin(-1e-12, df)
  }
  
  dsumgamma_sp <- function(x, log = FALSE) {
    out <- numeric(length(x))
    is_na <- is.na(x)
    if (any(is_na)) out[is_na] <- NA_real_
    
    non_pos <- !is_na & (x <= 0 | !is.finite(x))
    if (any(non_pos)) out[non_pos] <- if (log) -Inf else 0.0
    
    pos <- !is_na & !non_pos
    if (any(pos)) {
      xp <- x[pos]
      il <- which(xp < mu)
      dp <- numeric(length(xp))
      if (length(il)) {
        lxi <- log(xp[il])
        dp[il] <- if (log) log(p0(lxi, 1L)) - lxi + p0(lxi) else p0(lxi, 1L) * exp(p0(lxi) - lxi)
        if (length(il) < length(xp)) {
          lxni <- log(xp[-il])
          dp[-il] <- if (log) log(-p1(lxni, 1L)) - lxni + p1(lxni) else -p1(lxni, 1L) * exp(p1(lxni) - lxni)
        }
      } else {
        lx <- log(xp)
        dp <- if (log) log(-p1(lx, 1L)) - lx + p1(lx) else -p1(lx, 1L) * exp(p1(lx) - lx)
      }
      out[pos] <- dp
    }
    out
  }
  
  psumgamma_sp <- function(q, lower.tail = TRUE, log.p = FALSE) {
    out <- numeric(length(q))
    is_na <- is.na(q)
    if (any(is_na)) out[is_na] <- NA_real_
    
    le0 <- !is_na & (q <= 0)
    if (any(le0)) {
      pv <- if (lower.tail) 0.0 else 1.0
      out[le0] <- if (log.p) log(pv) else pv
    }
    inf_pos <- !is_na & (q == Inf)
    if (any(inf_pos)) {
      pv <- if (lower.tail) 1.0 else 0.0
      out[inf_pos] <- if (log.p) log(pv) else pv
    }
    
    pos <- !is_na & !le0 & !inf_pos
    if (any(pos)) {
      qp <- q[pos]
      i <- which(qp < mu)
      pp <- numeric(length(qp))
      if (lower.tail) {
        if (log.p) {
          if (length(i)) {
            pp[i] <- p0(log(qp[i]))
            if (length(i) < length(qp)) pp[-i] <- log(-expm1(p1(log(qp[-i]))))
          } else pp <- log(-expm1(p1(log(qp))))
        } else {
          if (length(i)) {
            pp[i] <- exp(p0(log(qp[i])))
            if (length(i) < length(qp)) pp[-i] <- -expm1(p1(log(qp[-i])))
          } else pp <- -expm1(p1(log(qp)))
        }
      } else {
        if (log.p) {
          if (length(i)) {
            pp[i] <- log(-expm1(p0(log(qp[i]))))
            if (length(i) < length(qp)) pp[-i] <- p1(log(qp[-i]))
          } else pp <- p1(log(qp))
        } else {
          if (length(i)) {
            pp[i] <- -expm1(p0(log(qp[i])))
            if (length(i) < length(qp)) pp[-i] <- exp(p1(log(qp[-i])))
          } else pp <- exp(p1(log(qp)))
        }
      }
      out[pos] <- pp
    }
    out
  }
  
  qsumgamma_sp <- function(p, lower.tail = TRUE, log.p = FALSE) {
    out <- numeric(length(p))
    is_na <- is.na(p)
    if (any(is_na)) out[is_na] <- NA_real_
    
    if (log.p) {
      bad <- !is_na & (p > 0)
      is_zero_prob <- !is_na & (p == -Inf)
      is_one_prob  <- !is_na & (p == 0)
    } else {
      bad <- !is_na & (p < 0 | p > 1)
      is_zero_prob <- !is_na & (p == 0)
      is_one_prob  <- !is_na & (p == 1)
    }
    
    if (any(bad)) {
      warning("NaNs produced")
      out[bad] <- NaN
    }
    if (any(is_zero_prob)) out[is_zero_prob] <- if (lower.tail) 0.0 else Inf
    if (any(is_one_prob))  out[is_one_prob]  <- if (lower.tail) Inf else 0.0
    
    valid <- !is_na & !bad & !is_zero_prob & !is_one_prob
    if (any(valid)) {
      pv <- p[valid]
      qv <- numeric(length(pv))
      if (lower.tail) {
        if (log.p) {
          i <- which(pv < -neglogpmu)
          if (length(i)) {
            qv[i] <- exp(polish_q0(-pv[i]))
            if (length(i) < length(pv)) qv[-i] <- exp(polish_q1(-log(-expm1(pv[-i]))))
          } else qv <- exp(polish_q1(-log(-expm1(pv))))
        } else {
          i <- which(pv < exp(-neglogpmu))
          if (length(i)) {
            qv[i] <- exp(polish_q0(-log(pv[i])))
            if (length(i) < length(pv)) qv[-i] <- exp(polish_q1(-log1p(-pv[-i])))
          } else qv <- exp(polish_q1(-log1p(-pv)))
        }
      } else {
        if (log.p) {
          i <- which(pv > log1p(-exp(-neglogpmu)))
          if (length(i)) {
            qv[i] <- exp(polish_q0(-log(-expm1(pv[i]))))
            if (length(i) < length(pv)) qv[-i] <- exp(polish_q1(-pv[-i]))
          } else qv <- exp(polish_q1(-pv))
        } else {
          i <- which(pv > -expm1(-neglogpmu))
          if (length(i)) {
            qv[i] <- exp(polish_q0(-log1p(-pv[i])))
            if (length(i) < length(pv)) qv[-i] <- exp(polish_q1(-log(pv[-i])))
          } else qv <- exp(polish_q1(-log(pv)))
        }
      }
      out[valid] <- qv
    }
    out
  }
  
  rsumgamma_sp <- function(n) {
    r <- rexp(n)
    i <- which(r > neglogpmu)
    if (length(i)) {
      if (length(i) < length(r)) {
        x <- numeric(length(r))
        x[i] <- exp(q0(r[i]))
        x[-i] <- exp(q1(-log(-expm1(-r[-i]))))
        x
      } else exp(q0(r))
    } else exp(q1(-log(-expm1(-r))))
  }
  
  n_evals <- c(left = fit_L$n_evals, right = fit_R$n_evals)
  bds <- c(xL0 = xL0, mu = mu, xR0 = xR0)
  
  rm(list = setdiff(ls(), c("p0", "p1", "q0", "q1", "mu", "neglogpmu",
                            "dsumgamma_sp", "psumgamma_sp", "qsumgamma_sp", "rsumgamma_sp",
                            "polish_q0", "polish_q1",
                            "k", "crossed", "bds", "n_evals")))
  
  out_list <- list(
    dsumgamma = dsumgamma_sp,
    psumgamma = psumgamma_sp,
    qsumgamma = qsumgamma_sp,
    rsumgamma = rsumgamma_sp
  )
  attr(out_list, "k") <- k
  attr(out_list, "crossed") <- crossed
  attr(out_list, "bounds") <- bds
  attr(out_list, "n_knots") <- n_evals
  attr(out_list, "method") <- "spline"
  class(out_list) <- "sumgamma_dist"
  out_list
}

#' Print Method for \code{sumgamma_dist} Objects
#'
#' @param x An object of class \code{"sumgamma_dist"} returned by
#'   \code{\link{fsumgamma}}.
#' @param ... Additional arguments (unused).
#' @return Invisibly returns \code{x}.
#' @export
print.sumgamma_dist <- function(x, ...) {
  meth <- attr(x, "method")
  if (is.null(meth)) meth <- "exact"
  cat("Gamma-Sum Distribution Object (class 'sumgamma_dist')\n")
  cat(sprintf("  Method  : %s\n", meth))
  if (!is.null(attr(x, "k")) && !is.na(attr(x, "k"))) {
    cat(sprintf("  FFT k   : %d (2^%d)\n", attr(x, "k"), as.integer(log2(attr(x, "k")))))
  }
  if (!is.null(attr(x, "bounds"))) {
    bds <- attr(x, "bounds")
    cat(sprintf("  Support : [%.4g, %.4g] (mean = %.4g)\n",
                bds[["xL0"]], bds[["xR0"]], bds[["mu"]]))
  }
  if (!is.null(attr(x, "n_knots"))) {
    nk <- attr(x, "n_knots")
    cat(sprintf("  Knots   : %d left, %d right\n", nk[["left"]], nk[["right"]]))
  }
  cat("  Closures: $dsumgamma, $psumgamma, $qsumgamma, $rsumgamma\n")
  invisible(x)
}
