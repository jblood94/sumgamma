# =============================================================================
# File: R/spline_utils.R
# Package: sumgamma
# Description:
#   Internal utilities for Leave-Half-Out (Richardson) adaptive Hyman spline
#   construction and C1-clamped asymptotic log-linear tail extrapolation.
# =============================================================================

#' @useDynLib sumgamma, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom stats splinefun dgamma pgamma qgamma rgamma rexp runif uniroot
NULL

# -----------------------------------------------------------------------------
# filter_strict_monotonic:
#   Extracts the finite subset of (u, y) in (-300, 0) that is strictly
#   increasing (for log-CDF) or strictly decreasing (for log-Survival),
#   using running extrema (`cummax` / `cummin`) to guarantee compatibility
#   with `stats::splinefun(..., method = "hyman")`.
# -----------------------------------------------------------------------------
filter_strict_monotonic <- function(u, y, increasing = FALSE) {
  ok <- which(is.finite(u) & is.finite(y) & (y > -300) & (y < 0))
  u_f <- u[ok]
  y_f <- y[ok]
  keep <- if (increasing) {
    c(TRUE, diff(cummax(y_f)) > 0)
  } else {
    c(TRUE, diff(cummin(y_f)) < 0)
  }
  list(u = u_f[keep], y = y_f[keep])
}

# -----------------------------------------------------------------------------
# make_clamped_log_spline:
#   Wraps stats::splinefun(..., method = "hyman") so that:
#     - Inside [u_min, u_max], it evaluates the exact Hyman monotonic cubic spline.
#     - Outside [u_min, u_max], it performs exact C1 linear extrapolation using
#       the strictly monotonic boundary slope, preventing the cubic term
#       d_1 * (u - u_1)^3 from reversing sign and exploding to +Inf in the tails.
# -----------------------------------------------------------------------------
make_clamped_log_spline <- function(u, y, increasing = TRUE) {
  sp <- splinefun(u, y, method = "hyman")
  u_min <- u[1L]
  u_max <- u[length(u)]
  y_min <- y[1L]
  y_max <- y[length(y)]
  
  s_min <- if (increasing) max(1e-12, sp(u_min, deriv = 1L)) else min(-1e-12, sp(u_min, deriv = 1L))
  s_max <- if (increasing) max(1e-12, sp(u_max, deriv = 1L)) else min(-1e-12, sp(u_max, deriv = 1L))
  
  function(x, deriv = 0L) {
    out <- numeric(length(x))
    is_na <- is.na(x)
    if (any(is_na)) out[is_na] <- NA_real_
    
    lo <- !is_na & (x < u_min)
    hi <- !is_na & (x > u_max)
    mid <- !is_na & !lo & !hi
    
    if (any(mid)) out[mid] <- sp(x[mid], deriv = deriv)
    if (deriv == 0L) {
      if (any(lo)) out[lo] <- y_min + s_min * (x[lo] - u_min)
      if (any(hi)) out[hi] <- y_max + s_max * (x[hi] - u_max)
    } else if (deriv == 1L) {
      if (any(lo)) out[lo] <- s_min
      if (any(hi)) out[hi] <- s_max
    } else {
      if (any(lo | hi)) out[lo | hi] <- 0.0
    }
    out
  }
}

# -----------------------------------------------------------------------------
# build_adaptive_log_spline:
#   Constructs a Hyman monotonic cubic spline grid on u = log(x) in [u_min, u_max]
#   with probability-space interpolation error <= tol and zero wasted function
#   evaluations via Leave-Half-Out (Richardson) error estimation.
# -----------------------------------------------------------------------------
build_adaptive_log_spline <- function(u_min, u_max, eval_log_fn, p_exp = 1.5,
                                      n_init = 51L, tol = 8e-13,
                                      from_left = FALSE, increasing = FALSE) {
  if (n_init %% 2L == 0L) n_init <- n_init + 1L
  s <- seq(0, 1, length.out = n_init)
  u <- if (from_left) {
    u_min + (u_max - u_min) * (1 - (1 - s)^p_exp)
  } else {
    u_min + (u_max - u_min) * (s^p_exp)
  }
  y <- eval_log_fn(exp(u))
  
  for (pass in 1:6) {
    clean <- filter_strict_monotonic(u, y, increasing = increasing)
    u_ok <- clean$u
    y_ok <- clean$y
    n_ok <- length(u_ok)
    if (n_ok < 7L) break
    
    idx_even <- seq(1L, n_ok, by = 2L)
    if (idx_even[length(idx_even)] != n_ok) idx_even <- c(idx_even, n_ok)
    idx_odd <- setdiff(seq_len(n_ok), idx_even)
    
    sp_even <- splinefun(u_ok[idx_even], y_ok[idx_even], method = "hyman")
    y_pred_odd <- sp_even(u_ok[idx_odd])
    
    # Richardson / Leave-Half-Out error estimate in probability space (/ 2^4 = 16)
    est_err <- abs(exp(y_pred_odd) - exp(y_ok[idx_odd])) * 0.0625
    if (max(est_err, na.rm = TRUE) <= tol) break
    
    # 3-point max filter grades subdivision factors smoothly across neighbors
    n_odd <- length(est_err)
    err_pad <- c(est_err[1L], est_err, est_err[n_odd])
    err_smooth <- pmax(est_err, err_pad[1:n_odd], err_pad[3:(n_odd + 2L)])
    
    sub_factors <- as.integer(pmin((pass > 2L) * 4 + 4, pmax(1, ceiling((err_smooth / tol)^0.25))))
    if (all(sub_factors <= 1L)) break
    
    which_sub <- which(sub_factors > 1L)
    new_u_list <- vector("list", length(which_sub))
    for (idx_k in seq_along(which_sub)) {
      j <- which_sub[idx_k]
      m_sub <- sub_factors[j]
      i_center <- idx_odd[j]
      u_a <- u_ok[i_center - 1L]
      u_b <- u_ok[i_center]
      u_c <- u_ok[min(n_ok, i_center + 1L)]
      pts1 <- seq(u_a, u_b, length.out = m_sub + 1L)[-c(1L, m_sub + 1L)]
      pts2 <- seq(u_b, u_c, length.out = m_sub + 1L)[-c(1L, m_sub + 1L)]
      new_u_list[[idx_k]] <- c(pts1, pts2)
    }
    new_u <- sort(unique(unlist(new_u_list, use.names = FALSE)))
    
    if (length(new_u)) {
      fi <- findInterval(new_u, u)
      d_left <- ifelse(fi > 0L, new_u - u[pmax(1L, fi)], Inf)
      d_right <- ifelse(fi < length(u), u[pmin(length(u), fi + 1L)] - new_u, Inf)
      new_u <- new_u[pmin(d_left, d_right) > 1e-9]
    }
    if (!length(new_u)) break
    
    new_y <- eval_log_fn(exp(new_u))
    u <- c(u, new_u)
    y <- c(y, new_y)
    o <- order(u)
    u <- u[o]
    y <- y[o]
  }
  
  clean <- filter_strict_monotonic(u, y, increasing = increasing)
  list(u = clean$u, y = clean$y, n_evals = length(u))
}
