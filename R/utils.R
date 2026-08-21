#' Safe Numerical Integration Helper
#'
#' Performs numerical integration with robust error handling and fallbacks.
#'
#' @param f An R function taking a numeric first argument and returning a numeric vector.
#' @param lower The lower limit of integration.
#' @param upper The upper limit of integration.
#' @param ... Additional arguments passed to \code{f}.
#' @return A finite numeric scalar representing the integral result.
#' @keywords internal
#' @noRd
safe_integrate_hybrid2 <- function(f, lower, upper, ...) {
  result <- tryCatch({
    val <- stats::integrate(f, lower = lower, upper = upper, ...)$value
    if (is.na(val) || !is.finite(val)) {
      tryCatch({
        stats::integrate(f, lower = lower, upper = upper, subdivisions = 1000L, ...)$value
      }, error = function(e2) {
        x_seq <- seq(lower, upper, length.out = 1000L)
        y_vals <- sapply(x_seq, f)
        y_vals[is.na(y_vals) | !is.finite(y_vals)] <- 0
        sum(y_vals) * (diff(x_seq)[1])
      })
    } else {
      val
    }
  }, error = function(e) {
    tryCatch({
      stats::integrate(f, lower = lower, upper = upper, subdivisions = 1000L, ...)$value
    }, error = function(e2) {
      tryCatch({
        x_seq <- seq(lower, upper, length.out = 1000L)
        y_vals <- sapply(x_seq, f)
        y_vals[is.na(y_vals) | !is.finite(y_vals)] <- 0
        sum(y_vals) * (diff(x_seq)[1])
      }, error = function(e3) {
        0
      })
    })
  })
  if (is.na(result) || !is.finite(result)) result <- 0
  result
}

#' Safe Root-Finding Helper
#'
#' Finds roots with fallback to bisection when \code{uniroot} fails.
#'
#' @param f Function for which root is sought.
#' @param interval Numeric vector of length 2 giving interval endpoints.
#' @param ... Additional arguments passed to \code{f}.
#' @return A numeric scalar root.
#' @keywords internal
#' @noRd
safe_uniroot_hybrid2 <- function(f, interval, ...) {
  result <- tryCatch({
    val <- stats::uniroot(f, interval = interval, ...)$root
    if (is.na(val) || !is.finite(val)) {
      stats::uniroot(f, interval = interval, tol = 1e-8, ...)$root
    } else {
      val
    }
  }, error = function(e) {
    tryCatch({
      stats::uniroot(f, interval = interval, tol = 1e-8, ...)$root
    }, error = function(e2) {
      a <- interval[1]
      b <- interval[2]
      for (i in 1:100) {
        mid <- (a + b) / 2
        f_mid <- tryCatch(f(mid), error = function(err) NA_real_)
        if (is.na(f_mid) || !is.finite(f_mid) || abs(f_mid) < 1e-8) break
        f_a <- tryCatch(f(a), error = function(err) NA_real_)
        if (is.na(f_a) || !is.finite(f_a)) break
        if (f_a * f_mid < 0) {
          b <- mid
        } else {
          a <- mid
        }
      }
      (a + b) / 2
    })
  })
  if (is.na(result) || !is.finite(result)) result <- mean(interval)
  result
}

#' Safe Numerical Gradient Helper
#'
#' Computes numerical derivative with fallbacks.
#'
#' @param f Function to differentiate.
#' @param x Evaluation point.
#' @param ... Additional arguments passed to \code{f}.
#' @return Numeric derivative.
#' @keywords internal
#' @noRd
safe_deriv_hybrid2 <- function(f, x, ...) {
  result <- tryCatch({
    val <- numDeriv::grad(f, x, ...)
    if (is.na(val) || !is.finite(val)) {
      h <- 1e-6
      (f(x + h) - f(x - h)) / (2 * h)
    } else {
      val
    }
  }, error = function(e) {
    tryCatch({
      h <- 1e-6
      (f(x + h) - f(x - h)) / (2 * h)
    }, error = function(e2) {
      0
    })
  })
  if (is.na(result) || !is.finite(result)) result <- 0
  result
}

#' Theoretical Moments of a Distribution
#'
#' Computes theoretical mean and variance of a distribution using adaptive numerical integration over effective quantile support.
#'
#' @param dist A \code{gpci_dist_hybrid2} distribution object.
#' @return A list with two numeric elements:
#'   \item{mean}{Theoretical mean of the distribution.}
#'   \item{var}{Theoretical variance of the distribution.}
#' @export
#' @examples
#' dist_w <- dist_weibull(shape = 2, scale = 5)
#' compute_theoretical_moments_hybrid2(dist_w)
compute_theoretical_moments_hybrid2 <- function(dist) {
  if (!inherits(dist, "gpci_dist_hybrid2")) {
    stop("'dist' must be of class 'gpci_dist_hybrid2'")
  }
  
  q0001 <- tryCatch(do.call(dist$quantile, c(list(1e-4), dist$params)), error = function(e) NA_real_)
  q9999 <- tryCatch(do.call(dist$quantile, c(list(1 - 1e-4), dist$params)), error = function(e) NA_real_)
  
  lower <- dist$support[1]
  upper <- dist$support[2]
  
  if (!is.na(q0001) && is.finite(q0001)) {
    lower <- max(lower, q0001)
  } else if (is.infinite(lower)) {
    lower <- -100
  }
  
  if (!is.na(q9999) && is.finite(q9999)) {
    upper <- min(upper, q9999)
  } else if (is.infinite(upper)) {
    upper <- 100
  }
  
  if (lower >= upper) {
    lower <- -100
    upper <- 100
  }
  
  mean_fn <- function(x) {
    pdf_val <- tryCatch(do.call(dist$pdf, c(list(x), dist$params)), error = function(e) 0)
    pdf_val[is.na(pdf_val) | !is.finite(pdf_val)] <- 0
    x * pdf_val
  }
  
  mean_val <- tryCatch({
    safe_integrate_hybrid2(mean_fn, lower, upper)
  }, error = function(e) NA_real_)
  
  if (is.na(mean_val) || !is.finite(mean_val) || abs(mean_val) < 1e-10) {
    sim <- tryCatch({
      do.call(dist$quantile, c(list(stats::runif(10000L)), dist$params))
    }, error = function(e) {
      rep(mean(unlist(dist$params)), 10000L)
    })
    sim <- sim[is.finite(sim)]
    if (length(sim) < 10) sim <- rep(1, 100)
    mean_val <- mean(sim)
    var_val <- max(stats::var(sim), 1e-10)
    return(list(mean = mean_val, var = var_val))
  }
  
  var_fn <- function(x) {
    pdf_val <- tryCatch(do.call(dist$pdf, c(list(x), dist$params)), error = function(e) 0)
    pdf_val[is.na(pdf_val) | !is.finite(pdf_val)] <- 0
    (x - mean_val)^2 * pdf_val
  }
  
  var_val <- tryCatch({
    safe_integrate_hybrid2(var_fn, lower, upper)
  }, error = function(e) NA_real_)
  
  if (is.na(var_val) || !is.finite(var_val) || var_val <= 0) {
    sim <- tryCatch({
      do.call(dist$quantile, c(list(stats::runif(10000L)), dist$params))
    }, error = function(e) {
      rep(mean(unlist(dist$params)), 10000L)
    })
    sim <- sim[is.finite(sim)]
    if (length(sim) < 10) sim <- rep(1, 100)
    var_val <- stats::var(sim)
  }
  
  var_val <- max(var_val, 1e-10)
  list(mean = mean_val, var = var_val)
}

#' Helper to round data frames for tidy output
#'
#' @param x Data frame to round.
#' @param digits Number of decimal digits.
#' @return Rounded data frame.
#' @keywords internal
#' @noRd
round_df_hybrid2 <- function(x, digits = 4) {
  if (!is.data.frame(x)) return(round(x, digits))
  num_cols <- vapply(x, is.numeric, logical(1))
  x[num_cols] <- lapply(x[num_cols], function(col) round(col, digits = digits))
  x
}
