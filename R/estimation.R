#' Validate Hybrid Type-II Censored Data Inputs
#'
#' Internal helper to validate inputs for Hybrid Type-II censored lifetime data.
#'
#' @param x Numeric vector of observed failure times.
#' @param r Integer target number of failures.
#' @param tc Positive numeric fixed censoring time.
#' @param n Total sample size at beginning of life test.
#' @return A validated list containing \code{x}, \code{r}, \code{tc}, \code{n}, and \code{t_star}.
#' @keywords internal
#' @noRd
validate_hybrid2_data <- function(x, r, tc, n) {
  if (missing(x) || is.null(x) || length(x) == 0L) {
    stop("'x' must be a non-empty numeric vector of observed failure times.")
  }
  
  if (!is.numeric(x) || any(is.na(x)) || any(!is.finite(x))) {
    stop("'x' must contain only finite numeric values without NA/NaN.")
  }
  
  x_sorted <- sort(as.numeric(x))
  d <- length(x_sorted)
  
  if (missing(r) || is.null(r) || length(r) != 1L || !is.numeric(r) || r < 1L) {
    stop("'r' must be a positive integer scalar specifying the target number of failures.")
  }
  r <- as.integer(r)
  
  if (missing(tc) || is.null(tc) || length(tc) != 1L || !is.numeric(tc) || tc <= 0) {
    stop("'tc' must be a positive numeric scalar specifying the fixed censoring time.")
  }
  tc <- as.numeric(tc)
  
  if (missing(n) || is.null(n) || length(n) != 1L || !is.numeric(n) || n < d || n < r) {
    stop("'n' must be an integer scalar >= length(x) and >= r.")
  }
  n <- as.integer(n)
  
  if (d < r) {
    stop("Under Hybrid Type-II censoring, at least r failures must be observed (length(x) >= r).")
  }
  
  t_star <- max(x_sorted[r], tc)
  
  list(
    x = x_sorted,
    r = r,
    tc = tc,
    n = n,
    d = d,
    t_star = t_star
  )
}

#' Parameter Estimation for Hybrid Type-II Censored Data using MleCensoR
#'
#' Fits process distribution parameters under Hybrid Type-II censored data using
#' the \code{MleCensoR} package (\code{MleCensoR::mle_hybrid_type2}) with robust numerical optimization fallbacks.
#'
#' @param x Numeric vector of observed failure times (sorted in ascending order).
#' @param r Positive integer scalar specifying the target number of failures.
#' @param tc Positive numeric scalar specifying the fixed censoring time.
#' @param n Positive integer scalar specifying the total initial sample size placed on test.
#' @param distribution A \code{gpci_dist_hybrid2} distribution object specifying the target model.
#' @param start Optional named numeric vector or list of starting parameter values. If \code{NULL} (default), uses \code{distribution$params}.
#' @param method Character string specifying optimization method (e.g. \code{"L-BFGS-B"}, \code{"BFGS"}, \code{"Nelder-Mead"}). If \code{NULL} (default), chosen automatically.
#' @param lower Optional numeric vector of lower bounds for parameters under bounded optimization. Defaults to \code{NULL}.
#' @param upper Optional numeric vector of upper bounds for parameters under bounded optimization. Defaults to \code{NULL}.
#' @param ... Additional arguments passed to \code{MleCensoR::mle_hybrid_type2} or \code{stats::optim}.
#' @return A fitted \code{gpci_dist_hybrid2} distribution object with updated parameters and attributes:
#'   \item{vcov}{Asymptotic variance-covariance matrix of estimated parameters.}
#'   \item{se}{Numeric vector of standard errors for estimated parameters.}
#'   \item{std_errs}{Alias for \code{se}.}
#'   \item{loglik}{Scalar log-likelihood value at the optimum.}
#'   \item{vdata}{Validated Hybrid Type-II censoring data summary list.}
#' @importFrom MleCensoR mle_hybrid_type2
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 1)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' fit <- fit_distribution_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = dist_exp)
#' print(fit)
fit_distribution_hybrid2 <- function(x, r, tc, n, distribution, start = NULL,
                                     method = NULL, lower = NULL, upper = NULL, ...) {
  vdata <- validate_hybrid2_data(x = x, r = r, tc = tc, n = n)
  
  if (!inherits(distribution, "gpci_dist_hybrid2")) {
    stop("'distribution' must be of class 'gpci_dist_hybrid2'.")
  }
  
  param_names <- distribution$param_names
  if (is.null(start)) {
    start <- unlist(distribution$params)
  } else {
    start <- unlist(start)
  }
  
  if (length(start) == 0L) {
    return(distribution)
  }
  
  if (is.null(names(start))) {
    names(start) <- param_names
  }
  
  mle_fit <- tryCatch({
    suppressWarnings(
      MleCensoR::mle_hybrid_type2(
        df = distribution$pdf,
        cdf = distribution$cdf,
        x = vdata$x,
        r = vdata$r,
        T0 = vdata$tc,
        n = vdata$n,
        start = start,
        ...
      )
    )
  }, error = function(e) {
    NULL
  })
  
  estimated_params <- NULL
  vcov_mat <- NULL
  loglik_val <- NA_real_
  
  if (!is.null(mle_fit)) {
    if (is.list(mle_fit)) {
      if (!is.null(mle_fit$par)) {
        estimated_params <- mle_fit$par
      } else if (!is.null(mle_fit$estimate)) {
        estimated_params <- mle_fit$estimate
      } else if (!is.null(mle_fit$coefficients)) {
        estimated_params <- mle_fit$coefficients
      }
      if (!is.null(mle_fit$vcov)) {
        vcov_mat <- mle_fit$vcov
      }
      if (!is.null(mle_fit$value)) {
        loglik_val <- -mle_fit$value
      } else if (!is.null(mle_fit$loglik)) {
        loglik_val <- mle_fit$loglik
      }
    } else if (is.numeric(mle_fit) && length(mle_fit) == length(param_names)) {
      estimated_params <- mle_fit
    }
  }
  
  # Fallback optimizer if MleCensoR failed or returned non-finite parameters
  if (is.null(estimated_params) || any(is.na(estimated_params)) || any(!is.finite(estimated_params))) {
    neg_loglik <- function(p) {
      names(p) <- param_names
      p_list <- as.list(p)
      
      pdf_vals <- tryCatch(
        suppressWarnings(do.call(distribution$pdf, c(list(vdata$x), p_list))),
        error = function(e) rep(1e-12, length(vdata$x))
      )
      if (any(is.na(pdf_vals)) || any(!is.finite(pdf_vals))) return(1e12)
      pdf_vals <- pmax(pdf_vals, 1e-12)
      
      sf_val <- tryCatch(
        suppressWarnings(do.call(distribution$sf, c(list(vdata$t_star), p_list))),
        error = function(e) 1e-12
      )
      if (is.na(sf_val) || !is.finite(sf_val)) return(1e12)
      sf_val <- max(min(sf_val, 1 - 1e-12), 1e-12)
      
      n_cens <- vdata$n - vdata$d
      ll <- sum(log(pdf_vals)) + n_cens * log(sf_val)
      if (is.na(ll) || !is.finite(ll)) return(1e12)
      -ll
    }
    
    all_positive <- all(start > 0)
    use_bounded <- (!is.null(lower) || !is.null(upper) || all_positive)
    
    opt_res <- tryCatch({
      if (use_bounded) {
        low_b <- if (!is.null(lower)) lower else rep(1e-5, length(start))
        up_b  <- if (!is.null(upper)) upper else rep(1e5, length(start))
        suppressWarnings(
          stats::optim(
            par = pmax(start, 1e-4),
            fn = neg_loglik,
            method = "L-BFGS-B",
            lower = low_b,
            upper = up_b,
            hessian = TRUE
          )
        )
      } else {
        opt_m <- if (!is.null(method)) method else "Nelder-Mead"
        suppressWarnings(
          stats::optim(par = start, fn = neg_loglik, method = opt_m, hessian = TRUE)
        )
      }
    }, error = function(e) {
      list(par = start, value = neg_loglik(start), hessian = diag(1, length(start)))
    })
    
    estimated_params <- opt_res$par
    loglik_val <- -opt_res$value
    if (!is.null(opt_res$hessian)) {
      vcov_mat <- tryCatch(solve(opt_res$hessian), error = function(e) diag(NA_real_, length(start)))
    }
  }
  
  if (is.null(names(estimated_params))) {
    names(estimated_params) <- param_names
  }
  
  out_params <- as.list(estimated_params)
  
  out_dist <- define_distribution_hybrid2(
    name = distribution$name,
    pdf = distribution$pdf,
    cdf = distribution$cdf,
    sf = distribution$sf,
    quantile = distribution$quantile,
    params = out_params,
    support = distribution$support
  )
  
  se_vec <- if (!is.null(vcov_mat)) sqrt(pmax(diag(vcov_mat), 0)) else rep(0, length(param_names))
  names(se_vec) <- param_names
  
  if (!is.null(vcov_mat)) {
    rownames(vcov_mat) <- param_names
    colnames(vcov_mat) <- param_names
    attr(out_dist, "vcov") <- vcov_mat
  }
  attr(out_dist, "se") <- se_vec
  attr(out_dist, "std_errs") <- se_vec
  attr(out_dist, "loglik") <- loglik_val
  attr(out_dist, "vdata") <- vdata
  
  out_dist
}

#' @rdname fit_distribution_hybrid2
#' @export
gpci_fit_hybrid2_dist <- fit_distribution_hybrid2

#' @rdname fit_distribution_hybrid2
#' @export
fit_hybrid2 <- fit_distribution_hybrid2
