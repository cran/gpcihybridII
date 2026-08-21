#' Compute Process Capability Indices under Hybrid Type-II Censored Data
#'
#' Computes classical and generalized Process Capability Indices (GPCIs) under
#' Hybrid Type-II censored lifetime data.
#'
#' @param x Numeric vector of observed failure times. Can be \code{NULL} (default) if distribution parameters are already estimated or fixed.
#' @param r Positive integer target number of failures. Can be \code{NULL} (default) if not fitting raw data.
#' @param tc Positive numeric fixed censoring time. Can be \code{NULL} (default) if not fitting raw data.
#' @param n Positive integer total sample size placed on test. Can be \code{NULL} (default) if not fitting raw data.
#' @param distribution A \code{gpci_dist_hybrid2} distribution object.
#' @param USL Numeric Upper Specification Limit. Must satisfy \code{USL > LSL}.
#' @param LSL Numeric Lower Specification Limit. Must satisfy \code{LSL < USL}.
#' @param target Numeric process target. Defaults to \code{(USL + LSL) / 2}.
#' @param indices Character vector of capability indices to compute. Choices include:
#'   \code{"Cpy"}, \code{"Spmk"}, \code{"CpTk"}, \code{"Cpc"}, \code{"CNpmc"}, \code{"CNpmkc"}, \code{"CNpk"},
#'   \code{"Cp"}, \code{"Cpk"}, \code{"Cpu"}, \code{"Cpl"}, \code{"Cpm"}, \code{"Cpmk"}, \code{"Cp_uv"},
#'   \code{"Cp_q"}, \code{"Cpk_q"}, \code{"Cpu_q"}, \code{"Cpl_q"}, \code{"Cpm_q"}, \code{"Cpmk_q"}, \code{"CNp_uv"}.
#' @param u Non-negative numeric weight parameter \code{u} for the generalized \code{Cp(u, v)} family. Defaults to 1.
#' @param v Non-negative numeric weight parameter \code{v} for the generalized \code{Cp(u, v)} family. Defaults to 1.
#' @param mode Character string specifying mode of computation: \code{"moments"} (default; uses mean and variance) or \code{"quantile"} (uses robust quantiles).
#' @param fit Logical scalar. If \code{TRUE} (default) and \code{x} is supplied, distribution parameters are estimated under Hybrid Type-II censoring. If \code{FALSE}, parameters in \code{distribution} are used directly without fitting.
#' @param start Optional named list or numeric vector of starting parameter values for MLE. Defaults to \code{NULL}.
#' @param C0 Non-negative numeric coefficient for the tolerance cost function in \code{CNpmc} and \code{CNpmkc}. Defaults to 1.
#' @param C1 Non-negative numeric coefficient for the tolerance cost function in \code{CNpmc} and \code{CNpmkc}. Defaults to 0.
#' @param C2 Non-negative numeric coefficient for the tolerance cost function in \code{CNpmc} and \code{CNpmkc}. Defaults to 1.
#' @param tolerance_t Positive numeric process tolerance \code{t} for the tolerance cost function. Defaults to \code{USL - LSL}.
#' @param P0 Desirable process yield for \code{Cpc} and \code{Cpy}. Defaults to 0.9973002.
#' @param LDL Lower Desired Limit for \code{CpTk}. Defaults to \code{LSL}.
#' @param UDL Upper Desired Limit for \code{CpTk}. Defaults to \code{USL}.
#' @param ... Additional arguments passed to \code{\link{fit_distribution_hybrid2}}.
#' @return An S3 object of class \code{"gpcifit_hybrid2"} containing:
#'   \item{x}{Observed failure times.}
#'   \item{r}{Target number of failures.}
#'   \item{tc}{Fixed censoring time.}
#'   \item{n}{Total sample size.}
#'   \item{distribution}{Fitted or supplied \code{gpci_dist_hybrid2} distribution object.}
#'   \item{USL}{Upper Specification Limit.}
#'   \item{LSL}{Lower Specification Limit.}
#'   \item{target}{Target value.}
#'   \item{indices}{Character vector of requested capability index names.}
#'   \item{estimates}{Named numeric vector of capability index point estimates.}
#'   \item{p_hat}{Expected process non-conformance proportion.}
#'   \item{mode}{Computation mode used (\code{"moments"} or \code{"quantile"}).}
#'   \item{options}{List of calculation options and parameters used.}
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 1)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' res <- capability_hybrid2(
#'   x = x, r = 3, tc = 1.0, n = 10,
#'   distribution = dist_exp,
#'   USL = 3, LSL = 0, target = 1.5,
#'   indices = c("Cpy", "Spmk", "CpTk", "Cpc", "CNpmc", "CNpmkc", "Cp", "Cpk", "Cpm", "Cpmk")
#' )
#' print(res)
capability_hybrid2 <- function(x = NULL, r = NULL, tc = NULL, n = NULL,
                               distribution, USL, LSL, target = (USL + LSL)/2,
                               indices = c("Cpy", "Spmk", "CpTk", "Cpc", "CNpmc", "CNpmkc", "CNpk", "Cp", "Cpk", "Cpm", "Cpmk"),
                               u = 1, v = 1, mode = c("moments", "quantile"),
                               fit = TRUE, start = NULL,
                               C0 = 1, C1 = 0, C2 = 1, tolerance_t = USL - LSL,
                               P0 = 0.9973002, LDL = LSL, UDL = USL, ...) {
  mode <- match.arg(mode)
  
  if (!inherits(distribution, "gpci_dist_hybrid2")) {
    stop("'distribution' must be of class 'gpci_dist_hybrid2'.")
  }
  
  if (missing(USL) || missing(LSL)) {
    stop("Both 'USL' and 'LSL' specification limits must be specified.")
  }
  
  if (LSL >= USL) {
    stop("'LSL' must be strictly less than 'USL'.")
  }
  
  if (LSL < distribution$support[1] || USL > distribution$support[2]) {
    warning("Specification limits exceed the declared support of the distribution.")
  }
  
  dist_fitted <- distribution
  if (fit && !is.null(x) && !is.null(r) && !is.null(tc) && !is.null(n)) {
    dist_fitted <- fit_distribution_hybrid2(
      x = x, r = r, tc = tc, n = n,
      distribution = distribution, start = start, ...
    )
  }
  
  moments <- compute_theoretical_moments_hybrid2(dist_fitted)
  mu <- moments$mean
  sigma <- sqrt(max(moments$var, 1e-10))
  
  if (is.na(mu) || !is.finite(mu)) mu <- mean(unlist(dist_fitted$params))
  if (is.na(sigma) || !is.finite(sigma) || sigma <= 0) sigma <- 1
  
  q_00135 <- tryCatch(do.call(dist_fitted$quantile, c(list(0.00135), dist_fitted$params)), error = function(e) mu - 3 * sigma)
  q_05    <- tryCatch(do.call(dist_fitted$quantile, c(list(0.5), dist_fitted$params)), error = function(e) mu)
  q_99865 <- tryCatch(do.call(dist_fitted$quantile, c(list(0.99865), dist_fitted$params)), error = function(e) mu + 3 * sigma)
  
  if (is.na(q_00135) || !is.finite(q_00135)) q_00135 <- mu - 3 * sigma
  if (is.na(q_05) || !is.finite(q_05)) q_05 <- mu
  if (is.na(q_99865) || !is.finite(q_99865)) q_99865 <- mu + 3 * sigma
  
  d <- (USL - LSL) / 2
  M_mid <- (USL + LSL) / 2
  
  CM_t <- C0 + C1 * exp(-C2 * tolerance_t)
  if (is.na(CM_t) || !is.finite(CM_t) || CM_t < 0) CM_t <- 1
  
  F_USL <- tryCatch(do.call(dist_fitted$cdf, c(list(USL), dist_fitted$params)), error = function(e) 0.99)
  F_LSL <- tryCatch(do.call(dist_fitted$cdf, c(list(LSL), dist_fitted$params)), error = function(e) 0.01)
  
  F_USL <- max(0, min(1, ifelse(is.finite(F_USL), F_USL, 0.99)))
  F_LSL <- max(0, min(1, ifelse(is.finite(F_LSL), F_LSL, 0.01)))
  
  yield <- max(1e-12, min(1 - 1e-12, F_USL - F_LSL))
  p_hat <- 1 - yield
  
  mu_mode <- if (mode == "moments") mu else q_05
  sigma_mode <- if (mode == "moments") sigma else max((q_99865 - q_00135) / 6, 1e-10)
  if (is.na(sigma_mode) || !is.finite(sigma_mode) || sigma_mode <= 0) sigma_mode <- sigma
  
  estimates <- numeric(0)
  
  for (idx in indices) {
    val <- tryCatch(switch(idx,
      "Cpy" = yield / P0,
      "Cp" = d / (3 * sigma_mode),
      "Cpk" = min(USL - mu_mode, mu_mode - LSL) / (3 * sigma_mode),
      "Cpu" = (USL - mu_mode) / (3 * sigma_mode),
      "Cpl" = (mu_mode - LSL) / (3 * sigma_mode),
      "Cpm" = d / (3 * sqrt(max(sigma_mode^2 + (mu_mode - target)^2, 1e-10))),
      "Cpmk" = min(USL - mu_mode, mu_mode - LSL) / (3 * sqrt(max(sigma_mode^2 + (mu_mode - target)^2, 1e-10))),
      "Cp_uv" = (d - u * abs(mu_mode - M_mid)) / (3 * sqrt(max(sigma_mode^2 + v * (mu_mode - target)^2, 1e-10))),
      
      # Quantile analogs
      "Cp_q" = (USL - LSL) / max(q_99865 - q_00135, 1e-10),
      "Cpl_q" = (q_05 - LSL) / max(q_05 - q_00135, 1e-10),
      "Cpu_q" = (USL - q_05) / max(q_99865 - q_05, 1e-10),
      "Cpk_q" = min((USL - q_05) / max(q_99865 - q_05, 1e-10), (q_05 - LSL) / max(q_05 - q_00135, 1e-10)),
      "CNpk" = (d - abs(q_05 - M_mid)) / max((q_99865 - q_00135) / 2, 1e-10),
      "CNp_uv" = (d - u * abs(q_05 - M_mid)) / (3 * sqrt(max(((q_99865 - q_00135) / 6)^2 + v * (q_05 - target)^2, 1e-10))),
      "Cpm_q" = (USL - LSL) / (6 * sqrt(max(((q_99865 - q_00135) / 6)^2 + (q_05 - target)^2, 1e-10))),
      "Cpmk_q" = (d - abs(q_05 - M_mid)) / (3 * sqrt(max(((q_99865 - q_00135) / 6)^2 + (q_05 - target)^2, 1e-10))),
      
      # Generalized indices from literature
      "CpTk" = {
        F_T <- tryCatch(do.call(dist_fitted$cdf, c(list(target), dist_fitted$params)), error = function(e) 0.5)
        alpha1 <- tryCatch(do.call(dist_fitted$cdf, c(list(LDL), dist_fitted$params)), error = function(e) 0.01)
        alpha2 <- 1 - tryCatch(do.call(dist_fitted$cdf, c(list(UDL), dist_fitted$params)), error = function(e) 0.99)
        
        den2 <- 0.5 - alpha2
        den1 <- 0.5 - alpha1
        term2 <- if (den2 > 1e-10) (F_USL - F_T) / den2 else 10
        term1 <- if (den1 > 1e-10) (F_T - F_LSL) / den1 else 10
        min(term2, term1)
      },
      "Spmk" = {
        val_inside <- max(1e-9, min(1 - 1e-9, (1 + F_USL - F_LSL) / 2))
        qnorm_val <- tryCatch(stats::qnorm(val_inside), error = function(e) 0)
        qnorm_val / (3 * sqrt(max(1 + ((mu - target) / sigma)^2, 1e-10)))
      },
      "Cpc" = {
        if (yield >= 1) 10 else (1 - P0) / max(1e-9, 1 - yield)
      },
      "CNpmc" = {
        (USL - LSL) / (6 * sqrt(max(((q_99865 - q_00135) / 6)^2 + (q_05 - target)^2 + CM_t, 1e-10)))
      },
      "CNpmkc" = {
        psi <- sqrt(max(((q_99865 - q_00135) / 6)^2 + (q_05 - target)^2, 1e-10))
        cn_u <- (USL - M_mid) / (3 * sqrt(max(psi^2 + CM_t, 1e-10)))
        cn_l <- (M_mid - LSL) / (3 * sqrt(max(psi^2 + CM_t, 1e-10)))
        min(cn_u, cn_l)
      },
      0
    ), error = function(e) 0)
    
    if (is.na(val) || !is.finite(val)) val <- 0
    estimates[idx] <- val
  }
  
  structure(
    list(
      x = x,
      r = r,
      tc = tc,
      n = n,
      distribution = dist_fitted,
      USL = USL,
      LSL = LSL,
      target = target,
      indices = indices,
      estimates = estimates,
      p_hat = p_hat,
      mode = mode,
      options = list(
        u = u, v = v, C0 = C0, C1 = C1, C2 = C2,
        tolerance_t = tolerance_t, P0 = P0, LDL = LDL, UDL = UDL
      )
    ),
    class = "gpcifit_hybrid2"
  )
}

#' @rdname capability_hybrid2
#' @export
gpci_fit_hybrid2 <- capability_hybrid2

#' @rdname capability_hybrid2
#' @export
capability <- capability_hybrid2

#' Extract a Specific Capability Index
#'
#' @param fit A \code{gpcifit_hybrid2} object.
#' @param index Name of the capability index to retrieve or compute.
#' @return Numeric scalar value of the index.
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 1)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = dist_exp, USL = 3, LSL = 0)
#' gpci_index_hybrid2(fit, "Cpy")
gpci_index_hybrid2 <- function(fit, index) {
  if (!inherits(fit, "gpcifit_hybrid2")) stop("'fit' must be of class 'gpcifit_hybrid2'")
  if (index %in% names(fit$estimates)) {
    return(fit$estimates[[index]])
  }
  cap <- capability_hybrid2(
    x = fit$x, r = fit$r, tc = fit$tc, n = fit$n,
    distribution = fit$distribution,
    USL = fit$USL, LSL = fit$LSL, target = fit$target,
    indices = index, u = fit$options$u, v = fit$options$v,
    mode = fit$mode, fit = FALSE,
    C0 = fit$options$C0, C1 = fit$options$C1, C2 = fit$options$C2,
    tolerance_t = fit$options$tolerance_t, P0 = fit$options$P0,
    LDL = fit$options$LDL, UDL = fit$options$UDL
  )
  cap$estimates[[index]]
}

#' Print Method for gpcifit_hybrid2
#'
#' @param x An object of class \code{gpcifit_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpcifit_hybrid2 <- function(x, ...) {
  cat("--- Process Capability Analysis (Hybrid Type-II Censored Data) ---\n")
  cat("Distribution: ", x$distribution$name, "\n")
  cat("Parameters:   ", paste(names(x$distribution$params), "=", round(unlist(x$distribution$params), 4), collapse = ", "), "\n")
  if (!is.null(x$n)) {
    cat("Hybrid Scheme: n =", x$n, ", r =", x$r, ", tc =", x$tc, ", failures =", length(x$x), "\n")
  }
  cat("Spec Limits:  LSL =", x$LSL, ", USL =", x$USL, ", Target =", x$target, "\n")
  cat("Mode:         ", x$mode, "\n")
  cat("Expected Nonconforming (p_hat): ", round(x$p_hat * 100, 4), "%\n\n")
  cat("Point Estimates of Capability Indices:\n")
  print(round(x$estimates, 4))
  invisible(x)
}

#' Summary Method for gpcifit_hybrid2
#'
#' @param object An object of class \code{gpcifit_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpcifit_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}

#' Coef Method for gpcifit_hybrid2
#'
#' Extract point estimates of capability indices or fitted distribution parameters.
#'
#' @param object An object of class \code{gpcifit_hybrid2}.
#' @param what Character string: \code{"indices"} (default) or \code{"parameters"}.
#' @param ... Additional arguments.
#' @return Named numeric vector of indices or parameters.
#' @export
coef.gpcifit_hybrid2 <- function(object, what = c("indices", "parameters"), ...) {
  what <- match.arg(what)
  if (what == "indices") {
    object$estimates
  } else {
    unlist(object$distribution$params)
  }
}

#' Vcov Method for gpcifit_hybrid2
#'
#' Extract asymptotic variance-covariance matrix of fitted distribution parameters.
#'
#' @param object An object of class \code{gpcifit_hybrid2}.
#' @param ... Additional arguments.
#' @return Variance-covariance matrix.
#' @export
vcov.gpcifit_hybrid2 <- function(object, ...) {
  v <- attr(object$distribution, "vcov")
  if (is.null(v)) {
    warning("Variance-covariance matrix not available for this fit.")
    return(NULL)
  }
  v
}

#' Confint Method for gpcifit_hybrid2
#'
#' Calculate bootstrap confidence intervals for capability indices at specified significance levels (e.g. 90 percent, 95 percent, 99 percent).
#'
#' @param object An object of class \code{gpcifit_hybrid2}.
#' @param parm Optional vector of index names.
#' @param level Confidence level (default is 0.95; can be 0.90, 0.95, 0.99 or a vector).
#' @param B Number of bootstrap replicates (default 1000).
#' @param method Bootstrap CI method (\code{"percentile"}, \code{"normal"}, \code{"basic"}, \code{"BCp"}, \code{"BCa"}, \code{"studentized"}).
#' @param ... Additional arguments passed to \code{\link{boot_ci_hybrid2}}.
#' @return A matrix containing lower and upper confidence limits.
#' @export
confint.gpcifit_hybrid2 <- function(object, parm = NULL, level = 0.95, B = 1000, method = "percentile", ...) {
  alpha_val <- 1 - level
  ci_res <- boot_ci_hybrid2(fit = object, B = B, alpha = alpha_val, method = method, ...)
  tbl <- ci_res$ci_table
  tbl_indices <- tbl[tbl$type == "GPCI", ]
  if (!is.null(parm)) {
    tbl_indices <- tbl_indices[tbl_indices$index %in% parm, ]
  }
  res_mat <- as.matrix(tbl_indices[, c("lower", "upper")])
  rownames(res_mat) <- paste(tbl_indices$index, paste0("(alpha=", tbl_indices$alpha, ")"))
  colnames(res_mat) <- c("Lower CI", "Upper CI")
  res_mat
}
