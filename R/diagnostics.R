#' Compute Standard Errors, MSE, and Coverage Probabilities for Hybrid Type-II Censoring
#'
#' Evaluates standard errors, mean squared errors (MSE), bias, and empirical coverage probabilities
#' for model parameters and Generalized Process Capability Indices (GPCIs) using bootstrap resampling.
#'
#' @param fit A \code{gpcifit_hybrid2} object returned by \code{\link{capability_hybrid2}}.
#' @param true_params Optional named numeric list or vector of true parameter values. Defaults to \code{NULL}.
#' @param true_indices Optional named numeric vector of true capability index values. Defaults to \code{NULL}.
#' @param B Positive integer scalar specifying number of bootstrap replicates for estimation. Defaults to 1000.
#' @param alpha Numeric vector of significance levels for coverage probabilities. Defaults to \code{c(0.10, 0.05, 0.01)}.
#' @return An S3 object of class \code{"gpci_diagnostics_hybrid2"} containing:
#'   \item{se_params}{Named numeric vector of standard errors for model parameters.}
#'   \item{bias_params}{Named numeric vector of empirical bias for model parameters.}
#'   \item{mse_params}{Named numeric vector of mean squared errors for model parameters.}
#'   \item{coverage_params}{List of parameter empirical coverage probabilities across significance levels.}
#'   \item{se_indices}{Named numeric vector of standard errors for capability indices.}
#'   \item{bias_indices}{Named numeric vector of empirical bias for capability indices.}
#'   \item{mse_indices}{Named numeric vector of mean squared errors for capability indices.}
#'   \item{coverage_indices}{List of capability index empirical coverage probabilities across significance levels.}
#'   \item{alpha_levels}{Numeric vector of significance levels used.}
#'   \item{bootstrap_replicates}{Number of bootstrap replicates.}
#'   \item{fit}{The original \code{gpcifit_hybrid2} object.}
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 1)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = dist_exp, USL = 3, LSL = 0)
#' diag <- compute_diagnostics_hybrid2(fit, B = 50, true_params = c(rate = 1))
#' print(diag)
compute_diagnostics_hybrid2 <- function(fit, true_params = NULL, true_indices = NULL,
                                         B = 1000, alpha = c(0.10, 0.05, 0.01)) {
  if (!inherits(fit, "gpcifit_hybrid2")) {
    stop("'fit' must be of class 'gpcifit_hybrid2'.")
  }
  
  boot_res <- boot_ci_hybrid2(fit = fit, B = B, alpha = alpha, method = "percentile", type = "parametric")
  
  param_names <- fit$distribution$param_names
  indices <- fit$indices
  
  se_params <- boot_res$param_perf$se
  names(se_params) <- boot_res$param_perf$item
  
  bias_params <- boot_res$param_perf$bias
  names(bias_params) <- boot_res$param_perf$item
  
  mse_params <- boot_res$param_perf$mse
  names(mse_params) <- boot_res$param_perf$item
  
  if (!is.null(true_params)) {
    true_p_vec <- unlist(true_params)
    mse_params <- sapply(param_names, function(pn) {
      if (pn %in% names(true_p_vec)) {
        (unlist(fit$distribution$params)[pn] - true_p_vec[pn])^2
      } else {
        boot_res$param_perf$mse[boot_res$param_perf$item == pn]
      }
    })
    names(mse_params) <- param_names
  }
  
  se_indices <- boot_res$index_perf$se
  names(se_indices) <- boot_res$index_perf$item
  
  bias_indices <- boot_res$index_perf$bias
  names(bias_indices) <- boot_res$index_perf$item
  
  mse_indices <- boot_res$index_perf$mse
  names(mse_indices) <- boot_res$index_perf$item
  
  if (!is.null(true_indices)) {
    mse_indices <- sapply(indices, function(idx) {
      if (idx %in% names(true_indices)) {
        (fit$estimates[idx] - true_indices[idx])^2
      } else {
        boot_res$index_perf$mse[boot_res$index_perf$item == idx]
      }
    })
    names(mse_indices) <- indices
  }
  
  coverage_params <- list()
  if (!is.null(true_params)) {
    true_p_vec <- unlist(true_params)
    for (a in alpha) {
      col_nm <- paste0((1 - a) * 100, "%")
      cov_vec <- sapply(param_names, function(pn) {
        if (pn %in% names(true_p_vec)) {
          sub_tbl <- boot_res$ci_table[boot_res$ci_table$type == "Parameter" &
                                         boot_res$ci_table$index == pn &
                                         boot_res$ci_table$alpha == a, ]
          if (nrow(sub_tbl) > 0) {
            tv <- true_p_vec[pn]
            as.numeric(tv >= sub_tbl$lower[1] && tv <= sub_tbl$upper[1])
          } else {
            0
          }
        } else {
          0
        }
      })
      names(cov_vec) <- param_names
      coverage_params[[col_nm]] <- cov_vec
    }
  }
  
  coverage_indices <- list()
  if (!is.null(true_indices)) {
    for (a in alpha) {
      col_nm <- paste0((1 - a) * 100, "%")
      cov_vec <- sapply(indices, function(idx) {
        if (idx %in% names(true_indices)) {
          sub_tbl <- boot_res$ci_table[boot_res$ci_table$type == "GPCI" &
                                         boot_res$ci_table$index == idx &
                                         boot_res$ci_table$alpha == a, ]
          if (nrow(sub_tbl) > 0) {
            tv <- true_indices[idx]
            as.numeric(tv >= sub_tbl$lower[1] && tv <= sub_tbl$upper[1])
          } else {
            0
          }
        } else {
          0
        }
      })
      names(cov_vec) <- indices
      coverage_indices[[col_nm]] <- cov_vec
    }
  }
  
  structure(
    list(
      se_params = se_params,
      bias_params = bias_params,
      mse_params = mse_params,
      coverage_params = coverage_params,
      se_indices = se_indices,
      bias_indices = bias_indices,
      mse_indices = mse_indices,
      coverage_indices = coverage_indices,
      alpha_levels = alpha,
      bootstrap_replicates = B,
      fit = fit
    ),
    class = "gpci_diagnostics_hybrid2"
  )
}

#' @rdname compute_diagnostics_hybrid2
#' @export
compute_diagnostics <- compute_diagnostics_hybrid2

#' Print Method for Hybrid Type-II Diagnostics
#'
#' @param x An object of class \code{gpci_diagnostics_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpci_diagnostics_hybrid2 <- function(x, ...) {
  cat("--- Performance Diagnostics (Hybrid Type-II Censored Data) ---\n")
  cat("Bootstrap Replicates (B):", x$bootstrap_replicates, "\n\n")
  
  cat("Model Parameters Summary:\n")
  df_p <- data.frame(
    Estimate = round(unlist(x$fit$distribution$params), 4),
    SE = round(x$se_params, 4),
    Bias = round(x$bias_params, 4),
    MSE = round(x$mse_params, 4)
  )
  print(df_p)
  
  if (length(x$coverage_params) > 0) {
    cat("\nParameter Empirical Coverage:\n")
    print(as.data.frame(x$coverage_params))
  }
  
  cat("\nProcess Capability Indices Summary:\n")
  df_idx <- data.frame(
    Estimate = round(x$fit$estimates, 4),
    SE = round(x$se_indices, 4),
    Bias = round(x$bias_indices, 4),
    MSE = round(x$mse_indices, 4)
  )
  print(df_idx)
  
  if (length(x$coverage_indices) > 0) {
    cat("\nCapability Index Empirical Coverage:\n")
    print(as.data.frame(x$coverage_indices))
  }
  
  invisible(x)
}

#' Summary Method for Hybrid Type-II Diagnostics
#'
#' @param object An object of class \code{gpci_diagnostics_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpci_diagnostics_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}
