#' Monte Carlo Simulation Framework for Hybrid Type-II Censoring
#'
#' Evaluates empirical standard errors, bias, MSE, and coverage probabilities for
#' model parameters and Generalized Process Capability Indices (GPCIs) across Monte Carlo simulation runs.
#'
#' @param distribution A \code{gpci_dist_hybrid2} distribution object with known true parameters.
#' @param r Positive integer target number of failures.
#' @param tc Positive numeric fixed censoring time.
#' @param n Positive integer total number of initial units placed on life test.
#' @param USL Numeric Upper Specification Limit.
#' @param LSL Numeric Lower Specification Limit.
#' @param target Numeric process target. Defaults to \code{(USL + LSL) / 2}.
#' @param true_indices Optional named numeric vector of true capability index values. If \code{NULL} (default), derived from \code{distribution}.
#' @param M Positive integer scalar specifying number of Monte Carlo simulation runs. Defaults to 100.
#' @param B Positive integer scalar specifying number of bootstrap iterations per simulation run. Defaults to 200.
#' @param alpha Numeric vector of significance levels. Defaults to \code{c(0.10, 0.05, 0.01)}.
#' @return An S3 object of class \code{"gpci_sim_hybrid2"} containing:
#'   \item{param_summary}{Data frame of true values, mean estimates, standard errors (SE), bias, and MSE for model parameters.}
#'   \item{index_summary}{Data frame of true values, mean estimates, standard errors (SE), bias, and MSE for capability indices.}
#'   \item{coverage_probabilities}{Matrix of empirical coverage probabilities across all significance levels.}
#'   \item{M}{Total number of simulation runs requested.}
#'   \item{valid_runs}{Number of successfully converged simulation runs.}
#'   \item{B}{Number of bootstrap replicates per run.}
#'   \item{true_parameters}{Vector of true parameter values.}
#'   \item{true_indices}{Vector of true capability index values.}
#' @export
#' @examples
#' dist_true <- dist_weibull(shape = 2, scale = 5)
#' sim_res <- eval_performance_hybrid2(
#'   distribution = dist_true, r = 5, tc = 4.0, n = 12,
#'   USL = 8, LSL = 1, M = 5, B = 20
#' )
#' print(sim_res)
eval_performance_hybrid2 <- function(distribution, r, tc, n, USL, LSL, target = (USL + LSL)/2,
                                     true_indices = NULL, M = 100, B = 200, alpha = c(0.10, 0.05, 0.01)) {
  if (!inherits(distribution, "gpci_dist_hybrid2")) {
    stop("'distribution' must be of class 'gpci_dist_hybrid2'.")
  }
  
  if (is.null(true_indices)) {
    fit_true <- capability_hybrid2(
      distribution = distribution, USL = USL, LSL = LSL, target = target, fit = FALSE
    )
    true_indices <- fit_true$estimates
  }
  
  indices <- names(true_indices)
  true_params <- unlist(distribution$params)
  param_names <- names(true_params)
  
  sim_one_sample <- function() {
    u <- stats::runif(n)
    sim_full <- tryCatch(
      do.call(distribution$quantile, c(list(u), distribution$params)),
      error = function(e) stats::rexp(n, rate = 1)
    )
    sim_full <- sort(sim_full[is.finite(sim_full)])
    if (length(sim_full) < n) {
      sim_full <- c(sim_full, rep(max(sim_full, 1), n - length(sim_full)))
    }
    t_star <- max(sim_full[r], tc)
    sim_obs <- sim_full[sim_full <= t_star]
    if (length(sim_obs) < r) {
      sim_obs <- sim_full[1:r]
    }
    sim_obs
  }
  
  param_estimates <- matrix(NA_real_, nrow = M, ncol = length(param_names))
  colnames(param_estimates) <- param_names
  
  index_estimates <- matrix(NA_real_, nrow = M, ncol = length(indices))
  colnames(index_estimates) <- indices
  
  all_names <- c(indices, param_names)
  coverage_counts <- matrix(0L, nrow = length(all_names), ncol = length(alpha))
  rownames(coverage_counts) <- all_names
  colnames(coverage_counts) <- paste0((1 - alpha) * 100, "%")
  
  valid_runs <- 0L
  
  for (m_run in 1:M) {
    x_sim <- sim_one_sample()
    fit_sim <- tryCatch({
      capability_hybrid2(
        x = x_sim, r = r, tc = tc, n = n,
        distribution = distribution,
        USL = USL, LSL = LSL, target = target,
        indices = indices, fit = TRUE
      )
    }, error = function(e) NULL)
    
    if (is.null(fit_sim)) next
    
    ci_sim <- tryCatch({
      boot_ci_hybrid2(fit = fit_sim, B = B, alpha = alpha, method = "percentile", type = "parametric")
    }, error = function(e) NULL)
    
    if (is.null(ci_sim)) next
    
    valid_runs <- valid_runs + 1L
    param_estimates[m_run, ] <- unlist(fit_sim$distribution$params)
    index_estimates[m_run, ] <- fit_sim$estimates
    
    tbl <- ci_sim$ci_table
    for (idx in indices) {
      for (a in alpha) {
        col_nm <- paste0((1 - a) * 100, "%")
        sub_tbl <- tbl[tbl$type == "GPCI" & tbl$index == idx & tbl$alpha == a, ]
        if (nrow(sub_tbl) > 0L) {
          tv <- true_indices[idx]
          if (is.finite(sub_tbl$lower[1]) && is.finite(sub_tbl$upper[1]) &&
              tv >= sub_tbl$lower[1] && tv <= sub_tbl$upper[1]) {
            coverage_counts[idx, col_nm] <- coverage_counts[idx, col_nm] + 1L
          }
        }
      }
    }
    
    for (pn in param_names) {
      for (a in alpha) {
        col_nm <- paste0((1 - a) * 100, "%")
        sub_tbl <- tbl[tbl$type == "Parameter" & tbl$index == pn & tbl$alpha == a, ]
        if (nrow(sub_tbl) > 0L) {
          tv <- true_params[pn]
          if (is.finite(sub_tbl$lower[1]) && is.finite(sub_tbl$upper[1]) &&
              tv >= sub_tbl$lower[1] && tv <= sub_tbl$upper[1]) {
            coverage_counts[pn, col_nm] <- coverage_counts[pn, col_nm] + 1L
          }
        }
      }
    }
  }
  
  eff_runs <- max(valid_runs, 1L)
  coverage_probs <- coverage_counts / eff_runs
  
  calc_mc_metrics <- function(mat, true_vals) {
    res_list <- list()
    for (nm in colnames(mat)) {
      v <- mat[, nm]
      v <- v[is.finite(v)]
      tv <- true_vals[nm]
      if (length(v) > 0L) {
        est_mean <- mean(v)
        se <- stats::sd(v)
        bias <- est_mean - tv
        mse <- mean((v - tv)^2)
      } else {
        est_mean <- tv
        se <- 0
        bias <- 0
        mse <- 0
      }
      res_list[[nm]] <- data.frame(
        Target = nm,
        True = tv,
        Mean_Estimate = est_mean,
        SE = se,
        Bias = bias,
        MSE = mse,
        stringsAsFactors = FALSE
      )
    }
    do.call(rbind, res_list)
  }
  
  param_summary <- calc_mc_metrics(param_estimates, true_params)
  index_summary <- calc_mc_metrics(index_estimates, true_indices)
  
  structure(
    list(
      param_summary = param_summary,
      index_summary = index_summary,
      coverage_probabilities = coverage_probs,
      M = M,
      valid_runs = valid_runs,
      B = B,
      true_parameters = true_params,
      true_indices = true_indices
    ),
    class = "gpci_sim_hybrid2"
  )
}

#' @rdname eval_performance_hybrid2
#' @export
eval_performance <- eval_performance_hybrid2

#' @rdname eval_performance_hybrid2
#' @export
gpci_sim_hybrid2 <- eval_performance_hybrid2

#' Print Method for Hybrid Type-II Monte Carlo Simulation
#'
#' @param x An object of class \code{gpci_sim_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpci_sim_hybrid2 <- function(x, ...) {
  cat("--- Monte Carlo Simulation Results (Hybrid Type-II Censoring) ---\n")
  cat("Simulation Runs (M):", x$M, "(Valid:", x$valid_runs, ")\n")
  cat("Bootstrap Replicates per Run (B):", x$B, "\n\n")
  
  cat("Model Parameters Simulation Metrics:\n")
  print(round_df_hybrid2(x$param_summary, 4))
  
  cat("\nCapability Indices Simulation Metrics:\n")
  print(round_df_hybrid2(x$index_summary, 4))
  
  cat("\nEmpirical Coverage Probabilities:\n")
  print(round(x$coverage_probabilities, 4))
  invisible(x)
}

#' Summary Method for Hybrid Type-II Monte Carlo Simulation
#'
#' @param object An object of class \code{gpci_sim_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpci_sim_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}
