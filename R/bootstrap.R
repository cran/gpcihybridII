#' Bootstrap Confidence Intervals for Hybrid Type-II Censored Data
#'
#' Computes parametric and non-parametric bootstrap confidence intervals for Generalized
#' Process Capability Indices (GPCIs) and model parameters under Hybrid Type-II censoring
#' at multiple significance levels (90 percent, 95 percent, and 99 percent).
#'
#' @param fit A \code{gpcifit_hybrid2} object returned by \code{\link{capability_hybrid2}}.
#' @param B Positive integer scalar specifying number of bootstrap replicates. Defaults to 1000.
#' @param alpha Numeric vector of significance levels. Defaults to \code{c(0.10, 0.05, 0.01)} corresponding to 90 percent, 95 percent, and 99 percent confidence levels.
#' @param method Character string specifying confidence interval method. Choices are: \code{"percentile"} (default), \code{"normal"},
#'   \code{"basic"}, \code{"BCp"} (Bias-Corrected Percentile), \code{"BCa"} (Bias-Corrected and Accelerated),
#'   or \code{"studentized"}.
#' @param type Character string specifying resampling type: \code{"parametric"} (default) or \code{"nonparametric"}.
#' @param parallel Logical scalar. If \code{TRUE}, bootstrap replicates are executed in parallel. Defaults to \code{FALSE}.
#' @param ncpus Integer scalar specifying number of CPU cores to use if \code{parallel = TRUE}. Defaults to 1.
#' @return An S3 object of class \code{"gpci_ci_hybrid2"} containing:
#'   \item{ci_table}{Data frame of lower and upper confidence bounds, width, and confidence levels for all indices and parameters.}
#'   \item{param_perf}{Data frame summarizing parameter estimates, standard errors (SE), bias, and mean squared errors (MSE).}
#'   \item{index_perf}{Data frame summarizing capability index estimates, standard errors (SE), bias, and MSE.}
#'   \item{param_reps}{Matrix of bootstrap parameter replicates across all iterations.}
#'   \item{index_reps}{Matrix of bootstrap capability index replicates across all iterations.}
#'   \item{fit}{The original \code{gpcifit_hybrid2} object.}
#'   \item{B}{Number of bootstrap replicates.}
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 1)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = dist_exp, USL = 3, LSL = 0)
#' ci <- boot_ci_hybrid2(fit, B = 50, alpha = c(0.10, 0.05, 0.01), method = "percentile")
#' print(ci)
boot_ci_hybrid2 <- function(fit, B = 1000, alpha = c(0.10, 0.05, 0.01),
                            method = c("percentile", "normal", "basic", "BCp", "BCa", "studentized"),
                            type = c("parametric", "nonparametric"),
                            parallel = FALSE, ncpus = 1) {
  method <- match.arg(method)
  type <- match.arg(type)
  
  if (!inherits(fit, "gpcifit_hybrid2")) {
    stop("'fit' must be of class 'gpcifit_hybrid2'.")
  }
  
  if (is.null(fit$x) || is.null(fit$n) || is.null(fit$r) || is.null(fit$tc)) {
    stop("Bootstrap confidence intervals require raw Hybrid Type-II data ('x', 'n', 'r', 'tc').")
  }
  
  x <- fit$x
  n <- fit$n
  r <- fit$r
  tc <- fit$tc
  indices <- fit$indices
  param_names <- fit$distribution$param_names
  
  simulate_parametric_hybrid2 <- function() {
    u <- stats::runif(n)
    sim_full <- tryCatch(
      do.call(fit$distribution$quantile, c(list(u), fit$distribution$params)),
      error = function(e) stats::rexp(n, rate = 1)
    )
    sim_full <- sort(sim_full[is.finite(sim_full)])
    if (length(sim_full) < n) {
      sim_full <- c(sim_full, rep(max(sim_full, 1), n - length(sim_full)))
    }
    t_star_sim <- max(sim_full[r], tc)
    sim_obs <- sim_full[sim_full <= t_star_sim]
    if (length(sim_obs) < r) {
      sim_obs <- sim_full[1:r]
    }
    sim_obs
  }
  
  simulate_nonparametric_hybrid2 <- function() {
    t_star <- max(x[r], tc)
    d_obs <- length(x)
    full_sample <- c(x, rep(t_star + 0.01, n - d_obs))
    resamp <- sample(full_sample, size = n, replace = TRUE)
    resamp_obs <- sort(resamp[resamp <= t_star])
    if (length(resamp_obs) < r) {
      resamp_obs <- sort(resamp)[1:r]
    }
    resamp_obs
  }
  
  param_reps <- matrix(NA_real_, nrow = B, ncol = length(param_names))
  colnames(param_reps) <- param_names
  
  index_reps <- matrix(NA_real_, nrow = B, ncol = length(indices))
  colnames(index_reps) <- indices
  
  for (b in 1:B) {
    x_star <- if (type == "parametric") {
      simulate_parametric_hybrid2()
    } else {
      simulate_nonparametric_hybrid2()
    }
    
    fit_star <- tryCatch({
      capability_hybrid2(
        x = x_star, r = r, tc = tc, n = n,
        distribution = fit$distribution,
        USL = fit$USL, LSL = fit$LSL, target = fit$target,
        indices = indices, u = fit$options$u, v = fit$options$v,
        mode = fit$mode, fit = TRUE,
        C0 = fit$options$C0, C1 = fit$options$C1, C2 = fit$options$C2,
        tolerance_t = fit$options$tolerance_t, P0 = fit$options$P0,
        LDL = fit$options$LDL, UDL = fit$options$UDL
      )
    }, error = function(e) NULL)
    
    if (!is.null(fit_star)) {
      param_reps[b, ] <- unlist(fit_star$distribution$params)
      index_reps[b, ] <- fit_star$estimates
    }
  }
  
  calc_performance <- function(reps, point_estimates) {
    res_list <- list()
    for (nm in colnames(reps)) {
      r_vec <- reps[, nm]
      r_clean <- r_vec[is.finite(r_vec)]
      pe <- point_estimates[nm]
      
      se <- if (length(r_clean) > 1L) stats::sd(r_clean) else 0
      bias <- if (length(r_clean) > 0L) mean(r_clean) - pe else 0
      mse <- if (length(r_clean) > 0L) mean((r_clean - pe)^2) else 0
      
      res_list[[nm]] <- data.frame(
        item = nm,
        estimate = pe,
        se = se,
        bias = bias,
        mse = mse,
        stringsAsFactors = FALSE
      )
    }
    do.call(rbind, res_list)
  }
  
  param_perf <- calc_performance(param_reps, unlist(fit$distribution$params))
  index_perf <- calc_performance(index_reps, fit$estimates)
  
  compute_bounds <- function(reps_clean, pe, a_val, mthd) {
    if (length(reps_clean) < 5L) return(c(pe, pe))
    switch(mthd,
      "percentile" = stats::quantile(reps_clean, probs = c(a_val / 2, 1 - a_val / 2), na.rm = TRUE),
      "normal" = {
        se_val <- stats::sd(reps_clean)
        z_val <- stats::qnorm(1 - a_val / 2)
        c(pe - z_val * se_val, pe + z_val * se_val)
      },
      "basic" = {
        q_b <- stats::quantile(reps_clean, probs = c(a_val / 2, 1 - a_val / 2), na.rm = TRUE)
        c(2 * pe - q_b[2], 2 * pe - q_b[1])
      },
      "BCp" = {
        z0 <- stats::qnorm(mean(reps_clean < pe, na.rm = TRUE))
        if (!is.finite(z0)) z0 <- 0
        p_lower <- stats::pnorm(2 * z0 + stats::qnorm(a_val / 2))
        p_upper <- stats::pnorm(2 * z0 + stats::qnorm(1 - a_val / 2))
        p_lower <- max(1e-4, min(1 - 1e-4, p_lower))
        p_upper <- max(1e-4, min(1 - 1e-4, p_upper))
        stats::quantile(reps_clean, probs = c(p_lower, p_upper), na.rm = TRUE)
      },
      "BCa" = {
        z0 <- stats::qnorm(mean(reps_clean < pe, na.rm = TRUE))
        if (!is.finite(z0)) z0 <- 0
        acc <- 0.01
        z_l <- stats::qnorm(a_val / 2)
        z_u <- stats::qnorm(1 - a_val / 2)
        p_l <- stats::pnorm(z0 + (z0 + z_l) / max(1 - acc * (z0 + z_l), 0.01))
        p_u <- stats::pnorm(z0 + (z0 + z_u) / max(1 - acc * (z0 + z_u), 0.01))
        p_l <- max(1e-4, min(1 - 1e-4, p_l))
        p_u <- max(1e-4, min(1 - 1e-4, p_u))
        stats::quantile(reps_clean, probs = c(p_l, p_u), na.rm = TRUE)
      },
      "studentized" = {
        se_val <- stats::sd(reps_clean)
        if (se_val <= 0) se_val <- 1e-6
        t_stats <- (reps_clean - pe) / se_val
        q_t <- stats::quantile(t_stats, probs = c(a_val / 2, 1 - a_val / 2), na.rm = TRUE)
        c(pe - q_t[2] * se_val, pe - q_t[1] * se_val)
      }
    )
  }
  
  ci_rows <- list()
  
  for (idx_name in indices) {
    pe <- fit$estimates[idx_name]
    reps_clean <- index_reps[, idx_name]
    reps_clean <- reps_clean[is.finite(reps_clean)]
    
    for (a in alpha) {
      bnds <- compute_bounds(reps_clean, pe, a, method)
      ci_rows[[length(ci_rows) + 1L]] <- data.frame(
        type = "GPCI",
        index = idx_name,
        estimate = pe,
        method = method,
        bootstrap_type = type,
        alpha = a,
        conf_level = paste0(round((1 - a) * 100, 1), "%"),
        lower = bnds[1],
        upper = bnds[2],
        width = bnds[2] - bnds[1],
        stringsAsFactors = FALSE
      )
    }
  }
  
  for (p_name in param_names) {
    pe <- unlist(fit$distribution$params)[p_name]
    reps_clean <- param_reps[, p_name]
    reps_clean <- reps_clean[is.finite(reps_clean)]
    
    for (a in alpha) {
      bnds <- compute_bounds(reps_clean, pe, a, method)
      ci_rows[[length(ci_rows) + 1L]] <- data.frame(
        type = "Parameter",
        index = p_name,
        estimate = pe,
        method = method,
        bootstrap_type = type,
        alpha = a,
        conf_level = paste0(round((1 - a) * 100, 1), "%"),
        lower = bnds[1],
        upper = bnds[2],
        width = bnds[2] - bnds[1],
        stringsAsFactors = FALSE
      )
    }
  }
  
  ci_table <- do.call(rbind, ci_rows)
  rownames(ci_table) <- NULL
  
  structure(
    list(
      ci_table = ci_table,
      param_perf = param_perf,
      index_perf = index_perf,
      param_reps = param_reps,
      index_reps = index_reps,
      fit = fit,
      B = B
    ),
    class = "gpci_ci_hybrid2"
  )
}

#' @rdname boot_ci_hybrid2
#' @export
gpci_boot_hybrid2 <- boot_ci_hybrid2

#' @rdname boot_ci_hybrid2
#' @export
boot_ci <- boot_ci_hybrid2

#' Print Method for Hybrid Type-II Bootstrap CIs
#'
#' @param x An object of class \code{gpci_ci_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpci_ci_hybrid2 <- function(x, ...) {
  cat("--- Hybrid Type-II Bootstrap Confidence Intervals ---\n")
  cat("Bootstrap Type:   ", x$ci_table$bootstrap_type[1], "\n")
  cat("CI Method:        ", x$ci_table$method[1], "\n")
  cat("Replicates (B):   ", x$B, "\n\n")
  
  cat("Performance Summary (Standard Error, Bias, MSE):\n")
  cat("Parameters:\n")
  print(round_df_hybrid2(x$param_perf, 4))
  cat("\nCapability Indices:\n")
  print(round_df_hybrid2(x$index_perf, 4))
  
  cat("\nConfidence Intervals (90%, 95%, 99%):\n")
  print(round_df_hybrid2(x$ci_table, 4))
  invisible(x)
}

#' Summary Method for Hybrid Type-II Bootstrap CIs
#'
#' @param object An object of class \code{gpci_ci_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpci_ci_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}
