#' Goodness-of-Fit Testing for Hybrid Type-II Censored Data using gofPHCS
#'
#' Performs goodness-of-fit testing for Hybrid Type-II censored lifetime data using
#' the \code{gofPHCS} package (\code{gofPHCS::gof_test}).
#'
#' @param fit Optional \code{gpcifit_hybrid2} object returned by \code{\link{capability_hybrid2}}. If supplied, \code{x}, \code{r}, \code{tc}, \code{n}, and \code{distribution} are extracted automatically. Defaults to \code{NULL}.
#' @param x Numeric vector of observed failure times (required if \code{fit} is not supplied). Defaults to \code{NULL}.
#' @param r Positive integer target number of failures (required if \code{fit} is not supplied). Defaults to \code{NULL}.
#' @param tc Positive numeric fixed censoring time (required if \code{fit} is not supplied). Defaults to \code{NULL}.
#' @param n Positive integer total sample size (required if \code{fit} is not supplied). Defaults to \code{NULL}.
#' @param distribution A \code{gpci_dist_hybrid2} distribution object (required if \code{fit} is not supplied). Defaults to \code{NULL}.
#' @param statistic Character string specifying the test statistic (e.g. \code{"auto"}, \code{"AD"}, \code{"CvM"}, \code{"KS"}). Defaults to \code{"auto"}.
#' @param p.method Character string specifying method for calculating p-values: \code{"auto"} (default), \code{"asymptotic"}, or \code{"montecarlo"}.
#' @param nsim Positive integer scalar specifying number of Monte Carlo replicates. Defaults to 999.
#' @param seed Optional integer seed for reproducibility. Defaults to \code{NULL}.
#' @param conf.level Numeric confidence level for test. Defaults to 0.95.
#' @param ... Additional arguments passed to \code{gofPHCS::gof_test}.
#' @return An S3 object of class \code{"gpci_gof_hybrid2"} containing:
#'   \item{fit}{The original \code{gpcifit_hybrid2} object, or \code{NULL} if raw data was passed.}
#'   \item{cens_data}{The \code{gofPHCS} censored data structure.}
#'   \item{gof_result}{The returned test result object from \code{gofPHCS::gof_test}.}
#'   \item{distribution}{The tested \code{gpci_dist_hybrid2} distribution object.}
#' @importFrom gofPHCS cens_data make_distribution gof_test
#' @export
#' @examples
#' dist_exp <- dist_exponential(rate = 0.5)
#' x <- c(0.2, 0.5, 0.8, 1.1)
#' fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = dist_exp, USL = 3, LSL = 0)
#' gof_res <- gof_test_hybrid2(fit, p.method = "montecarlo", nsim = 50)
#' print(gof_res)
gof_test_hybrid2 <- function(fit = NULL, x = NULL, r = NULL, tc = NULL, n = NULL,
                             distribution = NULL, statistic = "auto",
                             p.method = c("auto", "asymptotic", "montecarlo"),
                             nsim = 999, seed = NULL, conf.level = 0.95, ...) {
  p.method <- match.arg(p.method)
  
  if (!is.null(fit) && inherits(fit, "gpcifit_hybrid2")) {
    x <- fit$x
    r <- fit$r
    tc <- fit$tc
    n <- fit$n
    distribution <- fit$distribution
  }
  
  if (is.null(x) || is.null(r) || is.null(tc) || is.null(n) || is.null(distribution)) {
    stop("Must supply either a valid 'fit' object or all of ('x', 'r', 'tc', 'n', 'distribution').")
  }
  
  vdata <- validate_hybrid2_data(x = x, r = r, tc = tc, n = n)
  x_clean <- vdata$x
  t_star <- vdata$t_star
  d_obs <- length(x_clean)
  
  cens_obj <- gofPHCS::cens_data(
    x = x_clean,
    scheme = "hybridII",
    T0 = tc,
    r = r,
    n = n
  )
  
  gof_dist <- gofPHCS::make_distribution(
    pdf = distribution$pdf,
    cdf = distribution$cdf,
    sf = distribution$sf,
    pmf = NULL,
    discrete = FALSE,
    support = distribution$support,
    params = distribution$params
  )
  
  test_res <- tryCatch({
    gofPHCS::gof_test(
      data = cens_obj,
      distribution = gof_dist,
      statistic = statistic,
      p.method = p.method,
      nsim = nsim,
      seed = seed,
      conf.level = conf.level,
      ...
    )
  }, error = function(e) {
    list(
      statistic = c("Error" = 0),
      p.value = 1,
      method = paste("Error in gofPHCS::gof_test:", e$message)
    )
  })
  
  structure(
    list(
      fit = fit,
      cens_data = cens_obj,
      gof_result = test_res,
      distribution = distribution
    ),
    class = "gpci_gof_hybrid2"
  )
}

#' @rdname gof_test_hybrid2
#' @export
gof_test <- gof_test_hybrid2

#' Print Method for gpci_gof_hybrid2
#'
#' @param x An object of class \code{gpci_gof_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpci_gof_hybrid2 <- function(x, ...) {
  cat("--- Goodness-of-Fit Test (Hybrid Type-II Censored Data) ---\n")
  cat("Distribution: ", x$distribution$name, "\n")
  if (!is.null(x$gof_result$method)) {
    cat("Test Method:  ", x$gof_result$method, "\n")
  }
  if (!is.null(x$gof_result$statistic)) {
    cat("Statistic:    ", paste(names(x$gof_result$statistic), "=", round(x$gof_result$statistic, 4), collapse = ", "), "\n")
  }
  if (!is.null(x$gof_result$p.value)) {
    cat("p-value:      ", round(x$gof_result$p.value, 5), "\n")
  }
  invisible(x)
}

#' Summary Method for gpci_gof_hybrid2
#'
#' @param object An object of class \code{gpci_gof_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpci_gof_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}
