#' Define a Process Distribution for Hybrid Type-II Censored Data
#'
#' Constructor to define a continuous or discrete probability distribution for process capability analysis
#' under Hybrid Type-II censored data. The distribution can be defined by specifying any one
#' (or more) of its Probability Density/Mass Function (PDF/PMF), Cumulative Distribution Function (CDF),
#' Survival Function (SF), or Quantile Function. Missing functions are automatically and numerically
#' derived using adaptive integration and root-finding algorithms.
#'
#' @param name Character string naming the distribution (e.g. \code{"custom_weibull"}).
#' @param pdf Optional function representing the probability density/mass function (PDF/PMF). Must be of the form \code{function(x, ...)}. Defaults to \code{NULL}.
#' @param cdf Optional function representing the cumulative distribution function (CDF). Must be of the form \code{function(x, ...)}. Defaults to \code{NULL}.
#' @param sf Optional function representing the survival function (SF = 1 - CDF). Must be of the form \code{function(x, ...)}. Defaults to \code{NULL}.
#' @param quantile Optional function representing the quantile function. Must be of the form \code{function(p, ...)}. Defaults to \code{NULL}.
#' @param params Named list of numeric parameter values for the distribution. Defaults to \code{list()}.
#' @param support Numeric vector of length 2 defining the lower and upper support bounds. Defaults to \code{c(-Inf, Inf)}.
#' @return An S3 object of class \code{"gpci_dist_hybrid2"} containing:
#'   \item{name}{Character string of the distribution name.}
#'   \item{pdf}{The probability density function.}
#'   \item{cdf}{The cumulative distribution function.}
#'   \item{sf}{The survival function.}
#'   \item{quantile}{The quantile function.}
#'   \item{params}{Named list of numeric parameter values.}
#'   \item{param_names}{Character vector of parameter names.}
#'   \item{support}{Numeric vector of length 2 specifying support limits.}
#' @export
#' @examples
#' # Define custom Weibull distribution using only the survival function
#' custom_weib <- define_distribution_hybrid2(
#'   name = "custom_weibull",
#'   sf = function(x, shape, scale) pweibull(x, shape, scale, lower.tail = FALSE),
#'   params = list(shape = 2, scale = 10),
#'   support = c(0, Inf)
#' )
#' print(custom_weib)
define_distribution_hybrid2 <- function(name, pdf = NULL, cdf = NULL, sf = NULL,
                                        quantile = NULL, params = list(),
                                        support = c(-Inf, Inf)) {
  if (is.null(pdf) && is.null(cdf) && is.null(sf) && is.null(quantile)) {
    stop("At least one of 'pdf', 'cdf', 'sf', or 'quantile' function must be supplied.")
  }
  
  if (length(support) != 2L || support[1] >= support[2]) {
    stop("Invalid support limits. Must be a numeric vector of length 2 where support[1] < support[2].")
  }
  
  # Derive CDF from SF if CDF is missing
  if (is.null(cdf) && !is.null(sf)) {
    cdf <- function(x, ...) {
      1 - sf(x, ...)
    }
  }
  
  # Derive SF from CDF if SF is missing
  derived_sf <- sf
  if (is.null(derived_sf) && !is.null(cdf)) {
    derived_sf <- function(x, ...) {
      1 - cdf(x, ...)
    }
  }
  
  find_bracket <- function(cdf_fn, p, support_limits, ...) {
    lower <- support_limits[1]
    upper <- support_limits[2]
    if (is.na(lower) || is.infinite(lower)) lower <- -10
    if (is.na(upper) || is.infinite(upper)) upper <- 10
    
    iter <- 0
    while (iter < 30) {
      val_l <- tryCatch(do.call(cdf_fn, c(list(lower), list(...))), error = function(e) NA_real_)
      if (!is.na(val_l[1]) && is.finite(val_l[1]) && val_l[1] < p) break
      lower <- lower * 2 - 10
      iter <- iter + 1
    }
    iter <- 0
    while (iter < 30) {
      val_u <- tryCatch(do.call(cdf_fn, c(list(upper), list(...))), error = function(e) NA_real_)
      if (!is.na(val_u[1]) && is.finite(val_u[1]) && val_u[1] > p) break
      upper <- upper * 2 + 10
      iter <- iter + 1
    }
    if (is.na(lower) || !is.finite(lower)) lower <- -1e3
    if (is.na(upper) || !is.finite(upper)) upper <- 1e3
    if (lower >= upper) {
      lower <- -1e3
      upper <- 1e3
    }
    c(lower, upper)
  }
  
  derived_pdf <- pdf
  derived_cdf <- cdf
  derived_quantile <- quantile
  
  # Case A: PDF only is supplied
  if (!is.null(pdf) && is.null(cdf) && is.null(quantile)) {
    derived_cdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val <= support[1]) return(0)
        if (val >= support[2]) return(1)
        safe_integrate_hybrid2(function(v) pdf(v, ...), lower = support[1], upper = val)
      })
    }
    derived_quantile <- function(p, ...) {
      sapply(p, function(prob) {
        if (prob <= 0) return(support[1])
        if (prob >= 1) return(support[2])
        brac <- find_bracket(derived_cdf, prob, support, ...)
        safe_uniroot_hybrid2(function(v) derived_cdf(v, ...) - prob, interval = brac)
      })
    }
  }
  
  # Case B: CDF only is supplied
  else if (is.null(pdf) && !is.null(cdf) && is.null(quantile)) {
    derived_pdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val < support[1] || val > support[2]) return(0)
        max(0, safe_deriv_hybrid2(function(v) cdf(v, ...), val))
      })
    }
    derived_quantile <- function(p, ...) {
      sapply(p, function(prob) {
        if (prob <= 0) return(support[1])
        if (prob >= 1) return(support[2])
        brac <- find_bracket(cdf, prob, support, ...)
        safe_uniroot_hybrid2(function(v) cdf(v, ...) - prob, interval = brac)
      })
    }
  }
  
  # Case C: Quantile only is supplied
  else if (is.null(pdf) && is.null(cdf) && !is.null(quantile)) {
    derived_cdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val <= support[1]) return(0)
        if (val >= support[2]) return(1)
        safe_uniroot_hybrid2(function(p) quantile(p, ...) - val, interval = c(1e-9, 1 - 1e-9))
      })
    }
    derived_pdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val < support[1] || val > support[2]) return(0)
        p <- derived_cdf(val, ...)
        if (p <= 1e-3 || p >= 1 - 1e-3) {
          return(max(0, safe_deriv_hybrid2(function(v) derived_cdf(v, ...), val)))
        }
        dq <- safe_deriv_hybrid2(function(prob) {
          prob_clamped <- max(1e-12, min(1 - 1e-12, prob))
          quantile(prob_clamped, ...)
        }, p)
        if (is.finite(dq) && dq > 1e-12) {
          1 / dq
        } else {
          max(0, safe_deriv_hybrid2(function(v) derived_cdf(v, ...), val))
        }
      })
    }
  }
  
  # Case D: PDF and CDF supplied
  else if (!is.null(pdf) && !is.null(cdf) && is.null(quantile)) {
    derived_quantile <- function(p, ...) {
      sapply(p, function(prob) {
        if (prob <= 0) return(support[1])
        if (prob >= 1) return(support[2])
        brac <- find_bracket(cdf, prob, support, ...)
        safe_uniroot_hybrid2(function(v) cdf(v, ...) - prob, interval = brac)
      })
    }
  }
  
  # Case E: CDF and Quantile supplied
  else if (is.null(pdf) && !is.null(cdf) && !is.null(quantile)) {
    derived_pdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val < support[1] || val > support[2]) return(0)
        p <- cdf(val, ...)
        if (p <= 1e-3 || p >= 1 - 1e-3) {
          return(max(0, safe_deriv_hybrid2(function(v) cdf(v, ...), val)))
        }
        dq <- safe_deriv_hybrid2(function(prob) {
          prob_clamped <- max(1e-12, min(1 - 1e-12, prob))
          quantile(prob_clamped, ...)
        }, p)
        if (is.finite(dq) && dq > 1e-12) {
          1 / dq
        } else {
          max(0, safe_deriv_hybrid2(function(v) cdf(v, ...), val))
        }
      })
    }
  }
  
  # Case F: PDF and Quantile supplied
  else if (!is.null(pdf) && is.null(cdf) && !is.null(quantile)) {
    derived_cdf <- function(x, ...) {
      sapply(x, function(val) {
        if (val <= support[1]) return(0)
        if (val >= support[2]) return(1)
        safe_uniroot_hybrid2(function(p) quantile(p, ...) - val, interval = c(1e-9, 1 - 1e-9))
      })
    }
  }
  
  if (is.null(derived_sf)) {
    derived_sf <- function(x, ...) {
      1 - derived_cdf(x, ...)
    }
  }
  
  structure(
    list(
      name = name,
      pdf = derived_pdf,
      cdf = derived_cdf,
      sf = derived_sf,
      quantile = derived_quantile,
      params = params,
      param_names = names(params),
      support = support
    ),
    class = "gpci_dist_hybrid2"
  )
}

#' @rdname define_distribution_hybrid2
#' @export
gpci_dist_hybrid2 <- define_distribution_hybrid2

#' @rdname define_distribution_hybrid2
#' @export
define_distribution <- define_distribution_hybrid2

#' Normal Distribution Constructor
#'
#' @param mean Mean parameter.
#' @param sd Standard deviation parameter.
#' @return A \code{gpci_dist_hybrid2} object for Normal distribution.
#' @export
#' @examples
#' dist_norm <- dist_normal(mean = 10, sd = 2)
dist_normal <- function(mean = 0, sd = 1) {
  define_distribution_hybrid2(
    name = "Normal",
    pdf = function(x, mean, sd) stats::dnorm(x, mean = mean, sd = sd),
    cdf = function(x, mean, sd) stats::pnorm(x, mean = mean, sd = sd),
    sf = function(x, mean, sd) stats::pnorm(x, mean = mean, sd = sd, lower.tail = FALSE),
    quantile = function(p, mean, sd) stats::qnorm(p, mean = mean, sd = sd),
    params = list(mean = mean, sd = sd),
    support = c(-Inf, Inf)
  )
}

#' Weibull Distribution Constructor
#'
#' @param shape Shape parameter.
#' @param scale Scale parameter.
#' @return A \code{gpci_dist_hybrid2} object for Weibull distribution.
#' @export
#' @examples
#' dist_w <- dist_weibull(shape = 2, scale = 5)
dist_weibull <- function(shape = 1, scale = 1) {
  define_distribution_hybrid2(
    name = "Weibull",
    pdf = function(x, shape, scale) stats::dweibull(x, shape = shape, scale = scale),
    cdf = function(x, shape, scale) stats::pweibull(x, shape = shape, scale = scale),
    sf = function(x, shape, scale) stats::pweibull(x, shape = shape, scale = scale, lower.tail = FALSE),
    quantile = function(p, shape, scale) stats::qweibull(p, shape = shape, scale = scale),
    params = list(shape = shape, scale = scale),
    support = c(0, Inf)
  )
}

#' Exponential Distribution Constructor
#'
#' @param rate Rate parameter.
#' @return A \code{gpci_dist_hybrid2} object for Exponential distribution.
#' @export
#' @examples
#' dist_e <- dist_exponential(rate = 0.5)
dist_exponential <- function(rate = 1) {
  define_distribution_hybrid2(
    name = "Exponential",
    pdf = function(x, rate) stats::dexp(x, rate = rate),
    cdf = function(x, rate) stats::pexp(x, rate = rate),
    sf = function(x, rate) stats::pexp(x, rate = rate, lower.tail = FALSE),
    quantile = function(p, rate) stats::qexp(p, rate = rate),
    params = list(rate = rate),
    support = c(0, Inf)
  )
}

#' Gamma Distribution Constructor
#'
#' @param shape Shape parameter.
#' @param scale Scale parameter.
#' @return A \code{gpci_dist_hybrid2} object for Gamma distribution.
#' @export
#' @examples
#' dist_g <- dist_gamma(shape = 3, scale = 2)
dist_gamma <- function(shape = 1, scale = 1) {
  define_distribution_hybrid2(
    name = "Gamma",
    pdf = function(x, shape, scale) stats::dgamma(x, shape = shape, scale = scale),
    cdf = function(x, shape, scale) stats::pgamma(x, shape = shape, scale = scale),
    sf = function(x, shape, scale) stats::pgamma(x, shape = shape, scale = scale, lower.tail = FALSE),
    quantile = function(p, shape, scale) stats::qgamma(p, shape = shape, scale = scale),
    params = list(shape = shape, scale = scale),
    support = c(0, Inf)
  )
}

#' Lognormal Distribution Constructor
#'
#' @param meanlog Mean of the logarithm.
#' @param sdlog Standard deviation of the logarithm.
#' @return A \code{gpci_dist_hybrid2} object for Lognormal distribution.
#' @export
#' @examples
#' dist_ln <- dist_lognormal(meanlog = 1, sdlog = 0.5)
dist_lognormal <- function(meanlog = 0, sdlog = 1) {
  define_distribution_hybrid2(
    name = "Lognormal",
    pdf = function(x, meanlog, sdlog) stats::dlnorm(x, meanlog = meanlog, sdlog = sdlog),
    cdf = function(x, meanlog, sdlog) stats::plnorm(x, meanlog = meanlog, sdlog = sdlog),
    sf = function(x, meanlog, sdlog) stats::plnorm(x, meanlog = meanlog, sdlog = sdlog, lower.tail = FALSE),
    quantile = function(p, meanlog, sdlog) stats::qlnorm(p, meanlog = meanlog, sdlog = sdlog),
    params = list(meanlog = meanlog, sdlog = sdlog),
    support = c(0, Inf)
  )
}

#' Logistic Distribution Constructor
#'
#' @param location Location parameter.
#' @param scale Scale parameter.
#' @return A \code{gpci_dist_hybrid2} object for Logistic distribution.
#' @export
#' @examples
#' dist_l <- dist_logistic(location = 0, scale = 1)
dist_logistic <- function(location = 0, scale = 1) {
  define_distribution_hybrid2(
    name = "Logistic",
    pdf = function(x, location, scale) stats::dlogis(x, location = location, scale = scale),
    cdf = function(x, location, scale) stats::plogis(x, location = location, scale = scale),
    sf = function(x, location, scale) stats::plogis(x, location = location, scale = scale, lower.tail = FALSE),
    quantile = function(p, location, scale) stats::qlogis(p, location = location, scale = scale),
    params = list(location = location, scale = scale),
    support = c(-Inf, Inf)
  )
}

#' Log-Logistic Distribution Constructor
#'
#' @param shape Shape parameter.
#' @param scale Scale parameter.
#' @return A \code{gpci_dist_hybrid2} object for Log-Logistic distribution.
#' @export
#' @examples
#' dist_ll <- dist_loglogistic(shape = 2, scale = 3)
dist_loglogistic <- function(shape = 1, scale = 1) {
  define_distribution_hybrid2(
    name = "LogLogistic",
    pdf = function(x, shape, scale) {
      z <- x / scale
      (shape / scale) * (z^(shape - 1)) / ((1 + z^shape)^2)
    },
    cdf = function(x, shape, scale) {
      z <- x / scale
      1 / (1 + z^(-shape))
    },
    sf = function(x, shape, scale) {
      z <- x / scale
      1 / (1 + z^shape)
    },
    quantile = function(p, shape, scale) {
      scale * (p / (1 - p))^(1 / shape)
    },
    params = list(shape = shape, scale = scale),
    support = c(0, Inf)
  )
}

#' Print Method for gpci_dist_hybrid2
#'
#' @param x An object of class \code{gpci_dist_hybrid2}.
#' @param ... Additional print arguments.
#' @return The invisible object \code{x}.
#' @export
print.gpci_dist_hybrid2 <- function(x, ...) {
  cat("--- Process Distribution Object ---\n")
  cat("Distribution: ", x$name, "\n")
  cat("Parameters:   ", paste(names(x$params), "=", round(unlist(x$params), 4), collapse = ", "), "\n")
  cat("Support:      [", x$support[1], ", ", x$support[2], "]\n")
  invisible(x)
}

#' Summary Method for gpci_dist_hybrid2
#'
#' @param object An object of class \code{gpci_dist_hybrid2}.
#' @param ... Additional arguments.
#' @return The invisible object \code{object}.
#' @export
summary.gpci_dist_hybrid2 <- function(object, ...) {
  print(object, ...)
  invisible(object)
}
