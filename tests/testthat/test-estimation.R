test_that("Parameter estimation works under Hybrid Type-II Censoring", {
  d_exp <- dist_exponential(rate = 1)
  # Data with x_r < tc (Case 1)
  x1 <- c(0.15, 0.32, 0.55, 0.88, 1.20)
  fit1 <- fit_distribution_hybrid2(x = x1, r = 3, tc = 1.5, n = 10, distribution = d_exp)
  expect_s3_class(fit1, "gpci_dist_hybrid2")
  expect_true(is.numeric(fit1$params$rate))
  expect_true(fit1$params$rate > 0)
  expect_true(is.matrix(attr(fit1, "vcov")))
  expect_true(length(attr(fit1, "std_errs")) == 1)
  
  # Data with x_r > tc (Case 2)
  x2 <- c(0.4, 0.9, 1.6, 2.3)
  fit2 <- fit_distribution_hybrid2(x = x2, r = 4, tc = 1.2, n = 10, distribution = d_exp)
  expect_s3_class(fit2, "gpci_dist_hybrid2")
  expect_true(fit2$params$rate > 0)
})

test_that("Input validation handles edge cases and invalid parameters", {
  d_exp <- dist_exponential(rate = 1)
  expect_error(fit_distribution_hybrid2(x = numeric(0), r = 3, tc = 1.0, n = 10, distribution = d_exp))
  expect_error(fit_distribution_hybrid2(x = c(0.1, 0.2), r = 5, tc = 1.0, n = 10, distribution = d_exp))
  expect_error(fit_distribution_hybrid2(x = c(0.1, 0.2), r = 2, tc = -1, n = 10, distribution = d_exp))
})
