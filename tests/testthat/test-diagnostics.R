test_that("Performance diagnostics evaluate SE, Bias, MSE, and Coverage Probabilities", {
  d_exp <- dist_exponential(rate = 1)
  x <- c(0.25, 0.45, 0.70, 1.05)
  fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 8, distribution = d_exp, USL = 3, LSL = 0)
  
  diag <- compute_diagnostics_hybrid2(fit, B = 25, true_params = c(rate = 1))
  expect_s3_class(diag, "gpci_diagnostics_hybrid2")
  expect_true(is.numeric(diag$se_params))
  expect_true(is.numeric(diag$mse_params))
  expect_true(is.numeric(diag$se_indices))
  expect_true(is.numeric(diag$mse_indices))
  expect_true(length(diag$coverage_params) > 0)
  
  expect_output(print(diag))
  expect_output(summary(diag))
})
