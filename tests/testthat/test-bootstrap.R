test_that("Bootstrap confidence intervals compute correctly across all methods", {
  d_exp <- dist_exponential(rate = 1)
  x <- c(0.2, 0.4, 0.7, 1.1)
  fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 8, distribution = d_exp, USL = 3, LSL = 0)
  
  methods <- c("percentile", "normal", "basic", "BCp", "BCa", "studentized")
  for (mth in methods) {
    ci <- boot_ci_hybrid2(fit, B = 30, alpha = c(0.10, 0.05, 0.01), method = mth, type = "parametric")
    expect_s3_class(ci, "gpci_ci_hybrid2")
    expect_true(is.data.frame(ci$ci_table))
    expect_true(all(is.finite(ci$ci_table$lower)))
    expect_true(all(is.finite(ci$ci_table$upper)))
  }
  
  # Non-parametric bootstrap
  ci_np <- boot_ci_hybrid2(fit, B = 30, alpha = c(0.10, 0.05, 0.01), method = "percentile", type = "nonparametric")
  expect_s3_class(ci_np, "gpci_ci_hybrid2")
  expect_true(all(is.finite(ci_np$ci_table$lower)))
})
