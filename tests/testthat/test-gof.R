test_that("Goodness-of-fit testing integration works with gofPHCS", {
  d_exp <- dist_exponential(rate = 0.5)
  x <- c(0.2, 0.5, 0.8, 1.1)
  fit <- capability_hybrid2(x = x, r = 3, tc = 1.0, n = 10, distribution = d_exp, USL = 3, LSL = 0)
  
  gof_res <- gof_test_hybrid2(fit, p.method = "montecarlo", nsim = 20)
  expect_s3_class(gof_res, "gpci_gof_hybrid2")
  expect_output(print(gof_res))
  expect_output(summary(gof_res))
})
