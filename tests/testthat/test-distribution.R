test_that("Predefined distribution constructors work properly", {
  d_norm <- dist_normal(mean = 5, sd = 1.5)
  expect_s3_class(d_norm, "gpci_dist_hybrid2")
  expect_equal(d_norm$name, "Normal")
  expect_equal(d_norm$params$mean, 5)
  expect_equal(d_norm$params$sd, 1.5)
  expect_equal(d_norm$cdf(5, 5, 1.5), 0.5)
  
  d_weib <- dist_weibull(shape = 2, scale = 4)
  expect_s3_class(d_weib, "gpci_dist_hybrid2")
  expect_equal(d_weib$name, "Weibull")
  
  d_exp <- dist_exponential(rate = 0.5)
  expect_s3_class(d_exp, "gpci_dist_hybrid2")
  
  d_gam <- dist_gamma(shape = 2, scale = 3)
  expect_s3_class(d_gam, "gpci_dist_hybrid2")
  
  d_ln <- dist_lognormal(meanlog = 1, sdlog = 0.5)
  expect_s3_class(d_ln, "gpci_dist_hybrid2")
  
  d_logis <- dist_logistic(location = 2, scale = 1)
  expect_s3_class(d_logis, "gpci_dist_hybrid2")
  
  d_ll <- dist_loglogistic(shape = 2, scale = 3)
  expect_s3_class(d_ll, "gpci_dist_hybrid2")
})

test_that("Custom distribution definitions with partial specifications work", {
  # Specifying only survival function
  d_cust_sf <- define_distribution_hybrid2(
    name = "CustomExpSF",
    sf = function(x, rate) exp(-rate * x),
    params = list(rate = 0.2),
    support = c(0, Inf)
  )
  expect_s3_class(d_cust_sf, "gpci_dist_hybrid2")
  expect_equal(d_cust_sf$cdf(0, 0.2), 0)
  expect_true(abs(d_cust_sf$quantile(0.5, 0.2) - log(2)/0.2) < 1e-2)
  
  # Specifying only PDF
  d_cust_pdf <- define_distribution_hybrid2(
    name = "CustomNormPDF",
    pdf = function(x, mean, sd) stats::dnorm(x, mean, sd),
    params = list(mean = 0, sd = 1),
    support = c(-Inf, Inf)
  )
  expect_s3_class(d_cust_pdf, "gpci_dist_hybrid2")
  expect_true(abs(d_cust_pdf$cdf(0, 0, 1) - 0.5) < 1e-2)
})
