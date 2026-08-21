test_that("Process capability indices evaluate accurately without NA/NaN", {
  d_norm <- dist_normal(mean = 10, sd = 2)
  x_norm <- c(8.2, 8.9, 9.4, 10.1, 10.5, 11.2)
  
  res <- capability_hybrid2(
    x = x_norm, r = 4, tc = 11.0, n = 15,
    distribution = d_norm,
    USL = 16, LSL = 4, target = 10,
    indices = c("Cpy", "Spmk", "CpTk", "Cpc", "CNpmc", "CNpmkc", "CNpk", "Cp", "Cpk", "Cpu", "Cpl", "Cpm", "Cpmk", "Cp_uv"),
    mode = "moments"
  )
  
  expect_s3_class(res, "gpcifit_hybrid2")
  expect_true(length(res$estimates) == 14)
  expect_false(any(is.na(res$estimates)))
  expect_false(any(is.nan(res$estimates)))
  expect_true(all(is.finite(res$estimates)))
  expect_true(res$estimates["Cpy"] > 0)
  expect_true(res$estimates["Cp"] > 0)
  expect_true(res$estimates["Cpk"] > 0)
  
  # Quantile mode
  res_q <- capability_hybrid2(
    x = x_norm, r = 4, tc = 11.0, n = 15,
    distribution = d_norm,
    USL = 16, LSL = 4, target = 10,
    indices = c("Cp_q", "Cpk_q", "Cpu_q", "Cpl_q", "Cpm_q", "Cpmk_q", "CNp_uv"),
    mode = "quantile"
  )
  expect_s3_class(res_q, "gpcifit_hybrid2")
  expect_true(all(is.finite(res_q$estimates)))
  
  # Test S3 methods
  expect_output(print(res))
  expect_output(summary(res))
  expect_true(is.numeric(coef(res, what = "indices")))
  expect_true(is.numeric(coef(res, what = "parameters")))
})
