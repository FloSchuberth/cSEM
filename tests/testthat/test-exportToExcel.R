# Tests for exportToExcel()
# The models are the same as in test-00_csem.R (DGP_linear_3commonfactors and 
# DGP_2ndorder - Common factor of common factors). All files are written to a 
# temporary folder that is deleted at the end of each test.

test_that("exportToExcel() works for the linear model with three common factors", {
  skip_if_not_installed("openxlsx")
  
  load(file = "../data/DGP_linear_3commonfactors.RData")
  dat <- MASS::mvrnorm(300, rep(0, nrow(Sigma$Sigma)), 
                       Sigma = Sigma$Sigma, empirical = TRUE)
  
  out_dir <- tempfile()
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE))
  
  approaches <- c("PLS-PM", "GSCA", "SUMCORR", "MAXVAR", "MINVAR", "GENVAR",
                  "SSQCORR", "PCA", "unit", "bartlett", "regression")
  
  for(i in approaches) {
    res <- csem(dat, model_Sigma, .approach_weights = i, 
                .dominant_indicators = c("eta1" = "y11", "eta2" = "y21", "eta3" = "y31"))
    
    expect_error(exportToExcel(assess(res), .filename = paste0("test_assess_", i, ".xlsx"),
                               .path = out_dir), NA)
    expect_error(exportToExcel(summarize(res), .filename = paste0("test_summarize_", i, ".xlsx"),
                               .path = out_dir), NA)
    expect_error(exportToExcel(predict(res, .handle_inadmissibles = "ignore"), 
                               .filename = paste0("test_predict_", i, ".xlsx"),
                               .path = out_dir), NA)
    expect_error(exportToExcel(testOMF(res, .R = 10), .filename = paste0("test_testOMF_", i, ".xlsx"),
                               .path = out_dir), NA)
  }
  expect_length(list.files(out_dir, pattern = "\\.xlsx$"), 4 * length(approaches))
})

test_that("exportToExcel() works for second-order models", {
  skip_if_not_installed("openxlsx")
  
  load(file = "../data/DGP_2ndorder_cf_of_cfs.RData")
  dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)
  res <- csem(dat, model_Sigma)
  
  out_dir <- tempfile()
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE))
  
  expect_error(exportToExcel(summarize(res), .filename = "test_summarize.xlsx", .path = out_dir), NA)
  expect_error(exportToExcel(assess(res), .filename = "test_assess.xlsx", .path = out_dir), NA)
  expect_error(exportToExcel(testOMF(res, .R = 20), .filename = "test_testOMF.xlsx", .path = out_dir), NA)
  expect_true(length(list.files(out_dir, pattern = "\\.xlsx$")) > 0)
})

test_that("exportToExcel() works without an HTMT", {
  skip_if_not_installed("openxlsx")
  model <- "
  eta2 ~ eta1
  eta1 <~ y11 + y12 + y13
  eta2 <~ y21 + y22 + y23
  "
  out <- assess(csem(threecommonfactors, model))
  out_dir <- tempfile()
  dir.create(out_dir)
  on.exit(unlink(out_dir, recursive = TRUE))
  expect_error(exportToExcel(out, .filename = "assess.xlsx", .path = out_dir), NA)
  expect_true(file.exists(file.path(out_dir, "assess.xlsx")))
})