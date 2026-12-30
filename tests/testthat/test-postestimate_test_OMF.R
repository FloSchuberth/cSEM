DGPs <- list.files("../data/", pattern = "DGP_")
# DGPs <- list.files("tests/data/", pattern = "DGP_")

for(i in DGPs) {
  ## Model and Sigma matrix
  load(paste0("../data/", i))
  # load(paste0("tests/data/", i))
  
  ## Draw data
  dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)
  
  ## Estimate
  res <- csem(dat, model_Sigma) 
  
  ## Test
  test_that(paste("testOMF works for DGP: ", i, "with default values"),  {
    out <- testOMF(
      .object = res,
      .R      = 4,
      .handle_inadmissibles = "replace" # to make sure there are enough admissibles
    )
    expect_s3_class(out, "cSEMTestOMF")
    # default .alpha = 0.05: one column of critical values and decisions
    expect_equal(ncol(out$Critical_value), 1)
    expect_type(out$Decision, "logical")
    expect_true(all(is.finite(out$Test_statistic)))
    expect_equal(out$Information$Number_admissibles, 4)
  })
  
  test_that(paste("All arguments of testOMF work for DGP: ", i),  {
    out <- testOMF(
      .object = res,
      .R      = 4,
      .fit_measures = TRUE,
      .alpha  = c(0.1, 0.05),
      .handle_inadmissibles = "replace", # to make sure there are enough admissibles
      .seed   = 2010
    )
    expect_s3_class(out, "cSEMTestOMF")
    # two significance levels: two columns
    expect_equal(ncol(out$Critical_value), 2)
    expect_equal(dim(out$Decision), dim(out$Critical_value))
    # .fit_measures = TRUE adds the goodness-of-fit indices
    expect_true(all(c("GFI", "CFI", "IFI", "NFI", "NNFI") %in% 
                      rownames(out$Critical_value)))
    expect_equal(out$Information$Seed, 2010)
  })
}

## Checks that dont need to be checked for all DGPS:

test_that(paste(".seed in testOMF works corretly"),  {
  # Save .Random.seed before calling testOMF()
  r1 <- .Random.seed
  
  a <- testOMF(
    .object = res,
    .R      = 10,
    .seed   = 1303
  )
  
  # Save after calling testOMF()
  r2 <- .Random.seed
  
  b <- testOMF(
    .object = res,
    .R      = 10,
    .seed   = 1303
  )
  
  # .seed should produce the same results
  expect_equal(a$Information$Bootstrap_values, b$Information$Bootstrap_values)
  # .seed does not affect the global seed
  expect_identical(r1, r2)
})

test_that("testOMF() works for the mixed approach", {
  out <- testOMF(res_single_2ndorder_mixed, .R = 4,
                 .handle_inadmissibles = "replace", .seed = 1)
  expect_equal(out$Test_statistic[["dL"]], calculateDL(res_single_2ndorder_mixed))
  expect_true(all(is.finite(out$Critical_value)))
})
