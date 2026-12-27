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
      testOMF(
        .object = res,
        .R      = 4,
        .handle_inadmissibles = "replace" # to make sure there are enough admissibles
    )
  })
  
  test_that(paste("All arguments of testOMF work for DGP: ", i),  {
      testOMF(
        .object = res,
        .R      = 4,
        .fit_measures = TRUE,
        .alpha  = c(0.1, 0.05),
        .handle_inadmissibles = "replace", # to make sure there are enough admissibles
        .seed   = 2010
      )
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

test_that("testOMF() handles singular bootstrap subsamples", {
  set.seed(123)
  n <- 20
  y22 <- rnorm(n)
  y23 <- rnorm(n)
  eta1_lat <- rnorm(n)
  eta2_lat <- 0.3 * y23 + rnorm(n, sd = 0.5)
  df_bin <- data.frame(
    y11 = eta1_lat + rnorm(n, sd = 0.3),
    y12 = eta1_lat + rnorm(n, sd = 0.3),
    y13 = eta1_lat + rnorm(n, sd = 0.3),
    y21 = c(rep(0, 18), 1, 1),
    y22 = y22,
    y23 = y23,
    y31 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3),
    y32 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3),
    y33 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3)
  )
  model_comp <- "
  eta2 ~ eta1
  eta3 ~ eta1 + eta2
  eta1 <~ y11 + y12 + y13
  eta2 <~ y21 + y22 + y23
  eta3 <~ y31 + y32 + y33
  "
  res_omf <- csem(df_bin, model_comp)
  expect_equal(sum(unlist(verify(res_omf))), 0)

  w_drop <- testthat::capture_warnings(
    out_drop <- testOMF(res_omf, .R = 20, .seed = 1, .handle_inadmissibles = "drop")
  )
  expect_true(any(grepl("bootstrap run\\(s\\) produced an error and were dropped", w_drop)))
  expect_lt(out_drop$Information$Number_admissibles, 20)
  expect_gte(out_drop$Information$Number_admissibles, 3)

  w_rep <- testthat::capture_warnings(
    out_rep <- testOMF(res_omf, .R = 20, .seed = 1, .handle_inadmissibles = "replace")
  )
  expect_true(any(grepl("bootstrap run\\(s\\) produced an error and were treated as inadmissible", w_rep)))
  expect_equal(out_rep$Information$Number_admissibles, 20)
})


