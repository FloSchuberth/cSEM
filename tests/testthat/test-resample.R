## reverseSign() ---------------------------------------------------------------
test_that("reverseSign() returns all estimates if no sign differs", {
  expect_equal(cSEM:::reverseSign(res_single_linear, summarize(res_single_linear)),
               cSEM:::selectAndVectorize(res_single_linear))
  expect_equal(cSEM:::reverseSign(res_single_2ndorder, summarize(res_single_2ndorder)),
               cSEM:::selectAndVectorize(res_single_2ndorder))
})

test_that("reverseSign() flips only parameters whose sign differs", {
  x_ref <- cSEM:::selectAndVectorize(res_single_linear)
  s     <- summarize(res_single_linear)
  s$Estimates$Path_estimates$Estimate[1]   <- -s$Estimates$Path_estimates$Estimate[1]
  s$Estimates$Weight_estimates$Estimate[1] <- -s$Estimates$Weight_estimates$Estimate[1]
  out <- cSEM:::reverseSign(res_single_linear, s)
  
  expect_equal(out$Path_estimates[1], -x_ref$Path_estimates[1])
  expect_equal(out$Path_estimates[-1], x_ref$Path_estimates[-1])
  expect_equal(out$Weight_estimates[1], -x_ref$Weight_estimates[1])
  expect_equal(out$Weight_estimates[-1], x_ref$Weight_estimates[-1])
  # Effects must not follow the weight flip
  expect_equal(out$Total_effect, x_ref$Total_effect)
  expect_equal(out$Indirect_effect, x_ref$Indirect_effect)
})

## Subsample errors (e.g., singularity) ----------------------------------------
make_singular_resample_data <- function() {
  set.seed(123)
  n <- 20
  y21 <- rnorm(n)
  y22 <- y21
  y22[20] <- y22[20] + 1
  y23 <- rnorm(n)
  eta1_lat <- rnorm(n)
  eta2_lat <- 0.5 * y21 + 0.3 * y23 + rnorm(n, sd = 0.5)
  data.frame(
    y11 = eta1_lat + rnorm(n, sd = 0.3),
    y12 = eta1_lat + rnorm(n, sd = 0.3),
    y13 = eta1_lat + rnorm(n, sd = 0.3),
    y21 = y21,
    y22 = y22,
    y23 = y23,
    y31 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3),
    y32 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3),
    y33 = 0.6 * eta1_lat + 0.5 * eta2_lat + rnorm(n, sd = 0.3)
  )
}

test_that("resamplecSEMResults() handles singular subsamples in jackknife and bootstrap", {
  df_col <- make_singular_resample_data()
  res <- csem(df_col, model_linear)
  expect_equal(sum(unlist(verify(res))), 0)

  # Jackknife: dropping row 20 makes y21 and y22 perfectly collinear
  expect_warning(
    r_jack <- resamplecSEMResults(
      res,
      .resample_method = "jackknife",
      .handle_inadmissibles = "drop"
    ),
    "1 jackknife run\\(s\\) produced an error and were dropped"
  )
  n_jack <- r_jack$Information$Information_resample$Number_of_admissibles
  expect_lt(n_jack, nrow(df_col))
  expect_equal(nrow(r_jack$Estimates$Estimates_resample$Estimates1$Path_estimates$Resampled), n_jack)

  # Bootstrap: drop
  expect_warning(
    r_drop <- resamplecSEMResults(
      res,
      .resample_method = "bootstrap",
      .R = 30,
      .seed = 1,
      .handle_inadmissibles = "drop"
    ),
    "bootstrap run\\(s\\) produced an error and were dropped"
  )
  n_drop <- r_drop$Information$Information_resample$Number_of_admissibles
  expect_lt(n_drop, 30)
  expect_gte(n_drop, 3)
  expect_equal(nrow(r_drop$Estimates$Estimates_resample$Estimates1$Path_estimates$Resampled), n_drop)
  expect_no_error(infer(r_drop, .quantity = c("mean", "sd")))

  # Bootstrap: ignore still drops runs that errored (no estimates exist)
  expect_warning(
    r_ign <- resamplecSEMResults(
      res,
      .resample_method = "bootstrap",
      .R = 30,
      .seed = 1,
      .handle_inadmissibles = "ignore"
    ),
    "bootstrap run\\(s\\) produced an error and were dropped"
  )
  n_ign <- r_ign$Information$Information_resample$Number_of_admissibles
  expect_lt(n_ign, 30)
  expect_equal(nrow(r_ign$Estimates$Estimates_resample$Estimates1$Path_estimates$Resampled), n_ign)

  # Bootstrap: replace reaches .R admissible results
  expect_warning(
    r_rep <- resamplecSEMResults(
      res,
      .resample_method = "bootstrap",
      .R = 30,
      .seed = 1,
      .handle_inadmissibles = "replace"
    ),
    "bootstrap run\\(s\\) produced an error and were treated as inadmissible"
  )
  expect_equal(r_rep$Information$Information_resample$Number_of_admissibles, 30)
  expect_equal(nrow(r_rep$Estimates$Estimates_resample$Estimates1$Path_estimates$Resampled), 30)
})

test_that("resamplecSEMResults() handles constant-indicator bootstrap subsamples", {
  df_bin <- make_singular_resample_data()
  df_bin$y21 <- c(rep(0, 18), 1, 1)
  res_bin <- csem(df_bin, model_linear)
  expect_equal(sum(unlist(verify(res_bin))), 0)

  w <- testthat::capture_warnings(
    r_bin <- resamplecSEMResults(
      res_bin,
      .resample_method = "bootstrap",
      .R = 20,
      .seed = 1,
      .handle_inadmissibles = "drop"
    )
  )
  expect_true(any(grepl("bootstrap run\\(s\\) produced an error and were dropped", w)))
  n_bin <- r_bin$Information$Information_resample$Number_of_admissibles
  expect_lt(n_bin, 20)
  expect_gte(n_bin, 3)
  expect_equal(nrow(r_bin$Estimates$Estimates_resample$Estimates1$Path_estimates$Resampled), n_bin)
})

test_that("resamplecSEMResults() does not swallow errors from .user_funs", {
  df_col <- make_singular_resample_data()
  res <- csem(df_col, model_linear)
  expect_error(
    resamplecSEMResults(
      res,
      .resample_method = "bootstrap",
      .R = 5,
      .seed = 1,
      .user_funs = function(.object) stop("user_fun failure")
    ),
    "user_fun failure"
  )
})