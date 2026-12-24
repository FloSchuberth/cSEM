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

## Number of runs -------------------------------------------------------------
test_that("the jackknife reports one run per observation", {
  res <- csem(threecommonfactors[1:50, ], "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  ")
  out <- resamplecSEMResults(res, .resample_method = "jackknife")
  info <- out$Information$Information_resample
  
  expect_equal(info$Number_of_runs, 50)
  expect_equal(info$Number_of_admissibles, 50)
})
