# Tests for R/helper_resample.R: reverseSign()
#
# res_single_linear and res_single_2ndorder come from setup-main.R.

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
