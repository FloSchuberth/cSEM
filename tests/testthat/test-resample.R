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

test_that("the jackknife run count is correct for all object types", {
  model_comp <- "
  eta2 ~ eta1
  eta1 <~ y11 + y12 + y13
  eta2 <~ y21 + y22 + y23
  "
  
  ## Second stage jackknife after a first stage jackknife: N - 1 inner runs
  res <- csem(threecommonfactors[1:20, ], model_comp)
  out <- resamplecSEMResults(res, .resample_method = "jackknife",
                             .resample_method2 = "jackknife",
                             .handle_inadmissibles = "ignore")
  info <- out$Information$Information_resample
  expect_equal(info$Number_of_runs, 20)
  expect_equal(info$Number_of_runs2, 19)
  
  ## Second stage jackknife after a first stage bootstrap: N inner runs
  out <- resamplecSEMResults(res, .resample_method = "bootstrap", .R = 5,
                             .resample_method2 = "jackknife",
                             .handle_inadmissibles = "ignore")
  info <- out$Information$Information_resample
  expect_equal(info$Number_of_runs, 5)
  expect_equal(info$Number_of_runs2, 20)
  
  ## Multiple groups: one run per observation of each group
  res <- csem(list(threecommonfactors[1:20, ], threecommonfactors[21:50, ]),
              model_comp)
  out <- resamplecSEMResults(res, .resample_method = "jackknife",
                             .handle_inadmissibles = "ignore")
  expect_equal(out[[1]]$Information$Information_resample$Number_of_runs, 20)
  expect_equal(out[[2]]$Information$Information_resample$Number_of_runs, 30)
  
  ## Second-order model
  res <- csem(dat2ndorder1_a, model_2ndorder)
  out <- resamplecSEMResults(res, .resample_method = "jackknife",
                             .handle_inadmissibles = "ignore")
  info <- out$Second_stage$Information$Resamples$Information_resample
  expect_equal(info$Number_of_runs, 100)
})
