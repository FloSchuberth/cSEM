# Tests for R/csem_fit.R: fit(), getIndicatorVCV() and getOriginalIndicators()
#
# res_single_2ndorder and res_single_2ndorder_mixed come from setup-main.R.

test_that("getIndicatorVCV() drops the repeated indicators of the mixed approach", {
  S_first_stage <- res_single_2ndorder_mixed$First_stage$Estimates$Indicator_VCV
  S             <- getIndicatorVCV(res_single_2ndorder_mixed)
  
  expect_true(any(grepl("_2nd_", colnames(S_first_stage))))
  expect_false(any(grepl("_2nd_", colnames(S))))
  expect_equal(S, cor(satisfaction[, colnames(S)]))
})

test_that("getIndicatorVCV() returns the full first-stage VCV for the 2stage approach", {
  expect_identical(getIndicatorVCV(res_single_2ndorder),
                   res_single_2ndorder$First_stage$Estimates$Indicator_VCV)
})

test_that("fit() of the mixed approach has the dimnames of the indicator VCV", {
  expect_equal(dimnames(fit(res_single_2ndorder_mixed)),
               dimnames(getIndicatorVCV(res_single_2ndorder_mixed)))
})

test_that("getOriginalIndicators() returns the indicators of the original model", {
  x <- getOriginalIndicators(res_single_2ndorder_mixed)
  
  expect_setequal(x, c(paste0("imag", 1:3), paste0("expe", 1:3),
                       paste0("sat", 1:4), paste0("loy", 1:4)))
  expect_identical(x, colnames(getIndicatorVCV(res_single_2ndorder_mixed)))
  expect_identical(getOriginalIndicators(res_single_2ndorder),
                   colnames(res_single_2ndorder$First_stage$Estimates$Indicator_VCV))
})
