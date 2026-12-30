# Tests for R/postestimate_infer.R: infer()
#
# The BCa interval is tested in test-helper_infer.R.

test_that("infer() runs for all quantities", {
  quantities <- c("mean", "sd", "bias", "CI_standard_z", "CI_standard_t",
                  "CI_percentile", "CI_basic", "CI_bc", "CI_bca")
  expect_no_error(infer(res_single_linear_boot))
  for(q in quantities) {
    expect_no_error(infer(res_single_linear_boot, .quantity = q))
    expect_no_error(infer(res_single_2ndorder_boot, .quantity = q))
  }
})