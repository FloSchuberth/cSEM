# ==============================================================================
# Tests
# ==============================================================================
test_that("summarize() works for single-group models", {
  for (res in list(res_single_linear, res_single_nonlinear)) {
    out <- summarize(res)
    expect_s3_class(out, c("cSEMSummarize", "cSEMSummarize_default"))
    expect_output(print(out))
  }
  for (res in list(res_single_2ndorder, res_single_nonlinear_2ndorder)) {
    out <- summarize(res)
    expect_s3_class(out, c("cSEMSummarize", "cSEMSummarize_2ndorder"))
    expect_output(print(out))
  }
})

test_that("summarize() works for resampled single-group models", {
  for (res in list(res_single_linear_boot, res_single_nonlinear_boot)) {
    out <- summarize(res)
    expect_s3_class(out, "cSEMSummarize_resampled")
    expect_s3_class(out, "cSEMSummarize_default")
    expect_output(print(out))
  }
  for (res in list(res_single_2ndorder_boot, res_single_nonlinear_2ndorder_boot)) {
    out <- summarize(res)
    expect_s3_class(out, "cSEMSummarize_resampled")
    expect_s3_class(out, "cSEMSummarize_2ndorder")
    expect_output(print(out))
  }
})

test_that("summarize() returns one cSEMSummarize object per group", {
  for (res in list(res_multi_linear, res_multi_2ndorder)) {
    out <- summarize(res)
    expect_type(out, "list")
    expect_length(out, length(res))
    for (g in out) expect_s3_class(g, "cSEMSummarize")
  }
})