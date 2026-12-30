# Tests for summarize() and print.cSEMSummarize()
#
# Sections
#   0. Fixtures (res_single_*, res_multi_* and *_boot come from setup-main.R)
#   1. summarize()
#      1a. single-group models
#      1b. resampled single-group models
#      1c. multi-group models (list of data sets and .id)
#      1d. resampled multi-group models
#   2. print.cSEMSummarize()

# ==============================================================================
# 1. summarize()
# ==============================================================================

## 1a. Single-group models -----------------------------------------------------

test_that("summarize() works for single-group models", {
  for (res in list(res_single_linear, res_single_nonlinear)) {
    out <- summarize(res)
    expect_s3_class(out, "cSEMSummarize")
    expect_s3_class(out, "cSEMSummarize_default")
    expect_output(print(out))
  }
  for (res in list(res_single_2ndorder, res_single_nonlinear_2ndorder)) {
    out <- summarize(res)
    expect_s3_class(out, "cSEMSummarize")
    expect_s3_class(out, "cSEMSummarize_2ndorder")
    expect_output(print(out))
  }
})

## 1b. Resampled single-group models -------------------------------------------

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

## 1c. Multi-group models ------------------------------------------------------

test_that("summarize() returns one cSEMSummarize object per group", {
  # Groups from a list of data sets and from .id
  for (res in list(res_multi_linear, res_multi_nonlinear,
                   res_multi_id_linear, res_multi_id_nonlinear)) {
    out <- summarize(res)
    expect_type(out, "list")
    expect_length(out, length(res))
    for (g in out) {
      expect_s3_class(g, "cSEMSummarize")
      expect_s3_class(g, "cSEMSummarize_default")
      expect_output(print(g))
    }
  }
  for (res in list(res_multi_2ndorder, res_multi_nonlinear_2ndorder,
                   res_multi_id_2ndorder)) {
    out <- summarize(res)
    expect_type(out, "list")
    expect_length(out, length(res))
    for (g in out) {
      expect_s3_class(g, "cSEMSummarize")
      expect_s3_class(g, "cSEMSummarize_2ndorder")
      expect_output(print(g))
    }
  }
})

## 1d. Resampled multi-group models --------------------------------------------

test_that("summarize() works for resampled multi-group models", {
  for (res in list(res_multi_linear_boot, res_multi_nonlinear_boot,
                   res_multi_id_linear_boot, res_multi_id_nonlinear_boot)) {
    out <- summarize(res)
    expect_type(out, "list")
    expect_length(out, length(res))
    for (g in out) {
      expect_s3_class(g, "cSEMSummarize_resampled")
      expect_s3_class(g, "cSEMSummarize_default")
      expect_output(print(g))
    }
  }
  for (res in list(res_multi_2ndorder_boot, res_multi_nonlinear_2ndorder_boot,
                   res_multi_id_2ndorder_boot)) {
    out <- summarize(res)
    expect_type(out, "list")
    expect_length(out, length(res))
    for (g in out) {
      expect_s3_class(g, "cSEMSummarize_resampled")
      expect_s3_class(g, "cSEMSummarize_2ndorder")
      expect_output(print(g))
    }
  }
})

# ==============================================================================
# 2. print.cSEMSummarize()
# ==============================================================================

test_that("print() of summarize() with several CIs points to all intervals", {
  s <- summarize(res_single_linear_boot, .ci = c("CI_percentile", "CI_basic"))
  printed <- capture.output(print(s))
  expect_false(any(grepl("xxx", printed, fixed = TRUE)))
  expect_true(any(grepl("only the first confidence interval", printed,
                        fixed = TRUE)))
})
