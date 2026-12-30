# Tests for R/print.cSEMSummarize.R: print.cSEMSummarize()
#
# res_single_linear_boot comes from setup-main.R.

test_that("print() of summarize() with several CIs points to all intervals", {
  s <- summarize(res_single_linear_boot, .ci = c("CI_percentile", "CI_basic"))
  printed <- capture.output(print(s))
  expect_false(any(grepl("xxx", printed, fixed = TRUE)))
  expect_true(any(grepl("only the first confidence interval", printed,
                        fixed = TRUE)))
})
