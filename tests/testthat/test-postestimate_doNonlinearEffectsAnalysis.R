# Tests for R/postestimate_doNonlinearEffectsAnalysis.R:
# doNonlinearEffectsAnalysis()
#
# print() and plot() of the results are tested in
# test-print.cSEMNonlinearEffects.R.

test_that("doNonlinearEffectsAnalysis() passes all arguments to each group", {
  skip_if_not_installed("rootSolve")
  model <- "
  SAT ~ IMAG + EXPE + IMAG.EXPE
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  SAT =~ sat1 + sat2 + sat3
  "
  dat <- satisfaction
  dat$group <- rep(c("a", "b"), length.out = nrow(dat))
  res <- csem(dat, model, .id = "group", .resample_method = "bootstrap",
              .R = 20, .seed = 1, .handle_inadmissibles = "ignore")
  analyze <- function(x) {
    doNonlinearEffectsAnalysis(x, "SAT", "IMAG", "EXPE", .n_steps = 10,
                               .values_moderator = c(-1, 1),
                               .value_independent = 1, .alpha = 0.2)
  }

  expect_equal(unclass(analyze(res))$a, analyze(res$a))
})

test_that("doNonlinearEffectsAnalysis() keeps the second-order approach when it resamples", {
  skip_if_not_installed("rootSolve")
  args_used <- NULL
  local_mocked_bindings(csem = function(...) {
    args_used <<- list(...)
    stop("csem() called")
  })
  expect_error(doNonlinearEffectsAnalysis(res_single_2ndorder_mixed, "LOY", "SAT", "QUAL"),
               "csem() called", fixed = TRUE)
  expect_equal(args_used$.approach_2ndorder, "mixed")
  expect_equal(args_used$.resample_method, "bootstrap")
})
