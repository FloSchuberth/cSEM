# Tests for R/print.cSEMNonlinearEffects.R: print.cSEMNonlinearEffects()
#
# The test also covers plot.cSEMNonlinearEffects() (R/plot.cSEMNonlinearEffects.R),
# since both use the same multi-group object.

test_that("print() and plot() work for multi-group results", {
  skip_if_not_installed("rootSolve")
  skip_if_not_installed("ggplot2")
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
  out <- doNonlinearEffectsAnalysis(res, "SAT", "IMAG", "EXPE", .n_steps = 10)
  
  expect_output(print(out), "Group: a")
  expect_output(print(out), "Group: b")
  
  p <- plot(out, .plot_type = "floodlight")
  expect_named(p, c("a", "b"))
  expect_s3_class(p$a, "ggplot")
})
