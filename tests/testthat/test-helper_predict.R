# Tests for R/helper_predict.R: calculateUM(), calculateUR(), calculateUD()
# and calculateq2()

### Decomposition of the MSE into UM, UR and UD (#659)
test_that("the UM, UR and UD proportions of predict() add up to one", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  out <- predict(csem(satisfaction, model), .benchmark = "unit",
                 .test_data = satisfaction[201:250, ])
  m <- out$Prediction_metrics
  
  expect_equal(m$UM_target + m$UR_target + m$UD_target, rep(1, 3))
  expect_equal(m$UM_benchmark + m$UR_benchmark + m$UD_benchmark, rep(1, 3))
  
  # UD = (1 - r^2) * var(a) / ((mean(p) - mean(a))^2 + var(a - p)), with the
  # MSE recomputed from a - p instead of taken from calculateMSE2()
  p <- out$Predictions_target[[1]]
  a <- out$Actual[[1]]
  ud <- sapply(m$Name, function(x) {
    (1 - cor(p[, x], a[, x])^2) * var(a[, x]) /
      ((mean(p[, x]) - mean(a[, x]))^2 + var(a[, x] - p[, x]))
  })
  expect_equal(m$UD_target, unname(ud))
})

test_that("calculateq2() pairs NA rows of target and mean benchmark", {
  res <- cbind(a = c(1, -1, 2, NA))
  mb  <- cbind(a = c(2,  1, 3, 4))
  # Rows 1 to 3 only: 1 - (1 + 1 + 4) / (4 + 1 + 9)
  expect_equal(cSEM:::calculateq2(res, mb), c(a = 1 - 6 / 14))
  # All target residuals NA: NaN instead of 1
  expect_true(is.nan(cSEM:::calculateq2(res * NA, mb)))
})
