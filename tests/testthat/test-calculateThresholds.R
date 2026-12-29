test_that("calculateThresholds() keeps empty categories", {
  x <- factor(c(2, 2, 4, 4), levels = 1:4, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), c(-Inf, 0, 0))
  
  x <- factor(c(1, 1, 2, 2), levels = 1:3, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), c(0, Inf))
  
  x <- factor(c(1, NA, 2, 2), levels = 1:2, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), qnorm(1/3))
})

test_that("calculateThresholds() equals the thresholds of polychor()", {
  set.seed(1)
  x <- factor(sample(1:4, 200, replace = TRUE), levels = 1:4, ordered = TRUE)
  y <- factor(sample(1:3, 200, replace = TRUE), levels = 1:3, ordered = TRUE)
  rho <- cSEM:::polychor(x, y, thresholds = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), attr(rho, "thr.x"))
  expect_equal(cSEM:::calculateThresholds(y), attr(rho, "thr.y"))
})
