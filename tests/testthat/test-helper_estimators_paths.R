test_that("CubicCubic() divides the third moments of the proxies by Q^3", {
  # Skewed constructs: A is a standardized Bernoulli(p), B a standardized
  # Binomial(2, p) sharing its first draw with A. Errors are normal.
  withr::local_seed(1)
  n  <- 1e6
  p  <- 0.2
  Q  <- c(A = 0.8, B = 0.75)
  b1 <- rbinom(n, 1, p)
  b2 <- rbinom(n, 1, p)
  eta_A <- (b1 - p) / sqrt(p * (1 - p))
  eta_B <- (b1 + b2 - 2 * p) / sqrt(2 * p * (1 - p))
  H <- cbind(A = Q[["A"]] * eta_A + rnorm(n, sd = sqrt(1 - Q[["A"]]^2)),
             B = Q[["B"]] * eta_B + rnorm(n, sd = sqrt(1 - Q[["B"]]^2)))
  
  # Population Cov(eta_A^3, eta_B^3) from the joint distribution (7.1816)
  grid <- expand.grid(b1 = 0:1, b2 = 0:1)
  prob <- ifelse(grid$b1 == 1, p, 1 - p) * ifelse(grid$b2 == 1, p, 1 - p)
  a    <- (grid$b1 - p) / sqrt(p * (1 - p))
  b    <- (grid$b1 + grid$b2 - 2 * p) / sqrt(2 * p * (1 - p))
  pop  <- sum(prob * a^3 * b^3) - sum(prob * a^3) * sum(prob * b^3)
  
  expect_equal(unname(CubicCubic("A.A.A", "B.B.B", .Q = Q, .H = H)), pop,
               tolerance = 0.05)
})
