# Tests for R/estimators_paths.R: estimatePath()

# ==============================================================================
# Adjusted R2 of nonlinear models
# ==============================================================================
test_that("The adjusted R2 of a nonlinear model counts all regressors", {
  model <- "
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3
  QUAL <~ qual1 + qual2 + qual3
  EXPE ~ IMAG
  QUAL ~ EXPE + IMAG + IMAG.IMAG
  "
  r <- csem(satisfaction, model, .disattenuate = FALSE)
  n <- nrow(satisfaction)
  k <- c(EXPE = 1, QUAL = 3)[names(r$Estimates$R2)]
  expect_equal(r$Estimates$R2adj, 
               1 - (1 - r$Estimates$R2) * (n - 1) / (n - k - 1))
})

# ==============================================================================
# Replacement approach
# ==============================================================================
test_that("The replacement approach recovers the population path coefficients", {
  # population: E1 = .3 X1 + .2 X2 + .15 (X1^2 - 1), E2 = .5 E1 + .2 X1 + .1 X2
  withr::local_seed(1)
  n  <- 1e5
  X  <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .4, .4, 1), 2))
  s1 <- .3 * X[, 1] + .2 * X[, 2] + .15 * (X[, 1]^2 - 1)
  E1 <- s1 + rnorm(n, sd = sqrt(1 - var(s1)))
  s2 <- .5 * E1 + .2 * X[, 1] + .1 * X[, 2]
  E2 <- s2 + rnorm(n, sd = sqrt(1 - var(s2)))
  ind <- function(f) sapply(c(.8, .75, .7), function(l) l * f + rnorm(n, sd = sqrt(1 - l^2)))
  d <- as.data.frame(cbind(ind(X[, 1]), ind(X[, 2]), ind(E1), ind(E2)))
  names(d) <- paste0(rep(c("a", "b", "c", "e"), each = 3), 1:3)
  model <- "
  X1 =~ a1 + a2 + a3
  X2 =~ b1 + b2 + b3
  E1 =~ c1 + c2 + c3
  E2 =~ e1 + e2 + e3
  E1 ~ X1 + X2 + X1.X1
  E2 ~ E1 + X1 + X2
  "
  r <- csem(d, model, .approach_nl = "replace", .normality = TRUE)
  P <- r$Estimates$Path_estimates
  expect_equal(unname(P["E1", c("X1", "X2", "X1.X1")]), c(.3, .2, .15), 
               tolerance = 0.03)
  expect_equal(unname(P["E2", c("E1", "X1", "X2")]), c(.5, .2, .1),
               tolerance = 0.03)
  
  # Construct names containing "_" and "zeta" must not be mistaken for 
  # structural error terms (zeta_<name>): E_zeta checks the mapping of the 
  # error variance, X_zeta the detection of error terms
  model_us <- gsub("X2", "X_zeta", gsub("E1", "E_zeta", model))
  r_us <- csem(d, model_us, .approach_nl = "replace", .normality = TRUE)
  expect_equal(unname(r_us$Estimates$Path_estimates), unname(P))
  
  # Adjusted R2 counts the intercept (E2 goes through the replace loop,
  # E1 through the default nonlinear expression)
  k <- c(E1 = 3, E2 = 3)[names(r$Estimates$R2)]
  expect_equal(r$Estimates$R2adj,
               1 - (1 - r$Estimates$R2) * (n - 1) / (n - k - 1))
})

test_that("The replacement approach handles nonlinear terms of endogenous constructs", {
  # population: E1 = .4 X1 + .3 X2, E2 = .4 E1 + .2 X1 + .15 (E1 X1 - E[E1 X1])
  withr::local_seed(2)
  n   <- 1e5
  X   <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .4, .4, 1), 2))
  s1  <- .4 * X[, 1] + .3 * X[, 2]
  E1  <- s1 + rnorm(n, sd = sqrt(1 - var(s1)))
  int <- E1 * X[, 1]
  s2  <- .4 * E1 + .2 * X[, 1] + .15 * (int - mean(int))
  E2  <- s2 + rnorm(n, sd = sqrt(1 - var(s2)))
  ind <- function(f) sapply(c(.8, .75, .7), function(l) l * f + rnorm(n, sd = sqrt(1 - l^2)))
  d <- as.data.frame(cbind(ind(X[, 1]), ind(X[, 2]), ind(E1), ind(E2)))
  names(d) <- paste0(rep(c("a", "b", "c", "e"), each = 3), 1:3)
  model <- "
  X1 =~ a1 + a2 + a3
  X2 =~ b1 + b2 + b3
  E1 =~ c1 + c2 + c3
  E2 =~ e1 + e2 + e3
  E1 ~ X1 + X2
  E2 ~ E1 + X1 + E1.X1
  "
  r <- csem(d, model, .approach_nl = "replace", .normality = TRUE)
  P <- r$Estimates$Path_estimates
  expect_equal(unname(P["E1", c("X1", "X2")]), c(.4, .3), tolerance = 0.03)
  expect_equal(unname(P["E2", c("E1", "X1", "E1.X1")]), c(.4, .2, .15), 
               tolerance = 0.03)
})

# ==============================================================================
# VIF with 2SLS
# ==============================================================================
test_that("The 2SLS VIF refers to the regressors of the second stage", {
  model <- "
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3
  QUAL <~ qual1 + qual2 + qual3
  VAL  <~ val1 + val2 + val3
  SAT  <~ sat1 + sat2 + sat3
  EXPE ~ IMAG
  QUAL ~ IMAG
  VAL  ~ IMAG
  SAT  ~ EXPE + QUAL + VAL
  "
  r <- csem(satisfaction, model, .disattenuate = FALSE,
            .approach_paths = "2SLS",
            .instruments = list(SAT = c("IMAG", "QUAL", "VAL")))
  H <- as.data.frame(r$Estimates$Construct_scores)
  X_hat <- cbind(EXPE = fitted(lm(EXPE ~ IMAG + QUAL + VAL, H)),
                 QUAL = H$QUAL, VAL = H$VAL)
  vif <- diag(solve(cor(X_hat)))
  expect_equal(r$Estimates$VIF$SAT[names(vif)], vif)
  # assess() lists only the regressors of SAT, not the instruments
  a <- assess(r, .quality_criterion = "vif")
  expect_setequal(colnames(a$VIF), c("EXPE", "QUAL", "VAL"))
})
