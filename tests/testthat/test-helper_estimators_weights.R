# Tests for R/helper_estimators_weights.R: calculateWeightsPCABlock() and the
# PLS mode "PCA" of calculateOuterWeightsPLS(), including constructs with a
# single indicator
#
# .approach_weights = "PCA" is tested in test-estimators_weights.R.

## Model with a single-indicator construct (from the issue report)
model_pca <- "
EXPE <~ expe1 + expe2 + expe3
QUAL <~ qual1
QUAL ~ EXPE
"

### calculateWeightsPCABlock() -------------------------------------------------
test_that("calculateWeightsPCABlock() returns 1 for a single indicator", {
  expect_equal(calculateWeightsPCABlock(matrix(1)), 1)
})

test_that("calculateWeightsPCABlock() reproduces closed-form solutions", {
  # Equicorrelation matrix with p = 3 and rho = 0.5:
  # v1 = (1, 1, 1) / sqrt(3), lambda1 = 1 + (p - 1) * rho = 2,
  # hence w = v1 / sqrt(lambda1) = 1 / sqrt(6)
  R3 <- matrix(0.5, 3, 3)
  diag(R3) <- 1
  expect_equal(calculateWeightsPCABlock(R3), rep(1 / sqrt(6), 3))

  # 2 x 2 matrix with r = 0.4: v1 = (1, 1) / sqrt(2), lambda1 = 1.4,
  # hence w = 1 / sqrt(2 * 1.4)
  R2 <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  expect_equal(calculateWeightsPCABlock(R2), rep(1 / sqrt(2.8), 2))
})

test_that("calculateWeightsPCABlock() weights have the defining properties", {
  S <- cor(satisfaction[, paste0("qual", 1:5)])
  w <- calculateWeightsPCABlock(S)
  lambda1 <- max(eigen(S, symmetric = TRUE, only.values = TRUE)$values)

  # Composite has unit variance
  expect_equal(drop(t(w) %*% S %*% w), 1)
  # w is proportional to the eigenvector of the largest eigenvalue
  expect_equal(unname(drop(S %*% w)), lambda1 * w)
  # Sign convention: weights sum to a positive value
  expect_gt(sum(w), 0)
})

test_that("calculateWeightsPCABlock() agrees with psych::principal()", {
  skip_if_not_installed("psych")
  S <- cor(satisfaction[, paste0("qual", 1:5)])
  expect_equal(calculateWeightsPCABlock(S),
               c(psych::principal(S, nfactors = 1)$weights))
})

### PLS mode "PCA" via csem() -------------------------------------------------
test_that("PLS mode 'PCA' works with a single-indicator construct", {
  res_mode <- csem(satisfaction, model_pca,
                   .PLS_modes = list(EXPE = "PCA", QUAL = "PCA"))
  res_pca  <- csem(satisfaction, model_pca, .approach_weights = "PCA")
  expect_s3_class(res_mode, "cSEMResults")
  expect_true(res_mode$Information$Weight_info$Convergence_status)

  W <- res_mode$Estimates$Weight_estimates
  expect_equal(W["QUAL", "qual1"], 1)
  # Mode "PCA" does not use the inner weights, so PLS-PM with mode "PCA" for
  # all blocks must reproduce .approach_weights = "PCA"
  expect_equal(W, res_pca$Estimates$Weight_estimates)
})

test_that("PLS mode 'PCA' for a single-indicator block can be mixed with other modes", {
  res <- csem(satisfaction, model_pca, .PLS_modes = list(QUAL = "PCA"))
  expect_s3_class(res, "cSEMResults")
  expect_equal(res$Estimates$Weight_estimates["QUAL", "qual1"], 1)
})
