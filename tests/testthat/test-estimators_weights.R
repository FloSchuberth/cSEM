# Tests for R/estimators_weights.R: calculateWeightsKettenring() and
# calculateWeightsPCA()
#
# calculateWeightsPCABlock() and the PLS mode "PCA" are tested in
# test-helper_estimators_weights.R.

# ==============================================================================
# Fixtures
# ==============================================================================
## Kettenring's approaches on the satisfaction data
model_kettenring <- "
IMAG <~ imag1 + imag2 + imag3 + imag4
EXPE <~ expe1 + expe2
QUAL <~ qual1 + qual2 + qual3
IMAG ~~ EXPE
IMAG ~~ QUAL
EXPE ~~ QUAL
"
approaches_kettenring <- c("SUMCORR", "MAXVAR", "SSQCORR", "MINVAR", "GENVAR")

fit_kettenring <- function() {
  res <- lapply(approaches_kettenring, function(a) {
    withr::local_seed(1)
    csem(satisfaction, model_kettenring, .approach_weights = a)
  })
  names(res) <- approaches_kettenring
  res
}

# ==============================================================================
# Kettenring's criteria
# ==============================================================================
test_that("GENVAR and SSQCORR optimize their criterion", {
  res_kettenring <- fit_kettenring()
  P    <- lapply(res_kettenring, function(x) x$Estimates$Proxy_VCV)
  ssq  <- sapply(P, function(x) sum(x^2))
  dets <- sapply(P, det)
  
  # Each criterion beats the solutions of the other criteria. For this model,
  # the criteria lead to clearly different solutions.
  expect_true(all(ssq["SSQCORR"] > ssq[setdiff(approaches_kettenring, "SSQCORR")]))
  expect_true(all(dets["GENVAR"] < dets[setdiff(approaches_kettenring, "GENVAR")]))
  
  # Optima of an independent implementation (multistart optimization over
  # the unit spheres of the block-specific weights)
  expect_equal(unname(dets["GENVAR"]), 0.2113091, tolerance = 1e-5)
  expect_equal(unname(ssq["SSQCORR"]), 5.3923942, tolerance = 1e-5)
})

test_that("Kettenring's approaches return weights with positive loading sums", {
  res_kettenring <- fit_kettenring()
  for(a in approaches_kettenring) {
    loading_sums <- rowSums(res_kettenring[[a]]$Estimates$Loading_estimates)
    if(a == "SUMCORR") {
      expect_gt(sum(loading_sums), 0)
    } else {
      expect_true(all(loading_sums > 0), label = a)
    }
  }
})

# ==============================================================================
# .approach_weights = "PCA", including constructs with a single indicator
# ==============================================================================

## Model with a single-indicator construct (from the issue report)
model_pca <- "
EXPE <~ expe1 + expe2 + expe3
QUAL <~ qual1
QUAL ~ EXPE
"

ind_expe <- c("expe1", "expe2", "expe3")

test_that(".approach_weights = 'PCA' works with a single-indicator construct", {
  res <- csem(satisfaction, model_pca, .approach_weights = "PCA")
  expect_s3_class(res, "cSEMResults")

  W <- res$Estimates$Weight_estimates
  S <- res$Estimates$Indicator_VCV

  expect_equal(W["QUAL", "qual1"], 1)
  expect_equal(unname(W["EXPE", ind_expe]),
               calculateWeightsPCABlock(S[ind_expe, ind_expe]))
  # All composites have unit variance
  expect_equal(unname(apply(res$Estimates$Construct_scores, 2, var)), rep(1, 2))
  expect_true(all(res$Information$Weight_info$Modes == "PCA"))
})
