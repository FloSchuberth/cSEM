# Tests for assess() and its helpers
#
# Sections
#   0. Fixtures (res_single_* and res_multi_* come from setup-main.R)
#   1. assess()
#      1a. single data set: reference values of all quality criteria
#      1b. additional arguments (bootstrap inference)
#      1c. multi-group and second-order objects
#   2. Helper functions
#      2a. calculateAVE()
#      2b. calculateCN() and calculateDf()
#      2c. calculatef2()
#      2d. calculateGoF() and calculateRelativeGoF()
#      2e. calculateGFI()
#   3. print.cSEMAssess()
#
# The HTMT/HTMT2 helpers and the asymptotic CI of the HTMT are tested in
# test-helper_assess.R.

# ==============================================================================
# 0. Fixtures
# ==============================================================================

model_linear <- "
# Structural model
eta2 ~ eta1
eta3 ~ eta1 + eta2

# (Reflective) measurement model
eta1 =~ y11 + y12 + y13
eta2 <~ y21 + y22 + y23
eta3 =~ y31 + y32 + y33
"

res <- csem(threecommonfactors, model_linear, .PLS_weight_scheme_inner = "factorial")
a   <- assess(res, .only_common_factors = FALSE)

# ==============================================================================
# 1. assess()
# ==============================================================================

## 1a. Reference values --------------------------------------------------------

test_that("assess() works for all choices of .quality_criterion", {
  expect_identical(class(a), "cSEMAssess")
  expect_equal(unname(a$AVE), c(0.4802837, 0.6318118, 0.5557484), tolerance = 1e-07)
  expect_equal(unname(a$AIC), c(-209.8370237, -318.7730588), tolerance = 1e-07)
  expect_equal(unname(a$AICc), c(292.2113634, 183.3077493), tolerance = 1e-07)
  expect_equal(unname(a$AICu), c(-207.8330130, -315.7640227), tolerance = 1e-07)
  expect_equal(unname(a$BIC), c(-201.4078075, -306.1292345), tolerance = 1e-07)
  expect_equal(unname(a$FPE), c(0.6572610489, 0.5285880026), tolerance = 1e-07)
  expect_equal(unname(a$GM), c(511.4292162, 517.6438243), tolerance = 1e-07)
  expect_equal(unname(a$HQ), c(-206.5294131, -313.8116428), tolerance = 1e-07)
  expect_equal(unname(a$HQc), c(-206.4704807, -313.7009215), tolerance = 1e-07)
  expect_equal(unname(a$Mallows_Cp), c(3, 5), tolerance = 1e-07)
  expect_equal(unname(a$RhoC), c(0.7339026, 0.8329352, 0.7883384), tolerance = 1e-07)
  expect_equal(unname(a$RhoC_mm), c(0.7341254, 0.9446712, 0.7876519), tolerance = 1e-07)
  expect_equal(unname(a$RhoC_weighted), c(0.7388285, 1.0000000, 0.7958698), tolerance = 1e-07)
  expect_equal(unname(a$RhoC_weighted_mm), c(0.7388285, 0.8845458, 0.7958698), tolerance = 1e-07)
  expect_equal(unname(a$DG), 0.005499167, tolerance = 1e-07)
  expect_equal(unname(a$DL), 0.010414836, tolerance = 1e-07)
  expect_equal(unname(a$DML), 0.02928953, tolerance = 1e-07)
  expect_equal(unname(a$Df), 22, tolerance = 1e-07)
  expect_equal(unname(c(a$F2)), c(0.53061872, 0.34344601, 0,
                                  0.06958792, 0.00000000, 0),
               tolerance = 1e-07)
  expect_equal(unname(a$Chi_square), 14.61547, tolerance = 1e-05)
  expect_equal(unname(a$Chi_square_df), 0.6643398, tolerance = 1e-07)
  expect_equal(unname(a$CFI), 1, tolerance = 1e-07)
  expect_equal(unname(a$GFI), 0.9934548, tolerance = 1e-07)
  expect_equal(unname(a$CN), 1159.24462058346, tolerance = 1e-07)
  expect_equal(unname(a$IFI), 1.005165, tolerance = 1e-06)
  expect_equal(unname(a$NFI), 0.9899318, tolerance = 1e-07)
  expect_equal(unname(a$NNFI), 1, tolerance = 1e-06)
  expect_equal(unname(a$RMSEA), 0, tolerance = 1e-07)
  expect_equal(unname(a$RMS_theta), 0.08470806, tolerance = 1e-07)
  expect_equal(unname(a$SRMR), 0.01521318, tolerance = 1e-06)
  expect_equal(unname(c(a$`Fornell-Larcker`)), c(0.4802837, 0.3466694, 0.4402532,
                                                 0.3466694, 0.6318118, 0.2969352,
                                                 0.4402532, 0.2969352, 0.5557484),
               tolerance = 1e-07)
  expect_equal(unname(a$GoF), 0.4784006, tolerance = 1e-07)
  expect_equal(unname(c(a$HTMT$htmts)), c(1, 0.6782752, 0.6668841,
                                          0, 1.0000000, 0.6124418,
                                          0, 0.0000000, 1.0000000), tolerance = 1e-07)
  expect_equal(unname(c(a$HTMT2$htmts)), c(1.0000000, 0.6724003, 0.6652760,
                                           0.0000000, 1.0000000, 0.5958725,
                                           0.0000000, 0.0000000, 1.0000000), tolerance = 1e-07)
  expect_equal(unname(a$R2), c(0.3466694, 0.4766706), tolerance = 1e-07)
  expect_equal(unname(a$R2_adj), c(0.3453575, 0.4745646), tolerance = 1e-07)
  expect_equal(unname(a$RhoT), c(0.7317595, 0.7280738, 0.7859542), tolerance = 1e-07)
  expect_equal(unname(a$RhoT_weighted), c(0.7288400, 0.6637134, 0.7821770), tolerance = 1e-07)
  expect_equal(unname(c(a$VIF)), c(1.530619, 1.530619), tolerance = 1e-06)
  expect_equal(unname(c(a$VIF_modeB)), c(1.271908, 1.619737, 1.620424), tolerance = 1e-06)
})

## 1b. Additional arguments ----------------------------------------------------

test_that("assess() runs with bootstrap inference and additional arguments", {
  # .inference = "bootstrap" here, the asymptotic pipeline is tested in
  # test-helper_assess.R. .absolute = TRUE warns once for the HTMT and once
  # for the HTMT2.
  w <- capture_warnings(
    out <- assess(res,
                  .absolute             = TRUE,
                  .alpha                = 0.05,
                  .ci                   = "CI_percentile",
                  .closed_form_ci       = FALSE,
                  .handle_inadmissibles = "drop",
                  .inference            = "bootstrap",
                  .null_model           = FALSE,
                  .R                    = 199,
                  .saturated            = FALSE,
                  .seed                 = NULL,
                  .type_gfi             = "ML",
                  .type_vcv             = "indicator")
  )
  expect_s3_class(out, "cSEMAssess")
  expect_length(w, 2)
  expect_match(w, "set .absolute to FALSE", fixed = TRUE)
})

## 1c. Multi-group and second-order objects ------------------------------------

test_that("assess() works for list of data", {
  expect_equal(class(assess(res_multi_linear)), "list")
  expect_error(assess(res_multi_nonlinear))
  
  # RMS_theta, Fornell-Larcker and HTMT are skipped for each of the 2 groups
  w <- capture_warnings(out <- assess(res_multi_2ndorder))
  expect_equal(class(out), "list")
  expect_length(w, 6)
  expect_match(w, "not supported for models containing second-order constructs",
               fixed = TRUE)
})

test_that("VIFs of second-order models carry no '_temp' suffix", {
  model <- "
  LOY ~ c4 + IMAG
  c4   =~ EXPE + VAL
  EXPE =~ expe1 + expe2 + expe3
  VAL  =~ val1 + val2 + val3
  IMAG =~ imag1 + imag2 + imag3
  LOY  =~ loy1 + loy2 + loy3
  "
  res <- csem(satisfaction, model)
  vif <- assess(res, .quality_criterion = "vif")$VIF
  expect_identical(rownames(vif), "LOY")
  expect_setequal(colnames(vif), c("c4", "IMAG"))
  
  # Two predictors: VIF = 1 / (1 - r^2)
  P <- res$Second_stage$Estimates$Construct_VCV
  i <- gsub("_temp", "", rownames(P))
  r <- P[i == "c4", i == "IMAG"]
  expect_equal(vif["LOY", "c4"], 1 / (1 - r^2))
  
  vif_summarize <- summarize(res)$Second_stage$Estimates$VIF
  expect_setequal(names(vif_summarize$LOY), c("c4", "IMAG"))
})

# ==============================================================================
# 2. Helper functions
# ==============================================================================

## 2a. calculateAVE() ----------------------------------------------------------

test_that("calculateAVE() returns the correct output", {
  expect_length(calculateAVE(res_single_linear), 2)
  expect_named(calculateAVE(res_single_linear), c("eta1", "eta3"))
  expect_length(calculateAVE(res_single_nonlinear), 2)
  expect_named(calculateAVE(res_single_nonlinear), c("eta1", "eta3"))
  expect_length(calculateAVE(res_single_2ndorder), 3)
  expect_named(calculateAVE(res_single_2ndorder), c("eta1", "eta2", "c4"))
  
  expect_equal(class(calculateAVE(res_multi_linear)), "list")
  expect_equal(class(calculateAVE(res_multi_nonlinear)), "list")
  expect_equal(class(calculateAVE(res_multi_2ndorder)), "list")
})

## 2b. calculateCN() and calculateDf() -----------------------------------------

test_that("calculateDf() returns the correct output", {
  expect_identical(calculateDf(res_single_linear), 22)
  expect_warning(calculateDf(res_single_nonlinear))
  expect_identical(calculateDf(res_single_2ndorder), 132)
  expect_warning(calculateDf(res_single_nonlinear_2ndorder))
  
  expect_identical(unlist(calculateDf(res_multi_linear)),
                   c("group1" = 22, "group2" = 22, "group3" = 22))
  # one warning per group
  w <- capture_warnings(calculateDf(res_multi_nonlinear))
  expect_length(w, 3)
  expect_match(w, "experimental", fixed = TRUE)
  expect_identical(unlist(calculateDf(res_multi_2ndorder)),
                   c("group1" = 132, "group2" = 132))
})

test_that("calculateCN() and calculateDf() pass their arguments to each group", {
  expect_equal(calculateCN(res_multi_linear, .alpha = 0.01),
               lapply(res_multi_linear, calculateCN, .alpha = 0.01))
  # 9 indicators: 9 * 8 / 2 correlations
  expect_equal(unlist(calculateDf(res_multi_linear, .null_model = TRUE)),
               c("group1" = 36, "group2" = 36, "group3" = 36))
})

test_that("calculateDf() passes .null_model to each group of a second-order model", {
  expect_equal(calculateDf(res_multi_2ndorder, .null_model = TRUE),
               lapply(res_multi_2ndorder, calculateDf, .null_model = TRUE))
})

test_that("calculateDf() counts each error correlation once in 2nd-order models", {
  model <- "
  SAT ~ QUAL + c4
  QUAL =~ qual1 + qual2 + qual3
  SAT  =~ sat1 + sat2 + sat3
  c1 =~ imag1 + imag2 + imag3
  c2 =~ expe1 + expe2 + expe3
  c3 =~ loy1 + loy2 + loy3
  c4 =~ c1 + c2 + c3
  "
  # 105 correlations, 15 + 3 loadings, 2 paths, 1 correlation of QUAL and c4
  expect_equal(calculateDf(csem(satisfaction, model)), 84)
  model <- paste(model, "imag1 ~~ imag2")
  expect_equal(calculateDf(csem(satisfaction, model)), 83)
  model <- paste(model, "\n  expe1 ~~ expe2")
  expect_equal(calculateDf(csem(satisfaction, model)), 82)
})

test_that("calculateDf() counts 2nd-stage error correlations per block", {
  model <- "
  c1 =~ imag1 + imag2 + imag3
  c2 =~ expe1 + expe2 + expe3
  c3 =~ qual1 + qual2 + qual3
  c5 =~ val1 + val2 + val3
  c6 =~ sat1 + sat2 + sat3
  c7 =~ loy1 + loy2 + loy3
  c4 =~ c1 + c2 + c3
  c8 =~ c5 + c6 + c7
  c8 ~ c4
  "
  # 153 correlations, 18 + 6 loadings, 1 path; lavaan::sem() gives 128 and 127
  expect_equal(calculateDf(csem(satisfaction, model)), 128)
  model <- paste(model, "c1 ~~ c2")
  expect_equal(calculateDf(csem(satisfaction, model)), 127)
})

## 2c. calculatef2() -----------------------------------------------------------

test_that("calculatef2() returns the correct output", {
  expect_true(inherits(calculatef2(res_single_linear), "matrix"))
  expect_true(inherits(calculatef2(res_single_nonlinear), "matrix"))
  expect_true(inherits(calculatef2(res_single_2ndorder), "matrix"))
  expect_true(inherits(calculatef2(res_single_nonlinear_2ndorder), "matrix"))
  
  expect_equal(class(calculatef2(res_multi_linear)), "list")
  expect_equal(class(calculatef2(res_multi_nonlinear)), "list")
  expect_equal(class(calculatef2(res_multi_2ndorder)), "list")
})

## 2d. calculateGoF() and calculateRelativeGoF() -------------------------------

test_that("calculateRelativeGoF() returns the value of Henseler & Sarstedt (2013)", {
  # Correlation matrix of Table 2
  l <- c(0.6, 0.7, 0.8)
  S <- kronecker(matrix(c(1, 0.6, 0.36, 0.6, 1, 0.6, 0.36, 0.6, 1), 3), tcrossprod(l))
  diag(S) <- 1
  dimnames(S) <- rep(list(paste0("x", 1:9)), 2)
  X <- MASS::mvrnorm(100, rep(0, 9), S, empirical = TRUE)
  model <- "
  e2 ~ e1
  e3 ~ e1 + e2
  e1 =~ x1 + x2 + x3
  e2 =~ x4 + x5 + x6
  e3 =~ x7 + x8 + x9
  "
  res <- csem(X, model, .disattenuate = FALSE)
  # Table 1, Model 1
  expect_equal(round(calculateGoF(res), 3), 0.371)
  expect_equal(round(calculateRelativeGoF(res), 3), 0.987)
})

test_that("calculateRelativeGoF() returns a real number for one predictor indicator", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1
  EXPE =~ expe1 + expe2 + expe3 + expe4 + expe5
  "
  res <- csem(satisfaction, model, .disattenuate = FALSE)
  expect_type(calculateRelativeGoF(res), "double")
})

test_that("calculateRelativeGoF() relates each block to its largest eigenvalue", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3 + expe4
  "
  res <- csem(satisfaction, model, .approach_weights = "PCA",
              .disattenuate = FALSE)
  # PCA weights maximize the sum of squared loadings of each block, so the
  # outer model term is 1
  X <- res$Information$Data
  r <- cancor(X[, paste0("expe", 1:4)], X[, paste0("imag", 1:3)])$cor[1]
  expect_equal(calculateRelativeGoF(res),
               sqrt(unname(res$Estimates$R2) / r^2))
})

test_that("calculateRelativeGoF() warns only for disattenuated common factors", {
  model_cf <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3 + expe4
  "
  model_co <- "
  EXPE ~ IMAG
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3 + expe4
  "
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_cf)),
                 "disattenuated")
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_cf,
                                           .disattenuate = FALSE)),
                 regexp = NA)
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_co)),
                 regexp = NA)
})

## 2e. calculateGFI() ----------------------------------------------------------

test_that("calculateGFI() returns the correct output", {
  expect_length(calculateGFI(res_single_linear), 1)
  expect_length(calculateGFI(res_single_linear, .type = "ULS"), 1)
  expect_error(calculateGFI(res_single_nonlinear))
  expect_error(calculateGFI(res_single_nonlinear, .type = "ULS"))
  expect_length(calculateGFI(res_single_2ndorder), 1)
  expect_length(calculateGFI(res_single_2ndorder, .type = "ULS"), 1)
})

test_that("calculateGFI() uses tr(A^2) for ML and GLS", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  "
  res <- csem(satisfaction, model)
  S <- res$Estimates$Indicator_VCV
  Sigma <- fit(res)
  
  # GFI with the symmetric matrices W^-1/2 X W^-1/2, see the vignette "Using assess"
  gfi <- function(W) {
    e <- eigen(W, symmetric = TRUE)
    root <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)
    1 - sum((root %*% (S - Sigma) %*% root)^2) / sum((root %*% S %*% root)^2)
  }
  expect_equal(calculateGFI(res), gfi(Sigma))
  expect_equal(calculateGFI(res, .type_gfi = "GLS"), gfi(S))
  expect_equal(calculateGFI(res, .type_gfi = "ULS"), gfi(diag(nrow(S))))
})

# ==============================================================================
# 3. print.cSEMAssess()
# ==============================================================================

test_that("print() works without an HTMT, i.e. with less than two common factors", {
  models <- list(
    # no common factor
    "eta2 ~ eta1
     eta1 <~ y11 + y12 + y13
     eta2 <~ y21 + y22 + y23",
    # one common factor
    "eta2 ~ eta1
     eta1 <~ y11 + y12 + y13
     eta2 =~ y21 + y22 + y23"
  )
  for(model in models) {
    out <- assess(csem(threecommonfactors, model))
    expect_null(out$HTMT$htmts)
    expect_null(out$HTMT2$htmts)
    # An error in print() fails the test at this line
    printed <- capture.output(print(out))
    expect_false(any(grepl("HTMT matrix|HTMT2 matrix", printed)))
    expect_true(any(grepl("HTMT and HTMT2 could not be computed", printed)))
  }
})

test_that("print() still shows the HTMT with at least two common factors", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  printed <- capture.output(print(assess(csem(threecommonfactors, model))))
  expect_true(any(grepl("HTMT matrix", printed)))
  expect_true(any(grepl("HTMT2 matrix", printed)))
  expect_false(any(grepl("could not be computed", printed)))
})