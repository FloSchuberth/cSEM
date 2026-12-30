# Tests for R/postestimate_assess.R: assess()
#
# Sections
#   0. Fixtures (res_single_* and res_multi_* come from setup-main.R)
#   1. assess()
#      1a. single data set: reference values of all quality criteria
#      1b. additional arguments (bootstrap inference)
#      1c. multi-group and second-order objects
#
# The helpers called by assess() (calculateAVE(), calculateHTMT(), ...) are
# tested in test-helper_assess.R, print.cSEMAssess() in test-print.cSEMAssess.R.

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
  SAT  ~ QUAL + c4
  QUAL <~ qual1 + qual2 + qual3
  SAT  <~ sat1 + sat2 + sat3
  c1   <~ imag1 + imag2 + imag3
  c2   <~ expe1 + expe2 + expe3
  c3   <~ loy1 + loy2 + loy3
  c4   <~ c1 + c2 + c3
  "
  res <- csem(satisfaction, model)
  # All admissibility checks of both stages pass
  expect_equal(sum(unlist(verify(res))), 0)
  
  vif <- assess(res, .quality_criterion = "vif")$VIF
  expect_identical(rownames(vif), "SAT")
  expect_setequal(colnames(vif), c("QUAL", "c4"))
  
  # Two predictors: VIF = 1 / (1 - r^2)
  P <- res$Second_stage$Estimates$Construct_VCV
  i <- gsub("_temp", "", rownames(P))
  r <- P[i == "QUAL", i == "c4"]
  expect_equal(vif["SAT", "QUAL"], 1 / (1 - r^2))
  
  vif_summarize <- summarize(res)$Second_stage$Estimates$VIF
  expect_setequal(names(vif_summarize$SAT), c("QUAL", "c4"))
})

test_that("assess() works for the mixed approach", {
  # assess() warns that some criteria are not available for second-order models
  expect_s3_class(suppressWarnings(assess(res_single_2ndorder_mixed)), "cSEMAssess")
})
