## Model shared by the equation-assignment tests
model_sat <- "
  EXPE ~ IMAG
  QUAL ~ EXPE
  SAT  ~ IMAG + QUAL
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3
  QUAL <~ qual1 + qual2 + qual3
  SAT  <~ sat1 + sat2 + sat3
"

test_that("testHausman() works if only some equations have instruments", {
  res <- csem(satisfaction, model_sat, .approach_paths = "2SLS",
              .instruments = list(SAT = c("IMAG", "EXPE")))
  out <- testHausman(res, .R = 10, .seed = 1)
  
  # Control function regression on the construct scores as reference
  s <- as.data.frame(res$Estimates$Construct_scores)
  s$Resid_QUAL <- stats::resid(stats::lm(QUAL ~ IMAG + EXPE, data = s))
  ref <- stats::coef(stats::lm(SAT ~ IMAG + QUAL + Resid_QUAL, data = s))[-1]
  
  expect_named(out$Regressions, "SAT")
  expect_equal(out$Regressions$SAT$Name, names(ref))
  expect_equal(out$Regressions$SAT$Estimate, unname(ref))
})

test_that("testHausman() assigns coefficients with several instrumented equations", {
  res <- csem(satisfaction, model_sat, .approach_paths = "2SLS",
              .instruments = list(QUAL = "IMAG", SAT = c("IMAG", "EXPE")))
  # The only internal instrument for QUAL ~ EXPE is IMAG. Its 2SLS
  # estimate exceeds 1, so the solution is inadmissible (status 5).
  # The test only checks the assignment of the point estimates, which
  # do not depend on admissibility or resampling.
  out <- suppressWarnings(
    testHausman(res, .R = 10, .seed = 1, .handle_inadmissibles = "ignore"))
  
  # Control function regressions on the construct scores as reference
  s <- as.data.frame(res$Estimates$Construct_scores)
  s$Resid_EXPE <- stats::resid(stats::lm(EXPE ~ IMAG, data = s))
  s$Resid_QUAL <- stats::resid(stats::lm(QUAL ~ IMAG + EXPE, data = s))
  ref_q <- stats::coef(stats::lm(QUAL ~ EXPE + Resid_EXPE, data = s))[-1]
  ref_s <- stats::coef(stats::lm(SAT ~ IMAG + QUAL + Resid_QUAL, data = s))[-1]
  
  expect_named(out$Regressions, c("QUAL", "SAT"))
  expect_equal(out$Regressions$QUAL$Name, names(ref_q))
  expect_equal(out$Regressions$QUAL$Estimate, unname(ref_q))
  expect_equal(out$Regressions$SAT$Name, names(ref_s))
  expect_equal(out$Regressions$SAT$Estimate, unname(ref_s))
})

test_that("testHausman() stops without instrumented 2SLS equations", {
  # OLS with instruments: csem() warns that the instruments are ignored
  res_ols <- suppressWarnings(
    csem(satisfaction, model_sat, .approach_paths = "OLS",
         .instruments = list(SAT = c("IMAG", "EXPE"))))
  expect_error(testHausman(res_ols, .R = 10),
               "requires a model estimated by 2SLS")
})

test_that("testHausman() strips only the equation prefix from labels", {
  # The name of the dependent construct (AT) also occurs inside the name
  # of a regressor (SAT_I)
  res <- csem(satisfaction,
              "EXPE  ~ SAT_I
               QUAL  ~ EXPE
               AT    ~ SAT_I + QUAL
               SAT_I <~ imag1 + imag2 + imag3
               EXPE  <~ expe1 + expe2 + expe3
               QUAL  <~ qual1 + qual2 + qual3
               AT    <~ sat1 + sat2 + sat3",
              .approach_paths = "2SLS",
              .instruments = list(AT = c("SAT_I", "EXPE")))
  out <- testHausman(res, .R = 10, .seed = 1)
  
  expect_setequal(out$Regressions$AT$Name, c("SAT_I", "QUAL", "Resid_QUAL"))
})