# Tests for R/helper_doModelSearch.R: calculateFitness()

model <- "
EXPE ~ IMAG
SAT ~ IMAG + EXPE
IMAG =~ imag1 + imag2 + imag3
EXPE =~ expe1 + expe2 + expe3
SAT =~ sat1 + sat2 + sat3
"

test_that("calculateFitness() reproduces the fitness of .object for its own structure", {
  res <- csem(satisfaction, model, .disattenuate = FALSE,
              .PLS_weight_scheme_inner = "factorial")
  m <- res$Information$Model
  f <- calculateFitness(.matrix_vector = as.vector(t(m$structural)),
                        .args = res$Information$Arguments,
                        .model_org = m,
                        .only_structural = FALSE,
                        .ms_criterion = "bic",
                        .fbar = -1e5)
  bic <- calculateModelSelectionCriteria(res, .ms_criterion = "bic",
                                         .by_equation = FALSE,
                                         .only_structural = FALSE)
  expect_equal(unname(f), -unname(bic[[1]]))
})
