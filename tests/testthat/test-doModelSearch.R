model <- "
EXPE ~ IMAG
SAT ~ IMAG + EXPE
IMAG =~ imag1 + imag2 + imag3
EXPE =~ expe1 + expe2 + expe3
SAT =~ sat1 + sat2 + sat3
"

test_that("doModelSearch() estimates candidates with the settings of .object", {
  skip_if_not_installed("GA")
  res <- csem(satisfaction, model, .disattenuate = FALSE)
  out <- doModelSearch(res, .pop_size = 10, .n_generations = 5, .seed = 1)
  best <- csem(satisfaction, out$Inputcsem$model[[1]], .disattenuate = FALSE)
  bic <- calculateModelSelectionCriteria(best, .ms_criterion = "bic",
                                         .by_equation = FALSE,
                                         .only_structural = FALSE)
  expect_equal(unname(out$Results$best_fitness), unname(bic[[1]]))
})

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

test_that("doModelSearch() works for .id multi-group objects", {
  skip_if_not_installed("GA")
  res_mg <- csem(satisfaction_gender, model, .id = "gender",
                 .disattenuate = FALSE)
  out_mg <- doModelSearch(res_mg, .pop_size = 10, .n_generations = 3, .seed = 1)
  expect_s3_class(out_mg, "cSEMModelSearch_multi")
})

test_that("doModelSearch() stops for .approach_paths other than OLS", {
  res <- csem(satisfaction, model)
  res$Information$Arguments$.approach_paths <- "2SLS"
  expect_error(doModelSearch(res), "OLS")
})
