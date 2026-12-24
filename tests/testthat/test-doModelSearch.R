test_that("doModelSearch() estimates candidates with the settings of .object", {
  skip_if_not_installed("GA")
  model <- "
  EXPE ~ IMAG
  SAT ~ IMAG + EXPE
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  SAT =~ sat1 + sat2 + sat3
  "
  res <- csem(satisfaction, model, .disattenuate = FALSE)
  out <- doModelSearch(res, .pop_size = 10, .n_generations = 5, .seed = 1)
  best <- csem(satisfaction, out$Inputcsem$model[[1]], .disattenuate = FALSE)
  bic <- calculateModelSelectionCriteria(best, .ms_criterion = "bic",
                                         .by_equation = FALSE,
                                         .only_structural = FALSE)

  expect_equal(unname(out$Results$best_fitness), unname(bic[[1]]))
})
