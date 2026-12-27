## The first stage of .approach_2ndorder = "mixed" contains repeated indicators
model_mixed <- "
SAT ~ QUAL
LOY ~ SAT + QUAL

QUAL <~ IMAG + EXPE
IMAG <~ imag1 + imag2 + imag3
EXPE <~ expe1 + expe2 + expe3
SAT  <~ sat1 + sat2 + sat3 + sat4
LOY  <~ loy1 + loy2 + loy3 + loy4
"
res_mixed  <- csem(satisfaction, model_mixed, .approach_2ndorder = "mixed")
res_2stage <- csem(satisfaction, model_mixed, .approach_2ndorder = "2stage")

# Two groups
groups <- split(satisfaction, rep(1:2, length.out = nrow(satisfaction)))

test_that("Fit measures leave out repeated indicators", {
  Sigma <- fit(res_mixed)
  S     <- cor(satisfaction[, colnames(Sigma)])
  S_inv <- S %*% solve(Sigma)
  
  expect_equal(calculateDf(res_mixed), calculateDf(res_2stage))
  expect_equal(calculateDL(res_mixed), 0.5 * sum((S - Sigma)^2))
  expect_equal(calculateDML(res_mixed), sum(diag(S_inv)) - log(det(S_inv)) - nrow(S))
  expect_equal(calculateSRMR(res_mixed), 
               sqrt(mean((S - Sigma)[lower.tri(S, diag = TRUE)]^2)))
  # assess() warns that some criteria are not available for second-order models
  expect_s3_class(suppressWarnings(assess(res_mixed)), "cSEMAssess")
})

test_that("testOMF() works for the mixed approach", {
  out <- testOMF(res_mixed, .R = 4, .handle_inadmissibles = "replace", .seed = 1)
  expect_equal(out$Test_statistic[["dL"]], calculateDL(res_mixed))
})

test_that("Groups are resampled for the mixed approach", {
  args  <- list(.model = model_mixed, .approach_2ndorder = "mixed", 
                .resample_method = "bootstrap", .R = 5, .seed = 1)
  multi  <- summarize(do.call(csem, c(list(groups), args)))
  single <- summarize(do.call(csem, c(list(groups[[1]]), args)))
  
  expect_equal(multi[[1]]$Second_stage$Estimates$Path_estimates,
               single$Second_stage$Estimates$Path_estimates)
})

test_that("testMGD() uses the mixed approach in the permutation runs", {
  permutation_values <- lapply(c("mixed", "2stage"), function(x) {
    out <- testMGD(csem(groups, model_mixed, .approach_2ndorder = x), 
                   .approach_mgd = "Klesel", .R_permutation = 5, 
                   .handle_inadmissibles = "replace", .seed = 1, .verbose = FALSE)
    out$Information$Information_permutation$Permutation_values$Klesel
  })
  expect_equal(dim(permutation_values[[1]]), c(2, 5))
  expect_false(isTRUE(all.equal(permutation_values[[1]], permutation_values[[2]])))
})
