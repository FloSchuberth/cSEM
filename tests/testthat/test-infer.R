# # ==============================================================================
# # Tests 
# # ==============================================================================

infer(res_single_linear_boot)

infer(res_single_linear_boot, .quantity = "mean")
infer(res_single_linear_boot, .quantity = "sd")
infer(res_single_linear_boot, .quantity = "bias")
infer(res_single_linear_boot, .quantity = "CI_standard_z")
infer(res_single_linear_boot, .quantity = "CI_standard_t")
infer(res_single_linear_boot, .quantity = "CI_percentile")
infer(res_single_linear_boot, .quantity = "CI_basic")
infer(res_single_linear_boot, .quantity = "CI_bc")
infer(res_single_linear_boot, .quantity = "CI_bca")

infer(res_single_2ndorder_boot, .quantity = "mean")
infer(res_single_2ndorder_boot, .quantity = "sd")
infer(res_single_2ndorder_boot, .quantity = "bias")
infer(res_single_2ndorder_boot, .quantity = "CI_standard_z")
infer(res_single_2ndorder_boot, .quantity = "CI_standard_t")
infer(res_single_2ndorder_boot, .quantity = "CI_percentile")
infer(res_single_2ndorder_boot, .quantity = "CI_basic")
infer(res_single_2ndorder_boot, .quantity = "CI_bc")
infer(res_single_2ndorder_boot, .quantity = "CI_bca")

test_that("CI_bca takes the acceleration from jackknife estimates", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  dat  <- threecommonfactors[1:100, ]
  path <- function(.object) c(b = .object$Estimates$Path_estimates["eta2", "eta1"])
  res  <- csem(dat, model, .resample_method = "bootstrap", .R = 40, .seed = 1,
               .handle_inadmissibles = "ignore")
  res_user <- resamplecSEMResults(csem(dat, model), .user_funs = list(b = path),
                                  .R = 40, .seed = 1,
                                  .handle_inadmissibles = "ignore")

  # Reference: leave-one-out estimates computed with csem() directly
  jack <- sapply(seq_len(nrow(dat)), function(i) {
    path(csem(dat[-i, ], model))
  })
  u    <- mean(jack) - jack
  a    <- sum(u^3) / (6 * sum(u^2)^1.5)
  boot <- res$Estimates$Estimates_resample$Estimates1$Path_estimates
  z0   <- qnorm(mean(boot$Resampled[, 1] <= boot$Original[1]))
  z    <- z0 + qnorm(c(0.025, 0.975))
  expected <- quantile(boot$Resampled[, 1], pnorm(z0 + z / (1 - a * z)))

  bca <- infer(res, .quantity = "CI_bca")$Path_estimates$CI_bca
  expect_equal(unname(bca[, 1]), unname(expected))

  bca_user <- infer(res_user, .quantity = "CI_bca")$b$CI_bca
  expect_equal(unname(bca_user[, 1]), unname(expected))
})
