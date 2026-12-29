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
  
  # Arguments passed to user functions via `...` are reused by the jackknife
  path_k <- function(.object, .k) .k * path(.object)
  res_k  <- resamplecSEMResults(csem(dat, model), .user_funs = list(b = path_k),
                                .k = 2, .R = 40, .seed = 1,
                                .handle_inadmissibles = "ignore")
  bca_k  <- infer(res_k, .quantity = "CI_bca")$b$CI_bca
  expect_equal(unname(bca_k[, 1]), 2 * unname(expected))
})

test_that("calculateAcceleration() handles non-finite and constant values", {
  x <- c(0.2, 0.5, 0.3, 0.9, 0.4)
  u <- mean(x) - x
  expect_equal(cSEM:::calculateAcceleration(x), sum(u^3) / (6 * sum(u^2)^1.5))
  expect_equal(cSEM:::calculateAcceleration(c(x, NaN, Inf)),
               cSEM:::calculateAcceleration(x))
  expect_equal(cSEM:::calculateAcceleration(rep(1, 10)), 0)
  expect_true(is.na(cSEM:::calculateAcceleration(c(1, NaN, NaN))))
})

test_that("CI_bca works for the HTMT", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  dat  <- threecommonfactors[1:100, ]
  htmt <- calculateHTMT(csem(dat, model), .inference = "bootstrap",
                        .ci = "CI_bca", .absolute = FALSE, .R = 40, .seed = 1)
  expect_false(anyNA(htmt$htmts))
})

test_that("CI_bca uses jackknife estimates for second-order models", {
  skip_on_cran()
  
  res <- csem(dat2ndorder1_a, model_2ndorder, .resample_method = "bootstrap",
              .R = 40, .seed = 1, .handle_inadmissibles = "ignore")
  
  boot <- res$Second_stage$Information$Resamples$Estimates$Estimates1$Path_estimates
  jack <- jackPaths(dat2ndorder1_a, model_2ndorder)
  
  bca <- infer(res, .quantity = "CI_bca")$Path_estimates$CI_bca
  expect_equal(unname(bca), bcaReference(boot, jack))
})

test_that("CI_bca uses the jackknife estimates of each group", {
  skip_on_cran()
  
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  # Groups of different size to make sure each group is jackknifed separately
  groups <- list(
    g1 = as.data.frame(threecommonfactors_org)[1:60, ],
    g2 = as.data.frame(threecommonfactors_org)[61:130, ]
  )
  res <- csem(groups, model, .resample_method = "bootstrap", .R = 40,
              .seed = 1, .handle_inadmissibles = "ignore")
  bca <- infer(res, .quantity = "CI_bca")
  
  for(g in names(groups)) {
    boot <- res[[g]]$Estimates$Estimates_resample$Estimates1$Path_estimates
    jack <- jackPaths(groups[[g]], model)
    expect_equal(unname(bca[[g]]$Path_estimates$CI_bca), 
                 bcaReference(boot, jack),
                 label = paste("CI_bca of group", g))
  }
})
