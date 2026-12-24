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

test_that("jackknife CIs are centered at the jackknife bias-corrected estimate", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  res <- csem(threecommonfactors[1:100, ], model, 
              .resample_method = "jackknife", .handle_inadmissibles = "ignore")
  x    <- res$Estimates$Estimates_resample$Estimates1$Path_estimates
  # Jackknife estimate of the bias: (n - 1) * (mean of replicates - estimate)
  bias <- unname(99 * (mean(x$Resampled[, 1]) - x$Original[1]))

  quantity <- c("CI_standard_z", "CI_standard_t", "CI_basic")
  out <- infer(res, .quantity = quantity)$Path_estimates
  raw <- infer(res, .quantity = quantity, .bias_corrected = FALSE)$Path_estimates

  for(i in quantity) {
    shift <- unname(out[[i]][, 1] - raw[[i]][, 1])
    # the basic interval reflects the quantiles around 2 * theta
    factor <- if(i == "CI_basic") 2 else 1
    expect_equal(shift, rep(-factor * bias, 2))
  }
})
