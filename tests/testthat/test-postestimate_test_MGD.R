# Tests for R/postestimate_test_MGD.R: testMGD()
#
# dropNAResamples() is tested in test-helper_test_MGD.R.

# ==============================================================================
# testMGD(): errors
# ==============================================================================

test_that(paste("Supported mgd approaches are:", args_default(.choices = TRUE)$.approach_mgd, collapse = ", "), {
  expect_error(testMGD(res_multi_linear, .approach_mgd = "Hello World"))
})

test_that("Not providing a cSEMResults_multi object causes an error", {
  expect_error(testMGD(res_single_linear))
  expect_error(testMGD(res_single_linear_boot))
})

test_that(".approach_mgd = 'Klesel' does not work for nonlinear models", {
  expect_error(testMGD(res_multi_nonlinear, .approach_mgd = "Klesel"))
  expect_error(testMGD(res_multi_nonlinear_boot, .approach_mgd = "all"))
  expect_error(testMGD(res_multi_nonlinear_2ndorder, .approach_mgd = "all"))
})

test_that(".approach_mgd = 'Sarstedt' can not be combined with .handle_inadmissibles = 'drop'", {
  expect_error(
    testMGD(res_multi_linear, .approach_mgd = "Sarstedt", .handle_inadmissibles = "drop")
  )
  expect_error(
    testMGD(res_multi_nonlinear, .approach_mgd = "all", .handle_inadmissibles = "drop")
  )
})

test_that("testMGD() stops for jackknife resamples", {
  model_comp <- "
  eta2 ~ eta1
  eta1 <~ y11 + y12 + y13
  eta2 <~ y21 + y22 + y23
  "
  res <- csem(list(threecommonfactors[1:30, ], threecommonfactors[31:60, ]),
              model_comp, .resample_method = "jackknife")
  expect_error(testMGD(res, .approach_mgd = "Sarstedt", .verbose = FALSE),
               "bootstrap resamples")
})

# ==============================================================================
# testMGD(): runs for all approaches and model types
# ==============================================================================

for(i in args_default(.choices = TRUE)$.approach_mgd) {
  test_that(paste("testMGD works for .approach_mgd = ", i), {
    expect_output(
      testMGD(
        .object       = res_multi_linear_boot,
        .approach_mgd = i,
        .R_permutation = 5,
        .handle_inadmissibles = "replace"
      )
    )
  })
  if(i %in% c("Chin", "Keil", "Nitzl", "Sarstedt", "Henseler"))
  test_that(paste("testMGD works for nonlinear models, .approach_mgd =", i), {
    expect_output(
      testMGD(
        .object       = res_multi_nonlinear,
        .approach_mgd = i,
        .R_permutation = 5,
        .R_bootstrap = 5,
        .handle_inadmissibles = "replace"
      )
    )

    expect_output(
      testMGD(
        .object       = res_multi_nonlinear_2ndorder,
        .approach_mgd = i,
        .R_permutation = 5,
        .R_bootstrap = 5,
        .handle_inadmissibles = "replace"
      )
    )
  })
}

test_that("testMGD() works for second order models (.approach_mgd = 'all')", {
  expect_output(
    testMGD(
      .object       = res_multi_2ndorder_boot,
      .approach_mgd = "all",
      .R_permutation = 5,
      .handle_inadmissibles = "replace"
    )
  )
})

# ==============================================================================
# testMGD(): results
# ==============================================================================

test_that("testMGD() reports the bootstrap seed if only CI_para is used", {
  out <- testMGD(res_multi_linear, .approach_mgd = "CI_para", .R_bootstrap = 10,
                 .seed = 1, .verbose = FALSE)

  info <- out$Information$Information_bootstrap

  # Do not test the seed value itself: it depends on how resamplecSEMResults()
  # assigns seeds to groups.
  expect_false(anyNA(unlist(info$Bootstrap_seed)))
  expect_equal(unname(unlist(info$Total_runs)),
               rep(10, length(res_multi_linear)))
  expect_false(anyNA(unlist(info$Number_admissibles)))
})

## Parameter labels if .parameters_to_compare is reordered (#657)
test_that("testMGD() labels differences by name if .parameters_to_compare is reordered", {
  res <- csem(list(a = threecommonfactors[1:250, ], b = threecommonfactors[251:500, ]),
              "eta2 ~ eta1
               eta3 ~ eta1 + eta2
               eta1 =~ y11 + y12 + y13
               eta2 =~ y21 + y22 + y23
               eta3 =~ y31 + y32 + y33")
  out <- testMGD(res, .parameters_to_compare = "eta1 =~ y13 + y11",
                 .approach_mgd = "Chin", .R_permutation = 5, .seed = 1,
                 .verbose = FALSE)
  est <- lapply(res, function(x) x$Estimates$Loading_estimates["eta1", c("y11", "y13")])

  diff <- out$Chin$Test_statistic$a_b
  expect_equal(diff[c("eta1 =~ y11", "eta1 =~ y13")],
               stats::setNames(est$a - est$b, c("eta1 =~ y11", "eta1 =~ y13")))
})

test_that("testMGD() pairs estimates, SEs and CIs by name if .parameters_to_compare is reordered", {
  res <- csem(list(a = threecommonfactors[1:250, ], b = threecommonfactors[251:500, ]),
              "eta2 ~ eta1
               eta1 =~ y11 + y12 + y13
               eta2 =~ y21 + y22 + y23")
  args <- list(.approach_mgd = c("Keil", "Nitzl", "Henseler", "CI_para"),
               .R_bootstrap = 20, .seed = 1, .verbose = FALSE)
  o1 <- do.call(testMGD, c(list(res, .parameters_to_compare = "eta1 =~ y11 + y13"), args))
  o2 <- do.call(testMGD, c(list(res, .parameters_to_compare = "eta1 =~ y13 + y11"), args))
  nm <- c("eta1 =~ y11", "eta1 =~ y13")

  expect_equal(o2$Keil$Test_statistic$a_b[nm],  o1$Keil$Test_statistic$a_b[nm])
  expect_equal(o2$Nitzl$Test_statistic$a_b[nm], o1$Nitzl$Test_statistic$a_b[nm])
  expect_equal(o2$Nitzl$df$a_b[nm],             o1$Nitzl$df$a_b[nm])

  c1 <- o1$CI_para$Decision[[1]]$a_b[[1]]
  c2 <- o2$CI_para$Decision[[1]]$a_b[[1]]
  expect_equal(c2[match(nm, c2$Name), ], c1[match(nm, c1$Name), ],
               ignore_attr = TRUE)

  # print() pairs test statistic names and p-values by position
  expect_identical(names(o2$Henseler$Test_statistic$a_b),
                   names(o2$Henseler$P_value$none$a_b))
})

test_that("testMGD() keeps the mixed approach in the permutation runs", {
  perm <- lapply(c("mixed", "2stage"), function(x) {
    res <- csem(dat_2ndorder_mixed_list, model_2ndorder_mixed, .approach_2ndorder = x)
    out <- testMGD(res, .approach_mgd = "Klesel", .R_permutation = 5,
                   .handle_inadmissibles = "replace", .seed = 1, .verbose = FALSE)
    out$Information$Information_permutation$Permutation_values$Klesel
  })
  expect_equal(dim(perm[[1]]), c(2, 5))
  expect_false(isTRUE(all.equal(perm[[1]], perm[[2]])))
})
