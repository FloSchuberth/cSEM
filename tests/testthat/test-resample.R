## reverseSign() ---------------------------------------------------------------
test_that("reverseSign() returns all estimates if no sign differs", {
  expect_equal(cSEM:::reverseSign(res_single_linear, summarize(res_single_linear)),
               cSEM:::selectAndVectorize(res_single_linear))
  expect_equal(cSEM:::reverseSign(res_single_2ndorder, summarize(res_single_2ndorder)),
               cSEM:::selectAndVectorize(res_single_2ndorder))
})

test_that("reverseSign() flips only parameters whose sign differs", {
  x_ref <- cSEM:::selectAndVectorize(res_single_linear)
  s     <- summarize(res_single_linear)
  s$Estimates$Path_estimates$Estimate[1]   <- -s$Estimates$Path_estimates$Estimate[1]
  s$Estimates$Weight_estimates$Estimate[1] <- -s$Estimates$Weight_estimates$Estimate[1]
  out <- cSEM:::reverseSign(res_single_linear, s)
  
  expect_equal(out$Path_estimates[1], -x_ref$Path_estimates[1])
  expect_equal(out$Path_estimates[-1], x_ref$Path_estimates[-1])
  expect_equal(out$Weight_estimates[1], -x_ref$Weight_estimates[1])
  expect_equal(out$Weight_estimates[-1], x_ref$Weight_estimates[-1])
  # Effects must not follow the weight flip
  expect_equal(out$Total_effect, x_ref$Total_effect)
  expect_equal(out$Indirect_effect, x_ref$Indirect_effect)
})

## resampleData() -------------------------------------------------------------
test_that("resampleData() permutes the group id of multi group objects", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  dat <- threecommonfactors
  dat$group <- rep(c("a", "b"), c(200, 300))
  
  res_list <- csem(list(a = dat[1:200, -ncol(dat)], b = dat[201:500, -ncol(dat)]), 
                   model)
  res_id <- csem(dat, model, .id = "group")
  res_index <- csem(dat, model, .id = ncol(dat))
  
  for(res in list(res_list, res_id, res_index)) {
    out <- resampleData(res, .resample_method = "permutation", .R = 3, .seed = 1)
    expect_length(out, 3)
    expect_equal(nrow(out[[1]]), 500)
    expect_true("y11" %in% colnames(out[[1]]))
    expect_equal(as.vector(table(out[[1]]$id)), c(200, 300))
  }

  # A list of matrices
  mat <- as.matrix(threecommonfactors)
  out <- resampleData(.data = list(a = mat[1:200, ], b = mat[201:500, ]),
                      .resample_method = "permutation", .R = 3, .seed = 1)
  expect_equal(as.vector(table(out[[1]]$id)), c(200, 300))
})
