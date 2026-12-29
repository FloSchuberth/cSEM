# ==============================================================================
# Helpers
# ==============================================================================
# The following objects come from setup-main.R: res_single_linear,
# res_single_2ndorder, threecommonfactors, dat2ndorder1_a, model_2ndorder.

## Models with two constructs modeled as common factors or composites
model_cf <- "
eta2 ~ eta1
eta1 =~ y11 + y12 + y13
eta2 =~ y21 + y22 + y23
"
model_comp <- "
eta2 ~ eta1
eta1 <~ y11 + y12 + y13
eta2 <~ y21 + y22 + y23
"

## The first length(.group) rows of threecommonfactors with a column "group"
data_with_group <- function(.group) {
  dat <- as.data.frame(threecommonfactors)[seq_along(.group), ]
  dat$group <- .group
  dat
}

# ==============================================================================
# reverseSign()
# ==============================================================================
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
test_that("resampleData() ignores a user object called data_split", {
  assign("data_split", list(train = iris[1:5, ], test = iris[6:10, ]), 
         envir = globalenv())
  on.exit(rm("data_split", envir = globalenv()))
  
  out <- resampleData(.data = threecommonfactors, .resample_method = "bootstrap",
                      .R = 3, .seed = 1)
  expect_length(out, 3)
  expect_equal(dim(out[[1]]), dim(threecommonfactors))
  
  out <- resampleData(.data = threecommonfactors, .resample_method = "jackknife")
  expect_length(out, nrow(threecommonfactors))
})

# ==============================================================================
# resamplecSEMResults(): number of runs
# ==============================================================================
test_that("the jackknife reports one run per observation", {
  res  <- csem(threecommonfactors[1:50, ], model_cf)
  out  <- resamplecSEMResults(res, .resample_method = "jackknife")
  info <- out$Information$Information_resample
  
  expect_equal(info$Number_of_runs, 50)
  expect_equal(info$Number_of_admissibles, 50)
})

test_that("an inner jackknife after a jackknife reports N - 1 runs", {
  res  <- csem(threecommonfactors[1:20, ], model_comp)
  out  <- resamplecSEMResults(res, .resample_method = "jackknife",
                              .resample_method2 = "jackknife",
                              .handle_inadmissibles = "ignore")
  info <- out$Information$Information_resample
  
  expect_equal(info$Number_of_runs, 20)
  expect_equal(info$Number_of_runs2, 19)
})

test_that("an inner jackknife after a bootstrap reports N runs", {
  res  <- csem(threecommonfactors[1:20, ], model_comp)
  out  <- resamplecSEMResults(res, .resample_method = "bootstrap", .R = 5,
                              .resample_method2 = "jackknife",
                              .handle_inadmissibles = "ignore")
  info <- out$Information$Information_resample
  
  expect_equal(info$Number_of_runs, 5)
  expect_equal(info$Number_of_runs2, 20)
})

test_that("the jackknife reports one run per observation of each group", {
  res <- csem(list(threecommonfactors[1:20, ], threecommonfactors[21:50, ]),
              model_comp)
  out <- resamplecSEMResults(res, .resample_method = "jackknife",
                             .handle_inadmissibles = "ignore")
  
  expect_equal(out[[1]]$Information$Information_resample$Number_of_runs, 20)
  expect_equal(out[[2]]$Information$Information_resample$Number_of_runs, 30)
})

test_that("the jackknife reports one run per observation for second-order models", {
  res  <- csem(dat2ndorder1_a, model_2ndorder)
  out  <- resamplecSEMResults(res, .resample_method = "jackknife",
                              .handle_inadmissibles = "ignore")
  info <- out$Second_stage$Information$Resamples$Information_resample
  
  expect_equal(info$Number_of_runs, 100)
})

# ==============================================================================
# resampleData(): grouping via .id
# ==============================================================================
test_that("resampleData() ignores unused levels of a factor given to .id", {
  dat <- data_with_group(factor(rep(c("a", "b"), 250), levels = c("a", "b", "c")))
  for (m in c("bootstrap", "jackknife")) {
    out <- resampleData(.data = dat, .resample_method = m, .id = "group",
                        .R = 2, .seed = 1)
    expect_named(out, c("a", "b"))
  }
})

test_that("resampleData() stops if the column given to .id contains NA", {
  group    <- rep(c("a", "b"), 250)
  group[3] <- NA
  dat      <- data_with_group(group)
  
  expect_error(
    resampleData(.data = dat, .resample_method = "bootstrap", .id = "group",
                 .R = 2, .seed = 1),
    "missing values")
})

test_that("resampleData() checks the number of folds against the smallest group", {
  # 25 rows and 5 folds pass the plausibility warning, which is based on the
  # total number of rows. Group "a" has fewer rows than folds.
  dat <- data_with_group(rep(c("a", "b"), c(3, 22)))
  
  expect_error(
    resampleData(.data = dat, .resample_method = "cross-validation",
                 .id = "group", .cv_folds = 5, .R = 1, .seed = 1),
    "number of folds")
})

