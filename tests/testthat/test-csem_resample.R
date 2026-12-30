# Tests for R/csem_resample.R: resampleData() and resamplecSEMResults()
#
# reverseSign() is tested in test-helper_resample.R.

# ==============================================================================
# Helpers
# ==============================================================================
# The following objects come from setup-main.R: res_single_linear,
# res_single_2ndorder, res_multi_linear, res_multi_id_linear,
# res_multi_2ndorder, res_multi_id_2ndorder, model_linear,
# threecommonfactors, threecommonfactors_id, threecommonfactors_org,
# dat2ndorder1_a, model_2ndorder, model_2ndorder_mixed,
# dat_2ndorder_mixed_list.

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
  # With N = 20, some bootstrap samples give inadmissible estimates, for
  # which the inner jackknife warns
  out  <- suppressWarnings(
    resamplecSEMResults(res, .resample_method = "bootstrap", .R = 5,
                        .resample_method2 = "jackknife",
                        .handle_inadmissibles = "ignore", .seed = 1)
  )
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

test_that("resampleData() chooses the fold size per group in cross-validation", {
  # 25 rows in total, but group "a" has 11. Based on 25 rows, each fold of
  # group "a" got ceiling(11 / 5) = 3 rows, which left the fifth fold empty.
  dat <- data_with_group(rep(c("a", "b"), c(11, 14)))
  # split() warns if the group size is not a multiple of the number of folds
  out <- suppressWarnings(
    resampleData(.data = dat, .resample_method = "cross-validation",
                 .id = "group", .cv_folds = 5, .R = 1, .seed = 1)
  )
  expect_true(all(sapply(out$a[[1]], nrow) > 0))
  expect_equal(sum(sapply(out$a[[1]], nrow)), 11)
})

test_that("resampleData() draws different rows for groups of equal size", {
  # Same row positions in both groups, so identical draws are detectable
  dat     <- data_with_group(rep(c("a", "b"), each = 50))
  dat$pos <- rep(1:50, 2)
  
  # Groups were resampled with the same seed in a nested future_lapply,
  # which also caused a warning from future.apply on random numbers
  expect_no_warning(
    out <- resampleData(.data = dat, .resample_method = "bootstrap",
                        .id = "group", .R = 2, .seed = 1)
  )
  expect_false(identical(out$a[[1]]$pos, out$b[[1]]$pos))
  
  expect_no_warning(
    out <- resampleData(.data = dat, .resample_method = "cross-validation",
                        .id = "group", .cv_folds = 5, .R = 2, .seed = 1)
  )
  expect_false(identical(out$a[[1]][[1]]$pos, out$b[[1]][[1]]$pos))
  
  # Same seed, same resamples
  expect_identical(
    resampleData(.data = dat, .resample_method = "bootstrap", .id = "group",
                 .R = 2, .seed = 1),
    resampleData(.data = dat, .resample_method = "bootstrap", .id = "group",
                 .R = 2, .seed = 1)
  )
})

# ==============================================================================
# resampleData(): permutation
# ==============================================================================
# res_multi_linear (list input, groups with different unused columns),
# res_multi_id_linear (.id = "Group_id"), threecommonfactors_id, model_linear
# and threecommonfactors_org come from setup-main.R.

test_that("resampleData() permutes the group id of multi-group objects", {
  res_index <- csem(threecommonfactors_id, model_linear,
                    .id = which(colnames(threecommonfactors_id) == "Group_id"))
  sizes <- c(500, 200, 121)
  
  for (res in list(res_multi_linear, res_multi_id_linear, res_index)) {
    pooled <- res[[1]]$Information$Data_pooled
    id     <- if (is.null(res[[1]]$Information$Arguments$.id)) "id" else "Group_id"
    vars   <- setdiff(colnames(pooled), id)
    orig   <- rep(names(res), times = sizes)
    out    <- resampleData(res, .resample_method = "permutation", .R = 3,
                           .seed = 1)
    
    expect_length(out, 3)
    for (x in out) {
      # Columns keep their names and positions, only the group id is permuted
      expect_identical(colnames(x), unique(c(colnames(pooled), id)))
      expect_equal(x[, vars], pooled[, vars], ignore_attr = TRUE)
      expect_equal(as.vector(table(x[, id])), sizes)
      expect_false(identical(as.character(x[, id]), orig))
    }
  }
})

test_that("resampleData() permutes data given to .data with a column index", {
  k   <- which(colnames(threecommonfactors_id) == "Group_id")
  out <- resampleData(.data = threecommonfactors_id, .id = k,
                      .resample_method = "permutation", .R = 2, .seed = 1)
  expect_identical(colnames(out[[1]]), colnames(threecommonfactors_id))
  expect_equal(as.vector(table(out[[1]]$Group_id)), c(500, 200, 121))
  
  # A list of matrices
  mat <- as.matrix(threecommonfactors_org)
  out <- resampleData(.data = list(a = mat[1:200, ], b = mat[201:500, ]),
                      .resample_method = "permutation", .R = 2, .seed = 1)
  expect_equal(as.vector(table(out[[1]]$id)), c(200, 300))
})

test_that("resampleData() resamples multi-group second-order objects", {
  # Groups of res_multi_2ndorder have different unused columns
  for (res in list(res_multi_2ndorder, res_multi_id_2ndorder)) {
    pooled <- res[[1]]$First_stage$Information$Data_pooled
    id     <- if (is.null(res[[1]]$First_stage$Information$Arguments$.id)) "id" else "group"
    
    out <- resampleData(res, .resample_method = "bootstrap", .R = 2, .seed = 1)
    expect_named(out, names(res))
    expect_equal(sapply(out, function(x) nrow(x[[1]])), c(100, 200),
                 ignore_attr = TRUE)
    
    out <- resampleData(res, .resample_method = "permutation", .R = 2,
                        .seed = 1)
    expect_identical(colnames(out[[1]]), unique(c(colnames(pooled), id)))
    expect_equal(as.vector(table(out[[1]][, id])), c(100, 200))
  }
})

# ==============================================================================
# resampleData(): objects in the user's workspace
# ==============================================================================
## Puts an object called data_split into the global environment, as a user
## might have one, and returns a function that restores the previous state
set_user_data_split <- function() {
  had_obj <- exists("data_split", envir = globalenv(), inherits = FALSE)
  old     <- if (had_obj) get("data_split", envir = globalenv())
  assign("data_split", list(train = iris[1:5, ], test = iris[6:10, ]),
         envir = globalenv())
  function() {
    if (had_obj) {
      assign("data_split", old, envir = globalenv())
    } else {
      rm("data_split", envir = globalenv())
    }
  }
}

test_that("resampleData() ignores a user object called data_split", {
  restore <- set_user_data_split()
  on.exit(restore())
  
  out <- resampleData(.data = threecommonfactors, .resample_method = "bootstrap",
                      .R = 3, .seed = 1)
  expect_length(out, 3)
  expect_equal(dim(out[[1]]), dim(threecommonfactors))
  
  out <- resampleData(.data = threecommonfactors, .resample_method = "jackknife")
  expect_length(out, nrow(threecommonfactors))
  
  # Data taken from a cSEMResults object, as in predict() and in the
  # jackknife of resamplecSEMResults()
  out <- resampleData(res_single_linear, .resample_method = "cross-validation",
                      .cv_folds = 5, .R = 3, .seed = 1)
  expect_length(out, 3)
  expect_length(out[[1]], 5)
  expect_equal(sum(sapply(out[[1]], nrow)), nrow(threecommonfactors))
})

test_that("the jackknife in resamplecSEMResults() ignores a user object called data_split", {
  restore <- set_user_data_split()
  on.exit(restore())
  
  res  <- csem(threecommonfactors[1:30, ], model_comp)
  out  <- resamplecSEMResults(res, .resample_method = "jackknife",
                              .handle_inadmissibles = "ignore")
  info <- out$Information$Information_resample
  
  expect_equal(info$Number_of_admissibles, 30)
})

test_that("predict() ignores a user object called data_split", {
  restore <- set_user_data_split()
  on.exit(restore())
  
  # .benchmark = "NA" avoids the warning on disattenuation for the lm benchmark
  pred <- predict(res_single_linear, .benchmark = "NA", .cv_folds = 5,
                  .seed = 1)
  
  # One element per repetition (.r = 1), each binding the test folds
  expect_length(pred$Actual, 1)
  expect_equal(nrow(pred$Actual[[1]]), nrow(threecommonfactors))
})

test_that("resamplecSEMResults() resamples the groups of the mixed approach", {
  args   <- list(.model = model_2ndorder_mixed, .approach_2ndorder = "mixed",
                 .resample_method = "bootstrap", .R = 5, .seed = 1)
  multi  <- summarize(do.call(csem, c(list(dat_2ndorder_mixed_list), args)))
  single <- summarize(do.call(csem, c(list(dat_2ndorder_mixed_list[[1]]), args)))
  
  expect_equal(multi[[1]]$Second_stage$Estimates$Path_estimates,
               single$Second_stage$Estimates$Path_estimates)
})
