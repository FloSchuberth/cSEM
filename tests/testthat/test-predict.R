# ==============================================================================
# Tests
# ==============================================================================
### Default
test_that("predict() fails for non-linear and 2ndorder models", {
  # Messages from R/postestimate_predict.R. The higher-order check runs before
  # the linearity check, so nonlinear 2ndorder models fail with msg_2nd.
  msg_2nd <- "not implemented for models containing higher-order constructs"
  msg_lin <- "works only for linear models"
  
  expect_error(predict(res_single_nonlinear, .cv_folds = 2, .r = 2), msg_lin)
  expect_error(predict(res_single_2ndorder, .cv_folds = 2, .r = 2), msg_2nd)
  expect_error(predict(res_single_nonlinear_2ndorder, .cv_folds = 2, .r = 2), msg_2nd)
  
  expect_error(predict(res_multi_nonlinear, .cv_folds = 2, .r = 2), msg_lin)
  expect_error(predict(res_multi_2ndorder, .cv_folds = 2, .r = 2), msg_2nd)
  
  expect_error(predict(res_multi_id_nonlinear, .cv_folds = 2, .r = 2), msg_lin)
  expect_error(predict(res_multi_id_2ndorder, .cv_folds = 2, .r = 2), msg_2nd)
})

test_that("predict() works for linear models", {
  expect_s3_class({
    predict(res_single_linear, .cv_folds = 2, .r = 1, .seed = 1)
  }, "cSEMPredict")
  expect_s3_class({
    predict(res_multi_linear, .cv_folds = 2, .r = 1, .seed = 1)
  }, "cSEMPredict")
  expect_s3_class({
    predict(res_multi_id_linear, .cv_folds = 2, .r = 1, .seed = 1)
  }, "cSEMPredict")
})

test_that("predict() works with ordinal categorical indicators", {
  expect_s3_class({
    predict(res_OrdPLS_all_ordinal, .cv_folds = 2, .r = 2)
  }, "cSEMPredict")
  expect_s3_class({
    predict(res_OrdPLS_ordinal_continuous, .cv_folds = 2, .r = 2)
  }, "cSEMPredict")
})


### Using test data
set.seed(42)
index <- sample(1:500, 400, replace = FALSE)
train_dat <- cSEM::threecommonfactors[index, ]
test_dat  <- cSEM::threecommonfactors[-index, ]

test_that("predict() works for linear models if test data is given ", {
  expect_s3_class({
    predict(csem(train_dat, model_linear), .test_data = test_dat)
  }, "cSEMPredict")
  expect_s3_class({
    predict(csem(dat, model_linear), .test_data = test_dat)
  }, "cSEMPredict")
  expect_s3_class({
    predict(csem(threecommonfactors_id, model_linear, .id = "Group_id"), .test_data = test_dat)
  }, "cSEMPredict")
  expect_s3_class({
    predict(res_OrdPLS_ordinal_continuous, .test_data = dat_OrdPLS_ordinal_continuous[1:100,])
  }, "cSEMPredict")
})

### Check the different benchmarks
## Linear
model_linear2 <- "
# Structural model
eta2 ~ eta1
eta3 ~ eta1 + eta2

# (Reflective) measurement model
eta1 =~ y11 + y12 + y13
eta2 =~ y21 + y22 + y23
eta3 =~ y31 + y32 + y33
"

### Test benchmarks
test_that("predict() works with all benchmarks", {
  for(i in args_default(.choices = TRUE)$.benchmark) {
    if(i != "PLS-PM") {
      expect_s3_class({
        predict(csem(threecommonfactors, model_linear2), .cv_folds = 2, .r = 1,
                .benchmark = i)
      }, "cSEMPredict")
    }
  }
})

### S3 dispatch (#643)
test_that("predict() does not mask stats::predict() and dispatches via S3", {
  fit_lm <- lm(dist ~ speed, data = cars)
  newdata <- data.frame(speed = 10)
  expect_equal(
    predict(fit_lm, newdata = newdata),
    stats::predict(fit_lm, newdata = newdata)
  )
  
  expect_s3_class(
    stats::predict(res_single_linear, .cv_folds = 2, .r = 1, .seed = 123),
    "cSEMPredict"
  )
  expect_s3_class(
    predict(object = res_single_linear, .cv_folds = 2, .r = 1, .seed = 123),
    "cSEMPredict"
  )
  expect_s3_class(
    testCVPAT(
      res_single_linear,
      csem(threecommonfactors, model_linear2),
      .cv_folds = 2,
      .seed = 123
    ),
    "cSEMTestCVPAT"
  )
})

test_that("predict() errors on unknown arguments", {
  expect_error(predict(res_single_linear, .seeds = 1), "Unknown argument")
})


test_that("predict(.object = ) is deprecated but still works", {
  lifecycle::expect_deprecated(
    p <- predict(.object = res_single_linear, .cv_folds = 2, .seed = 1)
  )
  expect_equal(p, predict(res_single_linear, .cv_folds = 2, .seed = 1))
})

### Multi-group: arguments are passed to each group
test_that("predict() passes .seed to all groups", {
  expect_equal(predict(res_multi_linear, .cv_folds = 2, .seed = 1),
               predict(res_multi_linear, .cv_folds = 2, .seed = 1))
})

### lm benchmark (#651)
test_that("predict() fits the lm benchmark with an intercept", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  test <- satisfaction[201:250, ]
  out <- predict(csem(satisfaction, model), .benchmark = "lm", .test_data = test)
  fit <- lm(cbind(sat1, sat2, sat3) ~ imag1 + imag2 + imag3, data = satisfaction)
  res <- as.matrix(test[, c("sat1", "sat2", "sat3")]) - predict(fit, test)
  
  expect_equal(unname(out$Residuals_benchmark[[1]]), unname(res))
})

test_that("predict() lm benchmark matches lm() with cross-validation", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  dat <- satisfaction[1:60, ]
  out <- predict(csem(dat, model), .benchmark = "lm", .cv_folds = nrow(dat),
                 .handle_inadmissibles = "ignore")
  sat <- c("sat1", "sat2", "sat3")
  res <- t(sapply(seq_len(nrow(dat)), function(i) {
    fit <- lm(cbind(sat1, sat2, sat3) ~ imag1 + imag2 + imag3, data = dat[-i, ])
    unlist(dat[i, sat]) - predict(fit, dat[i, ])
  }))
  expect_equal(unname(as.matrix(out$Residuals_benchmark[[1]])), unname(res))
})


### Ordinal indicators with equal thresholds or empty categories (#654)
test_that("predict() works if two thresholds are equal", {
  indicators <- c("y11", "y12", "y13", "y21", "y22", "y23")
  dat <- cSEM::threecommonfactors[, indicators]
  dat <- as.data.frame(dat)
  dat$y12 <- cut(dat$y12, c(-Inf, -1, 0, 1, Inf), ordered_result = TRUE)
  # One category of y12 occurs in the test data only
  for (category in c(1, 3)) {
    train_dat <- dat[1:400, ]
    train_dat <- train_dat[as.integer(train_dat$y12) != category, ]
    res <- csem(train_dat, "
      eta2 ~ eta1
      eta1 =~ y11 + y12 + y13
      eta2 =~ y21 + y22 + y23
    ")
    thresholds <- c(-Inf, res$Information$Threshold_parameter_estimates$y12)
    expect_true(anyDuplicated(thresholds) > 0)
    expect_s3_class(predict(res, .test_data = dat[401:500, ], .seed = 1),
                    "cSEMPredict")
  }
})

test_that("predict() works with empty categories and only ordinal indicators", {
  indicators <- c("y11", "y12", "y13", "y21", "y22", "y23")
  dat <- as.data.frame(cSEM::threecommonfactors[, indicators])
  for (v in indicators) {
    dat[[v]] <- cut(dat[[v]], c(-Inf, -1, 0, 1, Inf), ordered_result = TRUE)
  }
  model <- "
    eta2 ~ eta1
    eta1 =~ y11 + y12 + y13
    eta2 =~ y21 + y22 + y23
  "
  # An empty first, inner and last category of an exogenous (y12) and an
  # endogenous (y22) indicator
  for (category in c(1, 3, 4)) {
    train_dat <- dat[1:400, ]
    train_dat <- train_dat[as.integer(train_dat$y12) != category &
                             as.integer(train_dat$y22) != category, ]
    # polychor() warns about the empty category
    res <- suppressWarnings(csem(train_dat, model))
    thr <- res$Information$Threshold_parameter_estimates
    expect_length(thr$y12, 3)
    expect_length(thr$y22, 3)
    for (approach in c("mean", "mode")) {
      # Rounded lm benchmark predictions can be constant if a category is
      # empty. The test checks the target predictions only.
      out <- withCallingHandlers(
        predict(res, .test_data = dat[401:500, ], .seed = 1,
                .approach_score_target = approach),
        warning = function(w) {
          if (startsWith(conditionMessage(w), "The benchmark predictions")) {
            invokeRestart("muffleWarning")
          }
        }
      )
      expect_s3_class(out, "cSEMPredict")
      pred <- as.matrix(out$Predictions_target[[1]])
      expect_true(all(pred %in% 1:4))
      expect_false(any(pred[, "y22"] == category))   # new
    }
  }
})

### Benchmark estimation with .test_data (#656)
test_that("predict() estimates the benchmark if .test_data is given", {
  model <- "
  EXPE ~ IMAG
  SAT ~ IMAG + EXPE
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  SAT =~ sat1 + sat2 + sat3
  "
  test <- satisfaction[201:250, ]
  res <- csem(satisfaction, model)
  res_unit <- csem(satisfaction, model, .approach_weights = "unit")
  
  out <- predict(res, .benchmark = "unit", .test_data = test)
  out_unit <- predict(res_unit, .benchmark = "NA", .test_data = test)
  
  expect_equal(out$Residuals_benchmark, out_unit$Residuals_target)
})

test_that("predict() reuses object only if the benchmark approach matches", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  test <- satisfaction[201:250, ]
  res  <- csem(satisfaction, model)
  
  # Mock only after csem(), which itself calls foreman()
  local_mocked_bindings(foreman = function(...) stop("foreman was called"))
  
  expect_warning(
    predict(res, .benchmark = "PLS-PM", .test_data = test),
    "same approach"
  )
  expect_error(
    predict(res, .benchmark = "unit", .test_data = test),
    "foreman was called"
  )
})

### Decomposition of the MSE into UM, UR and UD (#659)
test_that("the UM, UR and UD proportions of predict() add up to one", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  out <- predict(csem(satisfaction, model), .benchmark = "unit",
                 .test_data = satisfaction[201:250, ])
  m <- out$Prediction_metrics
  
  expect_equal(m$UM_target + m$UR_target + m$UD_target, rep(1, 3))
  expect_equal(m$UM_benchmark + m$UR_benchmark + m$UD_benchmark, rep(1, 3))
  
  # UD = (1 - r^2) * var(a) / ((mean(p) - mean(a))^2 + var(a - p)), with the
  # MSE recomputed from a - p instead of taken from calculateMSE2()
  p <- out$Predictions_target[[1]]
  a <- out$Actual[[1]]
  ud <- sapply(m$Name, function(x) {
    (1 - cor(p[, x], a[, x])^2) * var(a[, x]) /
      ((mean(p[, x]) - mean(a[, x]))^2 + var(a[, x] - p[, x]))
  })
  expect_equal(m$UD_target, unname(ud))
})

### Q2_predict uses the raw prediction errors (#663)
test_that("Q2_predict compares squared errors with the training mean", {
  model <- "
  SAT ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  SAT =~ sat1 + sat2 + sat3
  "
  y <- c("sat1", "sat2", "sat3")
  test <- satisfaction[201:250, ]
  out <- predict(csem(satisfaction, model), .test_data = test)
  press <- colSums(out$Residuals_target[[1]]^2)
  sso <- colSums(sweep(as.matrix(test[, y]), 2, colMeans(satisfaction[, y]))^2)
  
  expect_equal(out$Prediction_metrics$Q2_predict, unname(1 - press / sso))
})

test_that("calculateq2() pairs NA rows of target and mean benchmark", {
  res <- cbind(a = c(1, -1, 2, NA))
  mb  <- cbind(a = c(2,  1, 3, 4))
  # Rows 1 to 3 only: 1 - (1 + 1 + 4) / (4 + 1 + 9)
  expect_equal(cSEM:::calculateq2(res, mb), c(a = 1 - 6 / 14))
  # All target residuals NA: NaN instead of 1
  expect_true(is.nan(cSEM:::calculateq2(res * NA, mb)))
})

test_that("predict() with default arguments does not warn about disattenuation", {
  expect_no_warning(
    predict(res_single_linear, .cv_folds = 2, .seed = 1),
    message = "Disattenuation is not applicable"
  )
})
