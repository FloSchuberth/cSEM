# ==============================================================================
# Errors and basic functionality
# ==============================================================================

test_that("testMICOM() fails for 2ndorder models", {
  expect_error(testMICOM(res_multi_2ndorder, .verbose = FALSE))
  expect_error(testMICOM(res_multi_id_2ndorder, .verbose = FALSE))
  expect_error(testMICOM(res_multi_nonlinear_2ndorder, .verbose = FALSE))
})

# The objects below contain three groups. With .verbose = TRUE and
# .approach_p_adjust = "none", testMICOM() warns about the familywise error rate.
test_that("testMICOM() works for linear and nonlinear models (data as list)", {
  expect_warning(
    expect_output(
      testMICOM(res_multi_linear, .handle_inadmissibles = "replace", .R = 5)
    ),
    "familywise error rate"
  )
  expect_warning(
    expect_output(
      testMICOM(res_multi_nonlinear, .handle_inadmissibles = "replace", .R = 5)
    ),
    "familywise error rate"
  )
})

test_that("testMICOM() works for linear and nonlinear models (data with id)", {
  expect_warning(
    expect_output(
      testMICOM(res_multi_id_linear, .handle_inadmissibles = "replace", .R = 5)
    ),
    "familywise error rate"
  )
  expect_warning(
    expect_output(
      testMICOM(res_multi_id_nonlinear, .handle_inadmissibles = "replace", .R = 5)
    ),
    "familywise error rate"
  )
})

# ==============================================================================
# Step 2 standardization, Step 3 equal-tailed p-values, group-pair ordering,
# .alpha, and the print method
# ==============================================================================

## Composite model (MICOM is meant for composites) -----------------------------
model_composite <- "
eta2 ~ eta1
eta3 ~ eta1 + eta2

eta1 <~ y11 + y12 + y13
eta2 <~ y21 + y22 + y23
eta3 <~ y31 + y32 + y33
"

## 1. Rescaling ----------------------------------------------------------------
test_that("testMICOM() is invariant to rescaling an indicator in all groups", {
  model <- "
  QUAL ~ EXPE
  SAT  ~ EXPE + QUAL
  EXPE <~ expe1 + expe2 + expe3 + expe4 + expe5
  QUAL <~ qual1 + qual2 + qual3 + qual4 + qual5
  SAT  <~ sat1 + sat2 + sat3 + sat4
  "
  d10 <- satisfaction_gender
  d10$expe1 <- d10$expe1 * 10   # the same item in another unit, in all groups
  
  m0  <- testMICOM(csem(satisfaction_gender, model, .id = "gender"),
                   .R = 20, .seed = 1, .verbose = FALSE)
  m10 <- testMICOM(csem(d10, model, .id = "gender"),
                   .R = 20, .seed = 1, .verbose = FALSE)
  
  expect_equal(m10$Step2$Test_statistic, m0$Step2$Test_statistic, tolerance = 1e-8)
  expect_equal(m10$Step2$Critical_value, m0$Step2$Critical_value, tolerance = 1e-8)
  expect_equal(m10$Step2$P_value,        m0$Step2$P_value)
  expect_equal(m10$Step3$Mean$Test_statistic, m0$Step3$Mean$Test_statistic, tolerance = 1e-8)
  expect_equal(m10$Step3$Var$Test_statistic,  m0$Step3$Var$Test_statistic,  tolerance = 1e-8)
})

## 2. Three groups: labels, hand-computed statistics, p-values -----------------
# Group names are chosen so that alphabetical order differs from combn() order
d_org <- as.data.frame(threecommonfactors_org)
grp   <- cut(seq_len(nrow(d_org)), 3, labels = c("Young", "Middle", "Old"))
dl    <- split(d_org, grp)          # list in the order Young, Middle, Old
res_3 <- csem(dl, model_composite)
out_3 <- testMICOM(res_3, .R = 40, .seed = 1,
                   .handle_inadmissibles = "replace", .verbose = FALSE)
pairs <- c("Young_Middle", "Young_Old", "Middle_Old")

test_that("testMICOM() keeps group-pair labels in combn() order with three groups", {
  expect_identical(names(out_3$Step2$Test_statistic),            pairs)
  expect_identical(names(out_3$Step2$Critical_value),            pairs)
  expect_identical(names(out_3$Step2$P_value$none),              pairs)
  expect_identical(names(out_3$Step3$Mean$Test_statistic),       pairs)
  expect_identical(names(out_3$Step3$Mean$P_value$none),         pairs)
  expect_identical(names(out_3$Step3$Mean$Permutation_interval), pairs)
  expect_identical(names(out_3$Step3$Var$Test_statistic),        pairs)
  expect_identical(names(out_3$Step3$Var$P_value$none),          pairs)
  expect_identical(names(out_3$Step3$Var$Permutation_interval),  pairs)
})

test_that("testMICOM() Step 2 statistic equals c computed from standardized pooled data", {
  W  <- lapply(res_3, function(x) x$Estimates$Weight_estimates)
  Xs <- scale(data.matrix(do.call(rbind, lapply(dl, function(x) x[, colnames(W[[1]])]))))
  
  for(p in list(c("Young", "Middle"), c("Young", "Old"), c("Middle", "Old"))) {
    c_hand <- diag(cor(Xs %*% t(W[[p[1]]]), Xs %*% t(W[[p[2]]])))
    expect_equal(out_3$Step2$Test_statistic[[paste(p, collapse = "_")]], c_hand,
                 tolerance = 1e-8)
  }
})

test_that("testMICOM() Step 2 p-values and quantiles match the permutation values", {
  for(k in seq_along(pairs)) {
    perm <- sapply(out_3$Step2$Bootstrap_values, function(r) r[[k]])  # (J x R)
    R    <- ncol(perm)
    expect_equal(out_3$Step2$P_value$none[[k]],
                 (rowSums(perm <= out_3$Step2$Test_statistic[[k]]) + 1) / (R + 1))
    m <- sum(seq_len(R + 1) / (R + 1) <= 0.05)
    expect_equal(out_3$Step2$Critical_value[[k]]["5%", ],
                 apply(perm, 1, function(v) c(-Inf, sort(v))[m + 1]))
  }
})

test_that("testMICOM() Step 2 quantile, p-value and decision agree", {
  for(k in seq_along(pairs)) {
    below <- out_3$Step2$Test_statistic[[k]] < out_3$Step2$Critical_value[[k]]["5%", ]
    expect_identical(unname(below), unname(out_3$Step2$P_value$none[[k]] <= 0.05))
    expect_identical(unname(out_3$Step2$Decision$none[["5%"]][[k]]), unname(!below))
  }
})

test_that("testMICOM() Step 3 statistics equal hand-computed values from the pooled estimation", {
  est <- csem(do.call(rbind, dl), model_composite)
  H   <- est$Estimates$Construct_scores
  g   <- rep(names(dl), times = sapply(dl, nrow))
  
  for(p in list(c("Young", "Middle"), c("Young", "Old"), c("Middle", "Old"))) {
    H1 <- H[g == p[1], , drop = FALSE]
    H2 <- H[g == p[2], , drop = FALSE]
    nm <- paste(p, collapse = "_")
    expect_equal(out_3$Step3$Mean$Test_statistic[[nm]],
                 colMeans(H1) - colMeans(H2), tolerance = 1e-8)
    expect_equal(out_3$Step3$Var$Test_statistic[[nm]],
                 log(apply(H1, 2, var)) - log(apply(H2, 2, var)), tolerance = 1e-8)
  }
})

test_that("testMICOM() p-values are named by construct, never 0, and print without NA", {
  R <- out_3$Information$Number_admissibles   # equals .R, as out_3 uses "replace"
  for(type in c("Mean", "Var")) {
    for(k in seq_along(pairs)) {
      p <- out_3$Step3[[type]]$P_value$none[[k]]
      expect_identical(names(p), names(out_3$Step3[[type]]$Test_statistic[[k]]))
      expect_true(all(p >= 1 / (R + 1) & p <= 1))
    }
  }
  expect_true(all(unlist(out_3$Step2$P_value) >= 1 / (R + 1)))
  expect_false(any(grepl("\\bNA\\b", capture.output(print(out_3)), perl = TRUE)))
})

## 3. .alpha -------------------------------------------------------------------
test_that("testMICOM() handles .alpha: quantiles, intervals, decisions", {
  out <- testMICOM(res_3, .alpha = c(0.10, 0.01), .R = 40, .seed = 1,
                   .handle_inadmissibles = "replace", .verbose = FALSE)
  
  expect_identical(out$Information$Alpha, c(0.01, 0.10))
  expect_identical(rownames(out$Step2$Critical_value[[1]]), c("1%", "10%"))
  expect_identical(rownames(out$Step3$Mean$Permutation_interval[[1]]),
                   c("0.5%", "5%", "95%", "99.5%"))
  
  for(a in c(0.01, 0.10)) {
    nm <- paste0(a * 100, "%")
    expect_identical(out$Step2$Decision$none[[nm]],
                     lapply(out$Step2$P_value$none, function(p) p > a))
    expect_identical(out$Step3$Var$Decision$none[[nm]],
                     lapply(out$Step3$Var$P_value$none, function(p) p > a))
  }
  
  # .alpha does not change statistics or p-values
  expect_equal(out$Step2$Test_statistic, out_3$Step2$Test_statistic)
  expect_equal(out$Step2$P_value,        out_3$Step2$P_value)
  
  expect_output(print(out), "10% quantile")
})

test_that("testMICOM() rejects invalid .alpha", {
  expect_error(testMICOM(res_3, .alpha = 0,   .R = 2, .verbose = FALSE))
  expect_error(testMICOM(res_3, .alpha = 1.2, .R = 2, .verbose = FALSE))
  expect_error(testMICOM(res_3, .alpha = "a", .R = 2, .verbose = FALSE))
  expect_error(testMICOM(res_3, .alpha = NA,  .R = 2, .verbose = FALSE))
})

test_that("testMICOM() rejects invalid .R and .approach_p_adjust", {
  expect_error(testMICOM(res_3, .R = 0,        .verbose = FALSE), "positive integer")
  expect_error(testMICOM(res_3, .R = 1.5,      .verbose = FALSE), "positive integer")
  expect_error(testMICOM(res_3, .R = NA_real_, .verbose = FALSE), "positive integer")
  expect_error(testMICOM(res_3, .R = 2, .approach_p_adjust = "bonferoni", 
                         .verbose = FALSE), "Unknown p-value adjustment")
})

## 4. Print method -------------------------------------------------------------
test_that("print.cSEMTestMICOM() shows the Step 2 quantile and the Step 3 note", {
  expect_output(print(out_3), "5% quantile")
  expect_output(print(out_3), "Only interpret Step 3")
  expect_output(print(out_3), "Young_Middle")
})

## 5. Row order of .id data sets -----------------------------------------------
# testMICOM() pools the group data in group order. For .id-built objects, the 
# rows of the original data need not be sorted by group. The results must not 
# depend on the row order of the .id data set.

set.seed(20240101)
shuffle_idx <- sample(seq_len(nrow(threecommonfactors_id)))
threecommonfactors_id_unordered <- threecommonfactors_id[shuffle_idx, ]
rownames(threecommonfactors_id_unordered) <- NULL
res_multi_id_linear_unordered <- csem(threecommonfactors_id_unordered, model_linear,
                                      .id = "Group_id")

test_that("sanity check: the shuffled id data set is actually unsorted by Group_id", {
  expect_true(is.unsorted(threecommonfactors_id_unordered$Group_id))
})

test_that("csem() per-group estimates are unaffected by row order in the .id data set", {
  expect_equal(
    lapply(res_multi_id_linear, function(x) x$Estimates$Path_estimates),
    lapply(res_multi_id_linear_unordered, function(x) x$Estimates$Path_estimates),
    tolerance = 1e-8
  )
})

test_that("testMICOM() Step 2 and Step 3 statistics are unaffected by row order in the .id data set", {
  out_ordered   <- testMICOM(res_multi_id_linear, .R = 5, .seed = 1,
                             .handle_inadmissibles = "replace", .verbose = FALSE)
  out_unordered <- testMICOM(res_multi_id_linear_unordered, .R = 5, .seed = 1,
                             .handle_inadmissibles = "replace", .verbose = FALSE)
  
  expect_equal(unname(out_ordered$Step2$Test_statistic),
               unname(out_unordered$Step2$Test_statistic), tolerance = 1e-8)
  expect_equal(unname(out_ordered$Step3$Mean$Test_statistic),
               unname(out_unordered$Step3$Mean$Test_statistic), tolerance = 1e-8)
  expect_equal(unname(out_ordered$Step3$Var$Test_statistic),
               unname(out_unordered$Step3$Var$Test_statistic), tolerance = 1e-8)
})

test_that("testMICOM() gives identical results for a list-built and an ordered .id-built object", {
  # Same rows in the same order (see dat and threecommonfactors_id in test-main.R),
  # hence identical permutations for the same seed. Names differ 
  # (e.g., "group1_group2" vs. "1_2"), so names are dropped before comparing.
  out_list <- testMICOM(res_multi_linear, .R = 5, .seed = 1,
                        .handle_inadmissibles = "replace", .verbose = FALSE)
  out_id   <- testMICOM(res_multi_id_linear, .R = 5, .seed = 1,
                        .handle_inadmissibles = "replace", .verbose = FALSE)
  
  for(el in list(c("Step2", "Test_statistic"),
                 c("Step2", "Critical_value"),
                 c("Step2", "P_value"),
                 c("Step3", "Mean", "Test_statistic"),
                 c("Step3", "Mean", "P_value"),
                 c("Step3", "Var",  "Test_statistic"),
                 c("Step3", "Var",  "P_value"))) {
    expect_equal(unlist(out_list[[el]], use.names = FALSE),
                 unlist(out_id[[el]],   use.names = FALSE),
                 tolerance = 1e-8,
                 label = paste(el, collapse = "$"))
  }
})


## 6. Ordinal indicators -------------------------------------------------------
test_that("testMICOM() stops for models with categorical indicators (OrdPLS)", {
  d_ord  <- dat_OrdPLS_all_ordinal
  dl_ord <- split(d_ord, rep(c("A", "B"), length.out = nrow(d_ord)))
  expect_error(testMICOM(csem(dl_ord, model_composite), .R = 2, .verbose = FALSE),
               "not applicable if polychoric or polyserial")
  
  # mixed ordinal and continuous indicators (polyserial)
  d_mix  <- dat_OrdPLS_ordinal_continuous
  dl_mix <- split(d_mix, rep(c("A", "B"), length.out = nrow(d_mix)))
  expect_error(testMICOM(csem(dl_mix, model_composite), .R = 2, .verbose = FALSE),
               "not applicable if polychoric or polyserial")
})

## 7. Singular permutation subsamples ------------------------------------------
test_that("testMICOM() handles singular permutation subsamples", {
  set.seed(42)
  n2 <- 30
  e1 <- rnorm(n2)
  e2 <- 0.5 * e1 + rnorm(n2, sd = 0.5)
  e3 <- 0.5 * e1 + 0.5 * e2 + rnorm(n2, sd = 0.5)
  df_mg <- data.frame(
    y11 = e1 + rnorm(n2, sd = 0.4), y12 = e1 + rnorm(n2, sd = 0.4), y13 = e1 + rnorm(n2, sd = 0.4),
    y21 = c(rep(0, 14), 1, rep(0, 14), 1),
    y22 = e2 + rnorm(n2, sd = 0.4), y23 = e2 + rnorm(n2, sd = 0.4),
    y31 = e3 + rnorm(n2, sd = 0.4), y32 = e3 + rnorm(n2, sd = 0.4), y33 = e3 + rnorm(n2, sd = 0.4),
    g = c(rep("A", 15), rep("B", 15))
  )
  res_mg <- csem(df_mg, model_composite, .id = "g")
  expect_equal(sum(unlist(verify(res_mg))), 0)

  w_drop <- testthat::capture_warnings(
    out_drop <- testMICOM(res_mg, .R = 20, .seed = 1,
                          .handle_inadmissibles = "drop", .verbose = FALSE)
  )
  expect_true(any(grepl("permutation run\\(s\\) produced an error and were dropped", w_drop)))
  expect_lt(out_drop$Information$Number_admissibles, 20)
  expect_gte(out_drop$Information$Number_admissibles, 1)

  w_rep <- testthat::capture_warnings(
    out_rep <- testMICOM(res_mg, .R = 20, .seed = 1,
                         .handle_inadmissibles = "replace", .verbose = FALSE)
  )
  expect_true(any(grepl("permutation run\\(s\\) produced an error and were treated as inadmissible", w_rep)))
  expect_equal(out_rep$Information$Number_admissibles, 20)
})