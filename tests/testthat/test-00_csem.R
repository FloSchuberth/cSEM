# Tests for R/00_csem.R: csem()
#
# Tests that call csem() but check a specific internal step are in the test file
# of that step, e.g. test-estimators_paths.R, test-estimators_weights.R and
# test-helper_foreman.R.

# ==============================================================================
# Helpers
# ==============================================================================
# The following objects come from setup-main.R: comparecSEM(), model_linear,
# model_nonlinear_cubic, threecommonfactors, threecommonfactors_id,
# res_multi_id_linear.

## Load a DGP (Sigma, model_Sigma, pop_params_Sigma) from tests/data and draw
## a data set whose sample covariance matrix equals Sigma exactly
load_dgp <- function(name, n) {
  e <- new.env()
  load(file = file.path("../data", paste0(name, ".RData")), envir = e)
  e$data <- MASS::mvrnorm(n, rep(0, nrow(e$Sigma$Sigma)),
                          Sigma = e$Sigma$Sigma, empirical = TRUE)
  e
}

## Compare estimates with population values via comparecSEM()
compare_estimates <- function(.res, .dgp,
                              .what = c("Path_estimates", "Loading_estimates",
                                        "Weight_estimates")) {
  pop <- c("Path_estimates"    = "Path_coefficients",
           "Loading_estimates" = "Loadings",
           "Weight_estimates"  = "Weights")
  out <- lapply(.what, function(w) {
    comparecSEM(.res, .what = w, .dgp$pop_params_Sigma[[pop[[w]]]])
  })
  names(out) <- .what
  out
}

## In the second-order DGPs, the population loadings are stored in a different
## order than the estimates: rows 15:17 come first
reorder_2ndorder_loadings <- function(.loadings) {
  l1 <- .loadings[, c("Pop_value", "Pop_value_name")]
  l1 <- l1[c(15:17, 1:14, 18:23), ]
  cbind(.loadings[, 1:2], l1)
}

## Expect each compared quantity to equal its population value. `.tolerance`
## is a named vector (names as in `.cmp`); unnamed quantities use the
## testthat default.
expect_pop_values <- function(.cmp, .tolerance = NULL, .label = "") {
  for(w in names(.cmp)) {
    tol <- if(w %in% names(.tolerance)) .tolerance[[w]] else testthat_tolerance()
    expect_equal(.cmp[[w]]$Estimate, .cmp[[w]]$Pop_value, tolerance = tol,
                 label = paste(.label, w))
  }
}

## Data for the nonlinear model with cubic terms
simulate_nonlinear_data <- function(n, seed) {
  withr::local_seed(seed)
  
  rho12 <- -0.30
  gamma <- c(
    gamma1   =  0.50, gamma2   = -0.30, gamma12  = -0.20,
    gamma11  =  0.10, gamma22  = -0.15,
    gamma111 =  0.08, gamma222 = -0.06,
    gamma112 =  0.12, gamma122 = -0.10
  )
  
  var_signal <- 0.6827232
  sd_zeta <- sqrt(1 - var_signal)  # forces Var(eta3) = 1; R^2 ends up ~0.68
  loading <- 0.80
  err_sd  <- sqrt(1 - loading^2)
  
  L <- chol(matrix(c(1, rho12, rho12, 1), 2, 2))
  eta_exo <- matrix(rnorm(2 * n), n) %*% L
  eta1 <- eta_exo[, 1]
  eta2 <- eta_exo[, 2]
  
  zeta <- rnorm(n, sd = sd_zeta)
  eta3 <- gamma["gamma1"] * eta1 + gamma["gamma2"] * eta2 +
    gamma["gamma12"] * eta1 * eta2 +
    gamma["gamma11"] * eta1^2 + gamma["gamma22"] * eta2^2 +
    gamma["gamma111"] * eta1^3 + gamma["gamma222"] * eta2^3 +
    gamma["gamma112"] * eta1^2 * eta2 + gamma["gamma122"] * eta1 * eta2^2 +
    zeta
  
  make_indicators <- function(eta, prefix) {
    d <- data.frame(
      v1 = loading * eta + rnorm(n, sd = err_sd),
      v2 = loading * eta + rnorm(n, sd = err_sd),
      v3 = loading * eta + rnorm(n, sd = err_sd)
    )
    names(d) <- paste0(prefix, 1:3)
    d
  }
  
  dat <- cbind(
    make_indicators(eta1, "y1_"),
    make_indicators(eta2, "y2_"),
    make_indicators(eta3, "y3_")
  )
  
  list(data = dat, truth = gamma)
}

## Extract a single path estimate by name from a summarize() object
get_est <- function(.summary, .name) {
  tab <- .summary$Estimates$Path_estimates
  row <- tab[tab$Name == .name, ]
  if (nrow(row) != 1) {
    stop(
      "Could not find a unique path named '", .name, "' in Path_estimates.\n",
      "Available names:\n", paste(tab$Name, collapse = "\n"),
      "\nAdjust get_est()/the Name strings below to match."
    )
  }
  row$Estimate
}

# ==============================================================================
# Input checks
# ==============================================================================
test_that("No data/model provided causes an error", {
  expect_error(csem(.model = model_linear))
  expect_error(csem(.data = threecommonfactors))
})

test_that("csem() stops for 2SLS with second-order constructs", {
  model <- "
  LOY  ~ c4 + IMAG
  IMAG ~ QUAL
  c4   =~ EXPE + VAL
  EXPE =~ expe1 + expe2 + expe3
  VAL  =~ val1 + val2 + val3
  IMAG =~ imag1 + imag2 + imag3
  QUAL =~ qual1 + qual2 + qual3
  LOY  =~ loy1 + loy2 + loy3
  "
  instr <- list(LOY = c("c4", "QUAL"))
  expect_error(
    csem(satisfaction, model, .approach_paths = "2SLS", .instruments = instr),
    "not available for models containing second-order constructs"
  )
})

# ==============================================================================
# Linear DGPs
# ==============================================================================
test_that("DGP_linear_2commonfactors is correctly estimated", {
  dgp <- load_dgp("DGP_linear_2commonfactors", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp, c("Path_estimates", "Loading_estimates"))
  expect_pop_values(cmp)
})

test_that("DGP_linear_2composites is correctly estimated", {
  dgp <- load_dgp("DGP_linear_2composites", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp)
  expect_pop_values(cmp)
})

### DGP_linear_3commonfactors: all weighting approaches -------------------------
# Note: the tolerance is necessary since Croon correction requires a CFA (i.e. ML
# estimation) which is only consistent (i.e. will not exactly reproduce the
# population values for a finite sample size). Similarly for GSCAm.
dominant_3 <- c("eta1" = "y11", "eta2" = "y21", "eta3" = "y31")

settings_3cf <- list(
  list(approach = "PLS-PM", mode = "modeA"),
  list(approach = "PLS-PM", mode = "modeB")
)
for(i in c("GSCA", "SUMCORR", "MAXVAR", "MINVAR", "GENVAR", "SSQCORR",
           "PCA", "unit", "bartlett", "regression")) {
  settings_3cf[[length(settings_3cf) + 1]] <- list(approach = i, mode = NULL)
}

for(setting in settings_3cf) {
  label <- paste(c(setting$approach, setting$mode), collapse = " ")
  test_that(paste("DGP_linear_3commonfactors:", label, "yields correct results"), {
    dgp  <- load_dgp("DGP_linear_3commonfactors", n = 300)
    args <- list(.data = dgp$data, .model = dgp$model_Sigma,
                 .approach_weights = setting$approach,
                 .dominant_indicators = dominant_3)
    if(!is.null(setting$mode)) args$.PLS_modes <- setting$mode
    res <- do.call(csem, args)
    cmp <- compare_estimates(res, dgp, c("Path_estimates", "Loading_estimates"))
    expect_pop_values(cmp, .tolerance = c("Path_estimates" = 0.01,
                                          "Loading_estimates" = 0.01),
                      .label = label)
  })
}

### DGP_linear_3composites: consistent weighting approaches ----------------------
# - "PCA" is excluded as weights obtained by PCA are not population weights but
#   simply the first principal component of S_jj.
# - "unit" is excluded as unit weights are inconsistent "estimates" for the
#   population weights (weights are simply set to 1 and scaled).
# - "bartlett" and "regression" are excluded as they are not meaningful
#   for models containing concepts modeled as composites
for(i in c("PLS-PM", "GSCA", "SUMCORR", "MAXVAR", "MINVAR", "GENVAR", "SSQCORR")) {
  test_that(paste("DGP_linear_3composites:", i, "yields correct results"), {
    dgp <- load_dgp("DGP_linear_3composites", n = 300)
    res <- csem(dgp$data, dgp$model_Sigma, .approach_weights = i,
                .dominant_indicators = dominant_3)
    cmp <- compare_estimates(res, dgp)
    expect_pop_values(cmp, .tolerance = c("Path_estimates"    = 0.001,
                                          "Loading_estimates" = 0.001,
                                          "Weight_estimates"  = 0.001),
                      .label = i)
  })
}

# ==============================================================================
# Second-order DGPs
# ==============================================================================
test_that("DGP_2ndorder_cf_of_cfs is correctly estimated", {
  dgp <- load_dgp("DGP_2ndorder_cf_of_cfs", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp, c("Path_estimates", "Loading_estimates"))
  cmp$Loading_estimates <- reorder_2ndorder_loadings(cmp$Loading_estimates)
  expect_pop_values(cmp)
})

test_that("DGP_2ndorder_cf_of_composites is correctly estimated", {
  dgp <- load_dgp("DGP_2ndorder_cf_of_composites", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp)
  cmp$Loading_estimates <- reorder_2ndorder_loadings(cmp$Loading_estimates)
  expect_pop_values(cmp)
})

test_that("DGP_2ndorder_composite_of_cfs is correctly estimated", {
  dgp <- load_dgp("DGP_2ndorder_composite_of_cfs", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp)
  cmp$Loading_estimates <- reorder_2ndorder_loadings(cmp$Loading_estimates)
  expect_pop_values(cmp, .tolerance = c("Path_estimates" = 0.01))
})

test_that("DGP_2ndorder_composite_of_composites is correctly estimated", {
  dgp <- load_dgp("DGP_2ndorder_composite_of_composites", n = 200)
  res <- csem(dgp$data, dgp$model_Sigma)
  cmp <- compare_estimates(res, dgp)
  cmp$Loading_estimates <- reorder_2ndorder_loadings(cmp$Loading_estimates)
  expect_pop_values(cmp)
})

# ==============================================================================
# Nonlinear model with cubic terms
# ==============================================================================
test_that("csem recovers the effects of a nonlinear model with cubic terms", {
  # Allowed relative difference between estimate and true value
  tol <- 0.06
  
  sim <- simulate_nonlinear_data(n = 100000, seed = 20260819)
  res <- csem(.data = sim$data, .model = model_nonlinear_cubic)
  s   <- summarize(res)
  
  expected <- c(
    # Linear effects
    "ETA3 ~ ETA1"           =  0.50,
    "ETA3 ~ ETA2"           = -0.30,
    # Quadratic and two-way interaction effects
    "ETA3 ~ ETA1.ETA2"      = -0.20,
    "ETA3 ~ ETA1.ETA1"      =  0.10,
    "ETA3 ~ ETA2.ETA2"      = -0.15,
    # Cubic effects (exercises CubicCubic)
    "ETA3 ~ ETA1.ETA1.ETA1" =  0.08,
    "ETA3 ~ ETA2.ETA2.ETA2" = -0.06,
    # Quadratic-times-linear effects
    "ETA3 ~ ETA1.ETA1.ETA2" =  0.12,
    "ETA3 ~ ETA2.ETA2.ETA1" = -0.10
  )
  for(name in names(expected)) {
    expect_equal(get_est(s, name), expected[[name]], tolerance = tol,
                 label = name)
  }
})

# ==============================================================================
# Multigroup estimation
# ==============================================================================
test_that("csem() ignores unused levels of a factor given to .id", {
  dat <- as.data.frame(threecommonfactors)
  dat$group <- factor(rep(c("a", "b"), 250), levels = c("a", "b", "c"))
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  res <- csem(dat, model, .id = "group")
  
  expect_named(res, c("a", "b"))
  for (g in c("a", "b")) {
    ref <- csem(subset(dat, group == g, select = -group), model)
    expect_equal(res[[g]]$Estimates$Path_estimates,
                 ref$Estimates$Path_estimates)
  }
})

test_that("csem() stops if the column given to .id contains NA", {
  dat <- as.data.frame(threecommonfactors)
  dat$group <- rep(c("a", "b"), 250)
  dat$group[3] <- NA
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  expect_error(csem(dat, model, .id = "group"), "missing values")
})

# ==============================================================================
# Row order of .id data sets
# ==============================================================================
# For .id-built objects, the rows of the original data need not be sorted by
# group. The estimates must not depend on the row order of the .id data set.

set.seed(20240101)
shuffle_idx <- sample(seq_len(nrow(threecommonfactors_id)))
threecommonfactors_id_unordered <- threecommonfactors_id[shuffle_idx, ]
rownames(threecommonfactors_id_unordered) <- NULL
res_multi_id_linear_unordered <- csem(threecommonfactors_id_unordered, model_linear,
                                      .id = "Group_id")

test_that("csem() per-group estimates are unaffected by row order in the .id data set", {
  expect_equal(
    lapply(res_multi_id_linear, function(x) x$Estimates$Path_estimates),
    lapply(res_multi_id_linear_unordered, function(x) x$Estimates$Path_estimates),
    tolerance = 1e-8
  )
})
