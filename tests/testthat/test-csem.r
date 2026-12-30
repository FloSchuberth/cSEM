# ==============================================================================
# Helpers
# ==============================================================================
# The following objects come from setup-main.R: comparecSEM(), model_linear,
# model_nonlinear_cubic, threecommonfactors.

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

## Kettenring's approaches on the satisfaction data
model_kettenring <- "
IMAG <~ imag1 + imag2 + imag3 + imag4
EXPE <~ expe1 + expe2
QUAL <~ qual1 + qual2 + qual3
IMAG ~~ EXPE
IMAG ~~ QUAL
EXPE ~~ QUAL
"
approaches_kettenring <- c("SUMCORR", "MAXVAR", "SSQCORR", "MINVAR", "GENVAR")

fit_kettenring <- function() {
  res <- lapply(approaches_kettenring, function(a) {
    withr::local_seed(1)
    csem(satisfaction, model_kettenring, .approach_weights = a)
  })
  names(res) <- approaches_kettenring
  res
}

# ==============================================================================
# Input checks
# ==============================================================================
test_that("No data/model provided causes an error", {
  expect_error(csem(.model = model_linear))
  expect_error(csem(.data = threecommonfactors))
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
# Kettenring's criteria
# ==============================================================================
test_that("GENVAR and SSQCORR optimize their criterion", {
  res_kettenring <- fit_kettenring()
  P    <- lapply(res_kettenring, function(x) x$Estimates$Proxy_VCV)
  ssq  <- sapply(P, function(x) sum(x^2))
  dets <- sapply(P, det)
  
  # Each criterion beats the solutions of the other criteria. For this model,
  # the criteria lead to clearly different solutions.
  expect_true(all(ssq["SSQCORR"] > ssq[setdiff(approaches_kettenring, "SSQCORR")]))
  expect_true(all(dets["GENVAR"] < dets[setdiff(approaches_kettenring, "GENVAR")]))
  
  # Optima of an independent implementation (multistart optimization over
  # the unit spheres of the block-specific weights)
  expect_equal(unname(dets["GENVAR"]), 0.2113091, tolerance = 1e-5)
  expect_equal(unname(ssq["SSQCORR"]), 5.3923942, tolerance = 1e-5)
})

test_that("Kettenring's approaches return weights with positive loading sums", {
  res_kettenring <- fit_kettenring()
  for(a in approaches_kettenring) {
    loading_sums <- rowSums(res_kettenring[[a]]$Estimates$Loading_estimates)
    if(a == "SUMCORR") {
      expect_gt(sum(loading_sums), 0)
    } else {
      expect_true(all(loading_sums > 0), label = a)
    }
  }
})

# ==============================================================================
# Adjusted R2 of nonlinear models
# ==============================================================================
test_that("The adjusted R2 of a nonlinear model counts all regressors", {
  model <- "
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3
  QUAL <~ qual1 + qual2 + qual3
  EXPE ~ IMAG
  QUAL ~ EXPE + IMAG + IMAG.IMAG
  "
  r <- csem(satisfaction, model, .disattenuate = FALSE)
  n <- nrow(satisfaction)
  k <- c(EXPE = 1, QUAL = 3)[names(r$Estimates$R2)]
  expect_equal(r$Estimates$R2adj, 
               1 - (1 - r$Estimates$R2) * (n - 1) / (n - k - 1))
})

# ==============================================================================
# Replacement approach
# ==============================================================================
test_that("The replacement approach recovers the population path coefficients", {
  # population: E1 = .3 X1 + .2 X2 + .15 (X1^2 - 1), E2 = .5 E1 + .2 X1 + .1 X2
  withr::local_seed(1)
  n  <- 1e5
  X  <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .4, .4, 1), 2))
  s1 <- .3 * X[, 1] + .2 * X[, 2] + .15 * (X[, 1]^2 - 1)
  E1 <- s1 + rnorm(n, sd = sqrt(1 - var(s1)))
  s2 <- .5 * E1 + .2 * X[, 1] + .1 * X[, 2]
  E2 <- s2 + rnorm(n, sd = sqrt(1 - var(s2)))
  ind <- function(f) sapply(c(.8, .75, .7), function(l) l * f + rnorm(n, sd = sqrt(1 - l^2)))
  d <- as.data.frame(cbind(ind(X[, 1]), ind(X[, 2]), ind(E1), ind(E2)))
  names(d) <- paste0(rep(c("a", "b", "c", "e"), each = 3), 1:3)
  model <- "
  X1 =~ a1 + a2 + a3
  X2 =~ b1 + b2 + b3
  E1 =~ c1 + c2 + c3
  E2 =~ e1 + e2 + e3
  E1 ~ X1 + X2 + X1.X1
  E2 ~ E1 + X1 + X2
  "
  r <- csem(d, model, .approach_nl = "replace", .normality = TRUE)
  P <- r$Estimates$Path_estimates
  expect_equal(unname(P["E1", c("X1", "X2", "X1.X1")]), c(.3, .2, .15), 
               tolerance = 0.03)
  expect_equal(unname(P["E2", c("E1", "X1", "X2")]), c(.5, .2, .1),
               tolerance = 0.03)
  
  # Construct names containing "_" and "zeta" must not be mistaken for 
  # structural error terms (zeta_<name>): E_zeta checks the mapping of the 
  # error variance, X_zeta the detection of error terms
  model_us <- gsub("X2", "X_zeta", gsub("E1", "E_zeta", model))
  r_us <- csem(d, model_us, .approach_nl = "replace", .normality = TRUE)
  expect_equal(unname(r_us$Estimates$Path_estimates), unname(P))
  
  # Adjusted R2 counts the intercept (E2 goes through the replace loop,
  # E1 through the default nonlinear expression)
  k <- c(E1 = 3, E2 = 3)[names(r$Estimates$R2)]
  expect_equal(r$Estimates$R2adj,
               1 - (1 - r$Estimates$R2) * (n - 1) / (n - k - 1))
})

test_that("The replacement approach handles nonlinear terms of endogenous constructs", {
  # population: E1 = .4 X1 + .3 X2, E2 = .4 E1 + .2 X1 + .15 (E1 X1 - E[E1 X1])
  withr::local_seed(2)
  n   <- 1e5
  X   <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, .4, .4, 1), 2))
  s1  <- .4 * X[, 1] + .3 * X[, 2]
  E1  <- s1 + rnorm(n, sd = sqrt(1 - var(s1)))
  int <- E1 * X[, 1]
  s2  <- .4 * E1 + .2 * X[, 1] + .15 * (int - mean(int))
  E2  <- s2 + rnorm(n, sd = sqrt(1 - var(s2)))
  ind <- function(f) sapply(c(.8, .75, .7), function(l) l * f + rnorm(n, sd = sqrt(1 - l^2)))
  d <- as.data.frame(cbind(ind(X[, 1]), ind(X[, 2]), ind(E1), ind(E2)))
  names(d) <- paste0(rep(c("a", "b", "c", "e"), each = 3), 1:3)
  model <- "
  X1 =~ a1 + a2 + a3
  X2 =~ b1 + b2 + b3
  E1 =~ c1 + c2 + c3
  E2 =~ e1 + e2 + e3
  E1 ~ X1 + X2
  E2 ~ E1 + X1 + E1.X1
  "
  r <- csem(d, model, .approach_nl = "replace", .normality = TRUE)
  P <- r$Estimates$Path_estimates
  expect_equal(unname(P["E1", c("X1", "X2")]), c(.4, .3), tolerance = 0.03)
  expect_equal(unname(P["E2", c("E1", "X1", "E1.X1")]), c(.4, .2, .15), 
               tolerance = 0.03)
})

# ==============================================================================
# Croon approach
# ==============================================================================
test_that("Croon's approach uses standardized loadings", {
  model <- "
  IMAG =~ imag1
  EXPE =~ expe1 + expe2 + expe3 + expe4
  EXPE ~ IMAG
  "
  r   <- csem(satisfaction, model, .approach_weights = "unit")
  f   <- lavaan::cfa("EXPE =~ expe1 + expe2 + expe3 + expe4", satisfaction)
  ss  <- lavaan::standardizedSolution(f)
  ind <- paste0("expe", 1:4)
  
  expect_equal(r$Estimates$Reliabilities[["IMAG"]], 1)
  expect_equal(unname(r$Estimates$Loading_estimates["EXPE", ind]),
               ss$est.std[ss$op == "=~"],
               tolerance = 1e-5)
})

test_that("Croon's approach with Bartlett weights uses standardized loadings", {
  model <- "
  EXPE =~ expe1 + expe2 + expe3 + expe4
  QUAL =~ qual1 + qual2 + qual3 + qual4
  QUAL ~ EXPE
  "
  r <- csem(satisfaction, model, .approach_weights = "bartlett")
  
  for(j in c("EXPE", "QUAL")) {
    ind    <- paste0(tolower(j), 1:4)
    f      <- lavaan::cfa(paste0(j, " =~ ", paste0(ind, collapse = " + ")),
                          satisfaction, std.lv = TRUE)
    std    <- lavaan::lavInspect(f, "std.all")
    lambda <- c(std$lambda)
    theta  <- unname(diag(std$theta))
    R      <- cor(satisfaction[, ind])
    
    # Bartlett weights of a single factor are proportional to Theta^-1 lambda,
    # scaled such that the proxy has unit variance
    w <- lambda / theta
    w <- w / sqrt(c(t(w) %*% R %*% w))
    
    expect_equal(unname(r$Estimates$Weight_estimates[j, ind]), w,
                 tolerance = 1e-5)
    expect_equal(unname(r$Estimates$Loading_estimates[j, ind]), lambda,
                 tolerance = 1e-5)
    expect_equal(r$Estimates$Reliabilities[[j]], sum(w * lambda)^2,
                 tolerance = 1e-5)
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
# VIF with 2SLS
# ==============================================================================
test_that("The 2SLS VIF refers to the regressors of the second stage", {
  model <- "
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3
  QUAL <~ qual1 + qual2 + qual3
  VAL  <~ val1 + val2 + val3
  SAT  <~ sat1 + sat2 + sat3
  EXPE ~ IMAG
  QUAL ~ IMAG
  VAL  ~ IMAG
  SAT  ~ EXPE + QUAL + VAL
  "
  r <- csem(satisfaction, model, .disattenuate = FALSE,
            .approach_paths = "2SLS",
            .instruments = list(SAT = c("IMAG", "QUAL", "VAL")))
  H <- as.data.frame(r$Estimates$Construct_scores)
  X_hat <- cbind(EXPE = fitted(lm(EXPE ~ IMAG + QUAL + VAL, H)),
                 QUAL = H$QUAL, VAL = H$VAL)
  vif <- diag(solve(cor(X_hat)))
  expect_equal(r$Estimates$VIF$SAT[names(vif)], vif)
  # assess() lists only the regressors of SAT, not the instruments
  a <- assess(r, .quality_criterion = "vif")
  expect_setequal(colnames(a$VIF), c("EXPE", "QUAL", "VAL"))
})