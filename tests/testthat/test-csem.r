# ==============================================================================
# General tests 
# ==============================================================================
test_that("No data/model provided causes an error", {
  expect_error(
    csem(.model = model)
  )
  expect_error(
    csem(.data = dat)
  )
})

# ==============================================================================
# DGPs
# ==============================================================================
### DGP_linear_2commonfactors --------------------------------------------------
# Loads Sigma, models and population values
load(file = "../data/DGP_linear_2commonfactors.RData")

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), 
                     Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)

## Test
test_that("DPG_linear_2commonfactors is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value)
  expect_equal(loadings$Estimate, loadings$Pop_value)
})

### DGP_linear_2composites =====================================================
# Loads Sigma, models and population values
load(file = "../data/DGP_linear_2composites.RData")

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), 
                     Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
weights  <- comparecSEM(res, .what = "Weight_estimates", pop_params_Sigma$Weights)

## Test
test_that("DPG_linear_2composites is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value)
  expect_equal(loadings$Estimate, loadings$Pop_value)
  expect_equal(weights$Estimate, weights$Pop_value)
})

### DGP_linear_3commonfactors ==================================================
# Loads Sigma, models and population values
load(file = "../data/DGP_linear_3commonfactors.RData") 

## Draw data
dat <- MASS::mvrnorm(300, rep(0, nrow(Sigma$Sigma)), 
                     Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
for(i in c("PLS-PM", "GSCA", "SUMCORR", "MAXVAR", "MINVAR", "GENVAR", "SSQCORR",
           "PCA", "unit", "bartlett", "regression")) {
  
  if(i == "PLS-PM"){
    for(j in c("modeA","modeB")){
      res <-  csem(dat, model_Sigma, .approach_weights = i,.PLS_modes = j, 
                   .dominant_indicators = c("eta1" = "y11", "eta2" = "y21", "eta3" = "y31"))
      
      ## Comparison
      path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
      loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
      
      ## Test
      # Note: the tolerance is necessary since Croon correction requires a CFA (i.e. ML estimation)
      # which is only consistent (i.e. will not exactly reproduce the population values for a finite sample size)
      # Similarly for GSCAm.
      test_that(paste("Weighting approach", i, "yields correct results"), {
        expect_equal(path$Estimate, path$Pop_value, tolerance = 0.01)
        expect_equal(loadings$Estimate, loadings$Pop_value, tolerance = 0.01)
      })
    }
  }else{
    
    res <-  csem(dat, model_Sigma, .approach_weights = i, 
                 .dominant_indicators = c("eta1" = "y11", "eta2" = "y21", "eta3" = "y31"))
    
    ## Comparison
    path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
    loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
    
    ## Test
    # Note: the tolerance is necessary since Croon correction requires a CFA (i.e. ML estimation)
    # which is only consistent (i.e. will not exactly reproduce the population values for a finite sample size)
    # Similarly for GSCAm.
    test_that(paste("Weighting approach", i, "yields correct results"), {
      expect_equal(path$Estimate, path$Pop_value, tolerance = 0.01)
      expect_equal(loadings$Estimate, loadings$Pop_value, tolerance = 0.01)
    })
  }
}

### DGP_linear_3compostites ====================================================
# Loads Sigma, models and population values
load(file = "../data/DGP_linear_3composites.RData") 

## Draw data
dat <- MASS::mvrnorm(300, rep(0, nrow(Sigma$Sigma)), 
                     Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
for(i in c("PLS-PM", "GSCA", "SUMCORR", "MAXVAR", "MINVAR", "GENVAR", "SSQCORR")) {
  ## - "PCA" is excluded as weights obtained by PCA are not population weights but 
  ##   simply the first principal component of S_jj.
  ## - "unit" is excluded as unit weights are inconsitent "estimates" for the
  ##   population weights (weights are simply set to 1 and scaled).
  ## - "bartlett" and "regression" are excluded as they are not meaningful 
  ##   for models containing concepts modeled as composites
  res <-  csem(dat, model_Sigma, .approach_weights = i, 
               .dominant_indicators = c("eta1" = "y11", "eta2" = "y21", "eta3" = "y31"))
  
  ## Comparison
  path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
  loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
  weights  <- comparecSEM(res, .what = "Weight_estimates", pop_params_Sigma$Weights)
  
  ## Test
  test_that(paste("Weighting approach", i, "yields correct results"), {
    expect_equal(path$Estimate, path$Pop_value, tolerance = 0.001)
    expect_equal(loadings$Estimate, loadings$Pop_value, tolerance = 0.001)
    expect_equal(weights$Estimate, weights$Pop_value, tolerance = 0.001)
  })
}

### DGP_2ndorder - Common factor of common factors =============================
# Loads Sigma, models and population values
load(file = "../data/DGP_2ndorder_cf_of_cfs.RData")  

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)

## Reorder to match estimate and population value
l1 <- loadings[, c("Pop_value", "Pop_value_name")]
l1 <- l1[c(15:17,1:14,18:23), ]
loadings <- cbind(loadings[, 1:2], l1)

## Test
test_that("DPG_2ndorder_cf_of_cfs is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value)
  expect_equal(loadings$Estimate, loadings$Pop_value)
})

### DGP_2ndorder - Common factor of composites =================================
# Loads Sigma, models and population values
load(file = "../data/DGP_2ndorder_cf_of_composites.RData")  

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
weights  <- comparecSEM(res, .what = "Weight_estimates", pop_params_Sigma$Weights)

## Reorder to match estimate and population value
l1 <- loadings[, c("Pop_value", "Pop_value_name")]
l1 <- l1[c(15:17,1:14,18:23), ]
loadings <- cbind(loadings[, 1:2], l1)

## Test
test_that("DPG_2ndorder_cf_of_composites is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value)
  expect_equal(loadings$Estimate, loadings$Pop_value)
  expect_equal(weights$Estimate, weights$Pop_value)
})

### DGP_2ndorder - Composite of common factors =================================
# Loads Sigma, models and population values
load(file = "../data/DGP_2ndorder_composite_of_cfs.RData")  

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
weights  <- comparecSEM(res, .what = "Weight_estimates", pop_params_Sigma$Weights)

## Reorder to match estimate and population value
l1 <- loadings[, c("Pop_value", "Pop_value_name")]
l1 <- l1[c(15:17,1:14,18:23), ]
loadings <- cbind(loadings[, 1:2], l1)

## Test
test_that("DPG_2ndorder_composites_of_cfs is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value, tolerance = 0.01)
  expect_equal(loadings$Estimate, loadings$Pop_value)
  expect_equal(weights$Estimate, weights$Pop_value)
})
### DGP_2ndorder - Composite of composites =====================================
# Loads Sigma, models and population values
load(file = "../data/DGP_2ndorder_composite_of_composites.RData")  

## Draw data
dat <- MASS::mvrnorm(200, rep(0, nrow(Sigma$Sigma)), Sigma = Sigma$Sigma, empirical = TRUE)

## Estimate
res <-  csem(dat, model_Sigma)

## Comparison
path     <- comparecSEM(res, .what = "Path_estimates", pop_params_Sigma$Path_coefficients)
loadings <- comparecSEM(res, .what = "Loading_estimates", pop_params_Sigma$Loadings)
weights  <- comparecSEM(res, .what = "Weight_estimates", pop_params_Sigma$Weights)

## Reorder to match estimate and population value
l1 <- loadings[, c("Pop_value", "Pop_value_name")]
l1 <- l1[c(15:17,1:14,18:23), ]
loadings <- cbind(loadings[, 1:2], l1)

## Test
test_that("DPG_2ndorder_composites_of_composites is correctly estimated", {
  expect_equal(path$Estimate, path$Pop_value)
  expect_equal(loadings$Estimate, loadings$Pop_value)
  expect_equal(weights$Estimate, weights$Pop_value)
})

### Non-linear model with cubic term ===========================================
# helper function to generate data
simulate_nonlinear_data <- function(n, seed) {
  set.seed(seed)
  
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

# helper function to extract results
get_est <- function(name) {
  tab <- s$Estimates$Path_estimates
  row <- tab[tab$Name == name, ]
  if (nrow(row) != 1) {
    stop(
      "Could not find a unique path named '", name, "' in Path_estimates.\n",
      "Available names:\n", paste(tab$Name, collapse = "\n"),
      "\nAdjust get_est()/the Name strings below to match."
    )
  }
  row$Estimate
}

# Allowed relative difference between estimate and true value
tol <- 0.06   

# generate data
data_nonlinear_cubic <- simulate_nonlinear_data(n = 100000, seed = 20260819)

# Estimate model
res_single_nonlinear_cubic <- csem(.data = data_nonlinear_cubic$data, .model = model_nonlinear_cubic)
s   <- summarize(res_single_nonlinear_cubic)


test_that("csem estimates the linear effects correctly", {
  expect_equal(get_est("ETA3 ~ ETA1"), 0.50, tolerance = tol)
  expect_equal(get_est("ETA3 ~ ETA2"), -0.30, tolerance = tol)
})

test_that("csem estimates the quadratic and two-way interaction effects correctly", {
  expect_equal(get_est("ETA3 ~ ETA1.ETA2"), -0.20, tolerance = tol)
  expect_equal(get_est("ETA3 ~ ETA1.ETA1"), 0.10, tolerance = tol)
  expect_equal(get_est("ETA3 ~ ETA2.ETA2"), -0.15, tolerance = tol)
})

test_that("csem recovers the cubic effects (exercises CubicCubic)", {
  expect_equal(get_est("ETA3 ~ ETA1.ETA1.ETA1"), 0.08, tolerance = tol)
  expect_equal(get_est("ETA3 ~ ETA2.ETA2.ETA2"), -0.06, tolerance = tol)
})

test_that("csem recovers the quadratic-times-linear effects", {
  expect_equal(get_est("ETA3 ~ ETA1.ETA1.ETA2"), 0.12, tolerance = tol)
  expect_equal(get_est("ETA3 ~ ETA2.ETA2.ETA1"), -0.10, tolerance = tol)
})

# ==============================================================================
# Kettenring's criteria
# ==============================================================================
model_kettenring <- "
IMAG <~ imag1 + imag2 + imag3 + imag4
EXPE <~ expe1 + expe2
QUAL <~ qual1 + qual2 + qual3
IMAG ~~ EXPE
IMAG ~~ QUAL
EXPE ~~ QUAL
"
approaches_kettenring <- c("SUMCORR", "MAXVAR", "SSQCORR", "MINVAR", "GENVAR")
res_kettenring <- lapply(approaches_kettenring, function(a) {
  set.seed(1)
  csem(satisfaction, model_kettenring, .approach_weights = a)
})
names(res_kettenring) <- approaches_kettenring

test_that("GENVAR and SSQCORR optimize their criterion", {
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
  for(a in approaches_kettenring) {
    loading_sums <- rowSums(res_kettenring[[a]]$Estimates$Loading_estimates)
    if(a == "SUMCORR") {
      expect_gt(sum(loading_sums), 0)
    } else {
      expect_true(all(loading_sums > 0), label = a)
    }
  }
})

test_that("csem() ignores unused levels of a factor given to .id", {
  dat <- as.data.frame(threecommonfactors)
  dat$group <- factor(rep(c("a", "b"), 250), levels = c("a", "b", "c"))
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  res <- csem(dat, model, .id = "group")
  ref <- csem(droplevels(dat), model, .id = "group")

  expect_named(res, c("a", "b"))
  expect_equal(res$a$Estimates$Path_estimates, ref$a$Estimates$Path_estimates)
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
>>>>>>> 289d9363e3bede5a27eaedaa64e796d695a92786
