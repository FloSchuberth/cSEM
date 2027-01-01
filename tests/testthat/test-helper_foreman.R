# Tests for R/helper_foreman.R: calculateCorrectionFactors(),
# calculateThresholds() and calculateReliabilities()

# ==============================================================================
# calculateCorrectionFactors()
# ==============================================================================
test_that("the mean_geometric correction factor does not overflow for large blocks", {
  # Tau-equivalent blocks: with K = 20 indicators, the product of the
  # K(K-1) = 380 ratios S_ij / (w_i w_j) (about 101 each) overflows to Inf.
  K   <- 20
  lam <- 0.7
  L   <- kronecker(diag(2), matrix(lam, 1, K))
  Phi <- matrix(c(1, 0.5, 0.5, 1), 2)
  Sig <- t(L) %*% Phi %*% L
  diag(Sig) <- 1
  ind <- c(paste0("x", 1:K), paste0("y", 1:K))
  X   <- MASS::mvrnorm(500, rep(0, 2 * K), Sig, empirical = TRUE)
  colnames(X) <- ind
  model <- paste0("B ~ A\nA =~ ", paste0("x", 1:K, collapse = " + "),
                  "\nB =~ ", paste0("y", 1:K, collapse = " + "))
  
  res <- csem(X, model, .PLS_approach_cf = "mean_geometric")
  load <- res$Estimates$Loading_estimates
  expect_equal(unname(load["A", paste0("x", 1:K)]), rep(lam, K), tolerance = 1e-4)
  expect_equal(unname(load["B", paste0("y", 1:K)]), rep(lam, K), tolerance = 1e-4)
  expect_equal(unname(res$Estimates$Path_estimates["B", "A"]), 0.5,
               tolerance = 1e-4)
})

# ==============================================================================
# calculateThresholds()
# ==============================================================================
test_that("calculateThresholds() keeps empty categories", {
  x <- factor(c(2, 2, 4, 4), levels = 1:4, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), c(-Inf, 0, 0))
  
  x <- factor(c(1, 1, 2, 2), levels = 1:3, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), c(0, Inf))
  
  x <- factor(c(1, NA, 2, 2), levels = 1:2, ordered = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), qnorm(1/3))
})

test_that("calculateThresholds() equals the thresholds of polychor()", {
  set.seed(1)
  x <- factor(sample(1:4, 200, replace = TRUE), levels = 1:4, ordered = TRUE)
  y <- factor(sample(1:3, 200, replace = TRUE), levels = 1:3, ordered = TRUE)
  rho <- cSEM:::polychor(x, y, thresholds = TRUE)
  expect_equal(cSEM:::calculateThresholds(x), attr(rho, "thr.x"))
  expect_equal(cSEM:::calculateThresholds(y), attr(rho, "thr.y"))
})

# ==============================================================================
# calculateReliabilities(): Croon's approach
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

test_that("all .PLS_approach_cf options recover population loadings", {
  lamA <- c(0.6, 0.7, 0.8, 0.9)
  lamB <- c(0.9, 0.8, 0.7)
  L    <- rbind(c(lamA, rep(0, 3)), c(rep(0, 4), lamB))
  Phi  <- matrix(c(1, 0.4, 0.4, 1), 2)
  Sig  <- t(L) %*% Phi %*% L
  diag(Sig) <- 1
  ind  <- c(paste0("x", 1:4), paste0("y", 1:3))
  X    <- MASS::mvrnorm(300, rep(0, 7), Sig, empirical = TRUE)
  colnames(X) <- ind
  model <- "B ~ A\nA =~ x1 + x2 + x3 + x4\nB =~ y1 + y2 + y3"
  
  for(cf in c("dist_squared_euclid", "dist_euclid_weighted", "fisher_transformed",
              "mean_geometric", "mean_arithmetic", "mean_harmonic", "geo_of_harmonic")) {
    res  <- csem(X, model, .PLS_approach_cf = cf)
    load <- res$Estimates$Loading_estimates
    expect_equal(unname(load["A", paste0("x", 1:4)]), lamA, tolerance = 1e-6, label = cf)
    expect_equal(unname(load["B", paste0("y", 1:3)]), lamB, tolerance = 1e-6, label = cf)
    expect_equal(unname(res$Estimates$Path_estimates["B", "A"]), 0.4,
                 tolerance = 1e-6, label = cf)
  }
})


