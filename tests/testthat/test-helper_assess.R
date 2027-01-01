# Tests for R/helper_assess.R
#
# HTMT helpers:
#
#   calculateHTMT()
#     -> calculateHTMTcore()            (HTMT/HTMT2 + analytic gradients)
#        -> calculateGeometricMean()    (HTMT2: geometric means on the log scale)
#     -> calculateHTMTasymptoticSE()    (delta-method SE, HTMT only)
#        -> calculateCorVCV()           (Steiger & Hakstian 1982 acov of correlations)
#
# Sections
#   0. Fixtures and independent reference implementations
#   1. HTMT2 point estimate
#      1a. calculateGeometricMean() (unit)
#      1b. no underflow for large indicator blocks (integration)
#   2. Delta-method (asymptotic) confidence interval of the HTMT
#      2a. algebra of the building blocks (numerical gradients, normal-theory
#          closed form for the correlation acov)
#      2b. deterministic end-to-end invariances (CI assembly, affine
#          transformations, indicator ordering, submodel consistency)
#      2c. guards of the asymptotic path
#      2d. statistical validity (Monte-Carlo coverage, skipped on CRAN)
#   3. calculateAVE()
#   4. calculateCN() and calculateDf()
#   5. calculatef2()
#   6. calculateGoF() and calculateRelativeGoF()
#   7. calculateGFI()
#
# Fixtures named res_single_* and res_multi_* come from setup-main.R.

# ==============================================================================
# 0. Fixtures and independent reference implementations
# ==============================================================================

model_3cf <- "
eta1 =~ y11 + y12 + y13
eta2 =~ y21 + y22 + y23
eta3 =~ y31 + y32 + y33
eta2 ~ eta1
eta3 ~ eta1 + eta2
"

dat_3cf <- cSEM::threecommonfactors

res_3cf <- csem(.data = dat_3cf, .model = model_3cf)

blocks_3cf <- list(
  eta1 = c("y11", "y12", "y13"),
  eta2 = c("y21", "y22", "y23"),
  eta3 = c("y31", "y32", "y33")
)
pairs_3cf <- utils::combn(names(blocks_3cf), 2, simplify = FALSE)

# HTMT of one construct pair from a full indicator correlation matrix
# (arithmetic-mean version of Henseler et al. 2015).
htmt_ref <- function(S, A, B) {
  SA <- S[A, A]
  SB <- S[B, B]
  mean(S[A, B]) / sqrt(mean(SA[lower.tri(SA)]) * mean(SB[lower.tri(SB)]))
}

# HTMT2 of one construct pair (geometric-mean version of Roemer et al. 2021).
# Log-scale geometric mean, valid for all-positive correlations only.
htmt2_ref <- function(S, A, B) {
  gm <- function(x) exp(mean(log(x)))
  SA <- S[A, A]
  SB <- S[B, B]
  gm(S[A, B]) / sqrt(gm(SA[lower.tri(SA)]) * gm(SB[lower.tri(SB)]))
}

# Geometric mean as the nth root of the product (the implementation before
# #670). Exact for short vectors, where prod() cannot underflow.
nth_root_ref <- function(x) {
  p <- prod(x)
  n <- length(x)
  if (p < 0 && n %% 2 == 1) -abs(p)^(1/n) else p^(1/n)
}

# ==============================================================================
# 1. HTMT2 point estimate
# ==============================================================================

## 1a. calculateGeometricMean() ------------------------------------------------

test_that("calculateGeometricMean matches the nth root of the product", {
  for (x in list(c(.3, .5, .7), c(-.3, -.5, -.7), c(-.3, .5, .7, .2),
                 c(-.3, -.5), c(0, .5))) {
    expect_equal(cSEM:::calculateGeometricMean(x), nth_root_ref(x))
  }
  # negative product of even length: no real root
  expect_true(is.nan(cSEM:::calculateGeometricMean(c(-.3, .5))))
})

## 1b. Large indicator blocks --------------------------------------------------

test_that("HTMT2 does not underflow for large indicator blocks", {
  # 30 indicators per block: the product of the 900 heterotrait correlations
  # (about 0.245 each) underflows to 0 in double precision.
  withr::local_seed(1)
  n <- 1000
  f <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, 0.5, 0.5, 1), 2))
  X <- cbind(f[, rep(1, 30)], f[, rep(2, 30)]) * 0.7 +
    matrix(rnorm(n * 60, sd = sqrt(1 - 0.7^2)), n)
  colnames(X) <- c(paste0("x", 1:30), paste0("y", 1:30))
  model <- paste0("B ~ A\nA =~ ", paste0("x", 1:30, collapse = " + "),
                  "\nB =~ ", paste0("y", 1:30, collapse = " + "))
  res <- csem(X, model)
  
  expected <- htmt2_ref(cor(X), paste0("y", 1:30), paste0("x", 1:30))
  
  out <- calculateHTMT(res, .type_htmt = "htmt2")
  expect_equal(out$htmts["B", "A"], expected)
})

# ==============================================================================
# 2. Delta-method (asymptotic) confidence interval of the HTMT
# ==============================================================================

ht_asy <- calculateHTMT(res_3cf,
                        .type_htmt  = "htmt",
                        .absolute   = FALSE,
                        .alpha      = 0.05,
                        .inference  = "asymptotic")

## 2a. Building blocks ---------------------------------------------------------

test_that("analytic HTMT gradients equal numerical gradients", {
  core <- cSEM:::calculateHTMTcore(res_3cf,
                                   .type_htmt           = "htmt",
                                   .absolute            = FALSE,
                                   .gradient            = TRUE,
                                   .only_common_factors = TRUE)
  grads <- attr(core, "gradients")
  expect_named(grads, c("eta1__eta2", "eta1__eta3", "eta2__eta3"))
  
  S    <- res_3cf$Estimates$Indicator_VCV
  ind  <- rownames(S)
  lt   <- lower.tri(S)
  rows <- ind[row(S)[lt]]
  cols <- ind[col(S)[lt]]
  h    <- 1e-6
  
  for (p in seq_along(pairs_3cf)) {
    A <- blocks_3cf[[pairs_3cf[[p]][1]]]
    B <- blocks_3cf[[pairs_3cf[[p]][2]]]
    g_num <- vapply(seq_along(rows), function(k) {
      Sp <- S; Sm <- S
      Sp[rows[k], cols[k]] <- Sp[cols[k], rows[k]] <- S[rows[k], cols[k]] + h
      Sm[rows[k], cols[k]] <- Sm[cols[k], rows[k]] <- S[rows[k], cols[k]] - h
      (htmt_ref(Sp, A, B) - htmt_ref(Sm, A, B)) / (2 * h)
    }, numeric(1))
    expect_equal(unname(grads[[p]]), g_num, tolerance = 1e-6)
  }
})

test_that("calculateCorVCV matches the normal-theory acov of correlations", {
  # Under multivariate normality the Steiger-Hakstian (1982) distribution-free
  # estimator must converge to the Pearson-Filon normal-theory covariance
  # (Steiger 1980, Eq. 2). Anchors the estimator to the literature rather than
  # to a re-implementation of itself.
  nt_cov <- function(R, j, k, h, m) {
    0.5 * R[j, k] * R[h, m] * (R[j, h]^2 + R[j, m]^2 + R[k, h]^2 + R[k, m]^2) +
      R[j, h] * R[k, m] + R[j, m] * R[k, h] -
      R[j, k] * (R[j, h] * R[j, m] + R[k, h] * R[k, m]) -
      R[h, m] * (R[j, h] * R[k, h] + R[j, m] * R[k, m])
  }
  Rpop <- matrix(c(1, .5, .3,
                   .5, 1, .4,
                   .3, .4, 1), 3, 3)
  withr::local_seed(123)
  n <- 100000
  X <- MASS::mvrnorm(n, mu = rep(0, 3), Sigma = Rpop, empirical = TRUE)
  
  # calculateCorVCV() assumes standardized input (csem standardizes internally)
  Sig_hat <- cSEM:::calculateCorVCV(scale(X)) * n
  
  # correlations in the pipeline's ordering: (1,2), (1,3), (2,3)
  idx    <- which(lower.tri(diag(3)), arr.ind = TRUE)
  Sig_nt <- outer(1:3, 1:3, Vectorize(function(a, b)
    nt_cov(Rpop, idx[a, 1], idx[a, 2], idx[b, 1], idx[b, 2])))
  
  expect_true(max(abs(Sig_hat - Sig_nt)) < 0.01)
  
  # basic properties on real (standardized) model data
  Sig <- cSEM:::calculateCorVCV(res_3cf$Information$Data)
  expect_true(isSymmetric(Sig))
  expect_true(min(eigen(Sig, symmetric = TRUE, only.values = TRUE)$values) >
                -1e-12)
})

## 2b. Deterministic invariances -----------------------------------------------

test_that("CI equals estimate +/- z * sqrt(t(g) Sigma g) and layout is correct", {
  S   <- res_3cf$Estimates$Indicator_VCV
  Sig <- cSEM:::calculateCorVCV(res_3cf$Information$Data)
  core <- cSEM:::calculateHTMTcore(res_3cf,
                                   .type_htmt           = "htmt",
                                   .absolute            = FALSE,
                                   .gradient            = TRUE,
                                   .only_common_factors = TRUE)
  grads <- attr(core, "gradients")
  
  est <- vapply(pairs_3cf, function(p)
    htmt_ref(S, blocks_3cf[[p[1]]], blocks_3cf[[p[2]]]), numeric(1))
  se  <- unname(vapply(grads, function(g) sqrt(drop(t(g) %*% Sig %*% g)),
                       numeric(1)))
  z   <- qnorm(1 - 0.05)
  
  # quantiles is 2 x 9 (column-major over the 3x3 HTMT matrix); the pairs
  # (eta1,eta2), (eta1,eta3), (eta2,eta3) sit in cells (2,1), (3,1), (3,2),
  # i.e. columns 2, 3 and 6
  qcols <- c(2, 3, 6)
  expect_equal(rownames(ht_asy$quantiles), c("90%L", "90%U"))
  expect_equal(unname(ht_asy$quantiles[1, qcols]), est - z * se,
               tolerance = 1e-10)
  expect_equal(unname(ht_asy$quantiles[2, qcols]), est + z * se,
               tolerance = 1e-10)
  
  # point estimates in the lower triangle, upper CI bound (HTMT > 0 here) in
  # the upper triangle, unit diagonal
  expect_equal(unname(ht_asy$htmts[lower.tri(ht_asy$htmts)]), est,
               tolerance = 1e-10)
  expect_equal(unname(t(ht_asy$htmts)[lower.tri(ht_asy$htmts)]), est + z * se,
               tolerance = 1e-10)
  expect_equal(unname(diag(ht_asy$htmts)), rep(1, 3))
  expect_null(ht_asy$nr_admissibles)
  expect_null(attr(ht_asy$htmts, "gradients"))  # consumed, not leaked
})

test_that("the CI is invariant to affine transformations of the indicators", {
  res_t <- csem(.data = dat_3cf * 3 + 5, .model = model_3cf)
  ht_t  <- calculateHTMT(res_t,
                         .type_htmt  = "htmt",
                         .absolute   = FALSE,
                         .alpha      = 0.05,
                         .inference  = "asymptotic")
  expect_equal(ht_t$quantiles, ht_asy$quantiles, tolerance = 1e-10)
})

test_that("the CI is invariant to indicator and block ordering", {
  # Reordering blocks/indicators permutes the correlation vector, so any
  # misalignment between the gradient ordering and the ordering of the
  # correlation acov matrix would change t(g) Sigma g.
  perm_cols  <- c("y31", "y32", "y33", "y11", "y12", "y13", "y21", "y22", "y23")
  model_perm <- "
  eta3 =~ y31 + y32 + y33
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  eta2 ~ eta1
  eta3 ~ eta1 + eta2
  "
  res_p <- csem(.data = dat_3cf[, perm_cols], .model = model_perm)
  ht_p  <- calculateHTMT(res_p,
                         .type_htmt  = "htmt",
                         .absolute   = FALSE,
                         .alpha      = 0.05,
                         .inference  = "asymptotic")
  cn <- colnames(ht_asy$htmts)
  for (p in pairs_3cf) {
    cell   <- which(rownames(ht_asy$htmts) == p[2]) +
      (which(cn == p[1]) - 1) * nrow(ht_asy$htmts)
    cell_p <- which(rownames(ht_p$htmts) == p[2]) +
      (which(colnames(ht_p$htmts) == p[1]) - 1) * nrow(ht_p$htmts)
    expect_equal(unname(ht_p$quantiles[, cell_p]),
                 unname(ht_asy$quantiles[, cell]), tolerance = 1e-10)
  }
})

test_that("the CI of a pair is unaffected by indicators outside the pair", {
  # The gradient is zero for correlations not involving the pair's blocks, so
  # the delta-method variance must reduce exactly to the two-construct submodel.
  model_12 <- "
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  eta2 ~ eta1
  "
  res_12 <- csem(.data = dat_3cf, .model = model_12)
  ht_12  <- calculateHTMT(res_12,
                          .type_htmt  = "htmt",
                          .absolute   = FALSE,
                          .alpha      = 0.05,
                          .inference  = "asymptotic")
  expect_equal(unname(ht_12$quantiles[, 2]), unname(ht_asy$quantiles[, 2]),
               tolerance = 1e-10)
})

## 2c. Guards ------------------------------------------------------------------

test_that("guards of the asymptotic path fire", {
  # asymptotic CIs are not available for the HTMT2
  expect_warning(
    calculateHTMT(res_3cf, .type_htmt = "htmt2", .absolute = FALSE,
                  .inference = "asymptotic"),
    "not available for the HTMT2"
  )
  # a supplied .ci is ignored with a warning
  expect_warning(
    calculateHTMT(res_3cf, .type_htmt = "htmt", .absolute = FALSE,
                  .ci = "CI_percentile",
                  .inference = "asymptotic"),
    "ignored"
  )
  # .absolute = TRUE triggers the recommendation warning
  expect_warning(
    calculateHTMT(res_3cf, .type_htmt = "htmt", .absolute = TRUE,
                  .inference = "asymptotic"),
    "absolute"
  )
  # only a single .alpha is accepted
  expect_error(
    calculateHTMT(res_3cf, .type_htmt = "htmt", .absolute = FALSE,
                  .alpha = c(0.05, 0.10),
                  .inference = "asymptotic"),
    "single numeric probability"
  )
})

## 2d. Monte-Carlo coverage ----------------------------------------------------

test_that("the delta-method CI attains nominal coverage (Monte Carlo)", {
  skip_on_cran()
  
  # Tau-equivalent two-factor population (all loadings 0.7, factor correlation
  # 0.5): the population HTMT equals the factor correlation, so the true value
  # is known exactly. 400 replications, nominal two-sided level 90%; the
  # acceptance band is the nominal level +/- ~3 binomial standard errors.
  lam <- 0.7
  rho <- 0.5
  L   <- rbind(c(lam, lam, lam, 0, 0, 0),
               c(0, 0, 0, lam, lam, lam))
  Phi <- matrix(c(1, rho, rho, 1), 2, 2)
  Sig_pop <- t(L) %*% Phi %*% L
  diag(Sig_pop) <- 1
  ch <- chol(Sig_pop)
  
  model_2cf <- "
  eta1 =~ y1 + y2 + y3
  eta2 =~ y4 + y5 + y6
  eta2 ~ eta1
  "
  
  withr::local_seed(2026, .rng_kind = "Mersenne-Twister",
                    .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
  R_mc <- 400
  n_mc <- 300
  cover <- logical(R_mc)
  ests  <- ses <- numeric(R_mc)
  for (b in seq_len(R_mc)) {
    d <- matrix(rnorm(n_mc * 6), n_mc, 6) %*% ch
    colnames(d) <- paste0("y", 1:6)
    r  <- csem(as.data.frame(d), model_2cf)
    ht <- calculateHTMT(r, .type_htmt = "htmt", .absolute = FALSE,
                        .alpha = 0.05, .inference = "asymptotic")
    lo <- ht$quantiles[1, 2]
    hi <- ht$quantiles[2, 2]
    ests[b]  <- ht$htmts[2, 1]
    ses[b]   <- (hi - lo) / (2 * qnorm(0.95))
    cover[b] <- (lo <= rho) && (rho <= hi)
  }
  
  # coverage close to the nominal 90%
  expect_true(mean(cover) > 0.85 && mean(cover) < 0.95)
  # the HTMT estimates center on the true value
  expect_equal(mean(ests), rho, tolerance = 0.02)
  # the delta-method SE tracks the Monte-Carlo sd of the estimates
  expect_equal(mean(ses), sd(ests), tolerance = 0.1)
})

# ==============================================================================
# 3. calculateAVE()
# ==============================================================================

test_that("calculateAVE() returns the correct output", {
  expect_length(calculateAVE(res_single_linear), 2)
  expect_named(calculateAVE(res_single_linear), c("eta1", "eta3"))
  expect_length(calculateAVE(res_single_nonlinear), 2)
  expect_named(calculateAVE(res_single_nonlinear), c("eta1", "eta3"))
  expect_length(calculateAVE(res_single_2ndorder), 3)
  expect_named(calculateAVE(res_single_2ndorder), c("eta1", "eta2", "c4"))
  
  expect_equal(class(calculateAVE(res_multi_linear)), "list")
  expect_equal(class(calculateAVE(res_multi_nonlinear)), "list")
  expect_equal(class(calculateAVE(res_multi_2ndorder)), "list")
})

# ==============================================================================
# 4. calculateCN() and calculateDf()
# ==============================================================================

test_that("calculateDf() returns the correct output", {
  expect_identical(calculateDf(res_single_linear), 22)
  expect_warning(calculateDf(res_single_nonlinear))
  expect_identical(calculateDf(res_single_2ndorder), 132)
  expect_warning(calculateDf(res_single_nonlinear_2ndorder))
  
  expect_identical(unlist(calculateDf(res_multi_linear)),
                   c("group1" = 22, "group2" = 22, "group3" = 22))
  # one warning per group
  w <- capture_warnings(calculateDf(res_multi_nonlinear))
  expect_length(w, 3)
  expect_match(w, "experimental", fixed = TRUE)
  expect_identical(unlist(calculateDf(res_multi_2ndorder)),
                   c("group1" = 132, "group2" = 132))
})

test_that("calculateCN() and calculateDf() pass their arguments to each group", {
  expect_equal(calculateCN(res_multi_linear, .alpha = 0.01),
               lapply(res_multi_linear, calculateCN, .alpha = 0.01))
  # 9 indicators: 9 * 8 / 2 correlations
  expect_equal(unlist(calculateDf(res_multi_linear, .null_model = TRUE)),
               c("group1" = 36, "group2" = 36, "group3" = 36))
})

test_that("calculateDf() passes .null_model to each group of a second-order model", {
  expect_equal(calculateDf(res_multi_2ndorder, .null_model = TRUE),
               lapply(res_multi_2ndorder, calculateDf, .null_model = TRUE))
})

test_that("calculateDf() counts each error correlation once in 2nd-order models", {
  model <- "
  SAT ~ QUAL + c4
  QUAL =~ qual1 + qual2 + qual3
  SAT  =~ sat1 + sat2 + sat3
  c1 =~ imag1 + imag2 + imag3
  c2 =~ expe1 + expe2 + expe3
  c3 =~ loy1 + loy2 + loy3
  c4 =~ c1 + c2 + c3
  "
  # 105 correlations, 15 + 3 loadings, 2 paths, 1 correlation of QUAL and c4
  expect_equal(calculateDf(csem(satisfaction, model)), 84)
  model <- paste(model, "imag1 ~~ imag2")
  expect_equal(calculateDf(csem(satisfaction, model)), 83)
  model <- paste(model, "\n  expe1 ~~ expe2")
  expect_equal(calculateDf(csem(satisfaction, model)), 82)
})

test_that("calculateDf() counts 2nd-stage error correlations per block", {
  model <- "
  c1 =~ imag1 + imag2 + imag3
  c2 =~ expe1 + expe2 + expe3
  c3 =~ qual1 + qual2 + qual3
  c5 =~ val1 + val2 + val3
  c6 =~ sat1 + sat2 + sat3
  c7 =~ loy1 + loy2 + loy3
  c4 =~ c1 + c2 + c3
  c8 =~ c5 + c6 + c7
  c8 ~ c4
  "
  # 153 correlations, 18 + 6 loadings, 1 path; lavaan::sem() gives 128 and 127
  expect_equal(calculateDf(csem(satisfaction, model)), 128)
  model <- paste(model, "c1 ~~ c2")
  expect_equal(calculateDf(csem(satisfaction, model)), 127)
})

test_that("fit measures of the mixed approach leave out the repeated indicators", {
  res   <- res_single_2ndorder_mixed
  Sigma <- fit(res)
  S     <- cor(satisfaction[, colnames(Sigma)])
  S_inv <- S %*% solve(Sigma)
  res_2stage <- csem(satisfaction, model_2ndorder_mixed, .approach_2ndorder = "2stage")
  
  # 14 indicators: 91 correlations - 33 free parameters
  expect_equal(calculateDf(res), 58)
  expect_equal(calculateDf(res), calculateDf(res_2stage))
  expect_equal(calculateDf(res, .null_model = TRUE), 91)
  expect_equal(calculateDL(res), 0.5 * sum((S - Sigma)^2))
  expect_equal(calculateDML(res), sum(diag(S_inv)) - log(det(S_inv)) - nrow(S))
  expect_equal(calculateSRMR(res),
               sqrt(mean((S - Sigma)[lower.tri(S, diag = TRUE)]^2)))
})

# ==============================================================================
# 5. calculatef2()
# ==============================================================================

test_that("calculatef2() returns the correct output", {
  expect_true(inherits(calculatef2(res_single_linear), "matrix"))
  expect_true(inherits(calculatef2(res_single_nonlinear), "matrix"))
  expect_true(inherits(calculatef2(res_single_2ndorder), "matrix"))
  expect_true(inherits(calculatef2(res_single_nonlinear_2ndorder), "matrix"))
  
  expect_equal(class(calculatef2(res_multi_linear)), "list")
  expect_equal(class(calculatef2(res_multi_nonlinear)), "list")
  expect_equal(class(calculatef2(res_multi_2ndorder)), "list")
})

# ==============================================================================
# 6. calculateGoF() and calculateRelativeGoF()
# ==============================================================================

test_that("calculateRelativeGoF() returns the value of Henseler & Sarstedt (2013)", {
  # Correlation matrix of Table 2
  l <- c(0.6, 0.7, 0.8)
  S <- kronecker(matrix(c(1, 0.6, 0.36, 0.6, 1, 0.6, 0.36, 0.6, 1), 3), tcrossprod(l))
  diag(S) <- 1
  dimnames(S) <- rep(list(paste0("x", 1:9)), 2)
  X <- MASS::mvrnorm(100, rep(0, 9), S, empirical = TRUE)
  model <- "
  e2 ~ e1
  e3 ~ e1 + e2
  e1 =~ x1 + x2 + x3
  e2 =~ x4 + x5 + x6
  e3 =~ x7 + x8 + x9
  "
  res <- csem(X, model, .disattenuate = FALSE)
  # Table 1, Model 1
  expect_equal(round(calculateGoF(res), 3), 0.371)
  expect_equal(round(calculateRelativeGoF(res), 3), 0.987)
})

test_that("calculateRelativeGoF() returns a real number for one predictor indicator", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1
  EXPE =~ expe1 + expe2 + expe3 + expe4 + expe5
  "
  res <- csem(satisfaction, model, .disattenuate = FALSE)
  expect_type(calculateRelativeGoF(res), "double")
})

test_that("calculateRelativeGoF() relates each block to its largest eigenvalue", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3 + expe4
  "
  res <- csem(satisfaction, model, .approach_weights = "PCA",
              .disattenuate = FALSE)
  # PCA weights maximize the sum of squared loadings of each block, so the
  # outer model term is 1
  X <- res$Information$Data
  r <- cancor(X[, paste0("expe", 1:4)], X[, paste0("imag", 1:3)])$cor[1]
  expect_equal(calculateRelativeGoF(res),
               sqrt(unname(res$Estimates$R2) / r^2))
})

test_that("calculateRelativeGoF() warns only for disattenuated common factors", {
  model_cf <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3 + expe4
  "
  model_co <- "
  EXPE ~ IMAG
  IMAG <~ imag1 + imag2 + imag3
  EXPE <~ expe1 + expe2 + expe3 + expe4
  "
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_cf)),
                 "disattenuated")
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_cf,
                                           .disattenuate = FALSE)),
                 regexp = NA)
  expect_warning(calculateRelativeGoF(csem(satisfaction, model_co)),
                 regexp = NA)
})

# ==============================================================================
# 7. calculateGFI()
# ==============================================================================

test_that("calculateGFI() returns the correct output", {
  expect_length(calculateGFI(res_single_linear), 1)
  expect_length(calculateGFI(res_single_linear, .type = "ULS"), 1)
  expect_error(calculateGFI(res_single_nonlinear))
  expect_error(calculateGFI(res_single_nonlinear, .type = "ULS"))
  expect_length(calculateGFI(res_single_2ndorder), 1)
  expect_length(calculateGFI(res_single_2ndorder, .type = "ULS"), 1)
})

test_that("calculateGFI() uses tr(A^2) for ML and GLS", {
  model <- "
  EXPE ~ IMAG
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  "
  res <- csem(satisfaction, model)
  S <- res$Estimates$Indicator_VCV
  Sigma <- fit(res)
  
  # GFI with the symmetric matrices W^-1/2 X W^-1/2, see the vignette "Using assess"
  gfi <- function(W) {
    e <- eigen(W, symmetric = TRUE)
    root <- e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)
    1 - sum((root %*% (S - Sigma) %*% root)^2) / sum((root %*% S %*% root)^2)
  }
  expect_equal(calculateGFI(res), gfi(Sigma))
  expect_equal(calculateGFI(res, .type_gfi = "GLS"), gfi(S))
  expect_equal(calculateGFI(res, .type_gfi = "ULS"), gfi(diag(nrow(S))))
})

test_that("calculateGFI() and calculateNFI() respect .saturated", {
  model <- "
  EXPE ~ IMAG
  QUAL ~ EXPE
  IMAG =~ imag1 + imag2 + imag3
  EXPE =~ expe1 + expe2 + expe3
  QUAL =~ qual1 + qual2 + qual3
  "
  res <- csem(satisfaction, model)
  S   <- res$Estimates$Indicator_VCV
  Sig <- fit(res, .saturated = TRUE)
  A   <- solve(Sig) %*% S - diag(nrow(S))
  B   <- solve(Sig) %*% S
  gfi_sat <- 1 - sum(diag(A %*% A)) / sum(diag(B %*% B))
  
  expect_equal(calculateGFI(res, .saturated = TRUE), gfi_sat)
  expect_false(isTRUE(all.equal(calculateGFI(res, .saturated = TRUE),
                                calculateGFI(res, .saturated = FALSE))))
  expect_false(isTRUE(all.equal(calculateNFI(res, .saturated = TRUE),
                                calculateNFI(res, .saturated = FALSE))))
})
