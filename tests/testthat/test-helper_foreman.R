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
