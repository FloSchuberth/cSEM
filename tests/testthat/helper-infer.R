## Reference BCa interval, computed independently of BcaCIResample(): the
## acceleration comes from leave-one-out estimates computed by csem() directly
## (Efron 1987, Eq. 6.6), the bias correction from the bootstrap estimates.
##
## .boot:  list with elements `Resampled` (R x K) and `Original` (K), as stored
##         in `Estimates_resample$Estimates1$<quantity>`
## .jack:  (n x K) matrix of leave-one-out estimates
## .probs: probabilities of the interval bounds
bcaReference <- function(.boot, .jack, .probs = c(0.025, 0.975)) {
  .jack <- .jack[, names(.boot$Original), drop = FALSE]
  sapply(seq_along(.boot$Original), function(j) {
    u  <- mean(.jack[, j]) - .jack[, j]
    a  <- sum(u^3) / (6 * sum(u^2)^1.5)
    z0 <- qnorm(mean(.boot$Resampled[, j] <= .boot$Original[j]))
    zz <- z0 + qnorm(.probs)
    quantile(.boot$Resampled[, j], pnorm(z0 + zz / (1 - a * zz)), names = FALSE)
  })
}

## Leave-one-out estimates of the path coefficients, computed with csem()
jackPaths <- function(.data, .model) {
  do.call(rbind, lapply(seq_len(nrow(.data)), function(i) {
    cSEM:::selectAndVectorize(csem(.data[-i, ], .model))$Path_estimates
  }))
}