# Internal: Calculate the thresholds of an ordinal indicator

Computes the thresholds of the continuous variable assumed to underlie
an ordinal indicator from its marginal category frequencies, i.e.,
\\\tau_k = \Phi^{-1}(P(X \le k))\\ for \\k = 1, \dots, K - 1\\, where
\\K\\ is the number of levels of the indicator. This is the estimator
used inside
[`polychor()`](https://floschuberth.github.io/cSEM/reference/polychor.md)
and
[`polyserial()`](https://floschuberth.github.io/cSEM/reference/polyserial.md),
but all levels are kept, including levels without observations. An empty
level \\k\\ gives \\\tau_k = \tau\_{k-1}\\, with \\\tau_0 = -\infty\\
and \\\tau_K = \infty\\.

## Usage

``` r
calculateThresholds(.x)
```

## Arguments

- .x:

  An ordinal indicator, usually an (ordered) factor. Missing values are
  ignored.

## Value

A numeric vector of length \\K - 1\\.
