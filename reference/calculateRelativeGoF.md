# Relative Goodness of Fit (relative GoF)

Calculate the relative Goodness of Fit (GoF) proposed by Tenenhaus et
al. (2004) , see also Vinzi et al. (2010) . Note that, contrary to what
the name suggests, the relative GoF is **not** a measure of model fit in
the sense of SEM. See e.g. Henseler and Sarstedt (2013) for a
discussion.

## Usage

``` r
calculateRelativeGoF(
 .object              = NULL
)
```

## Arguments

- .object:

  An R object of class
  [cSEMResults](https://floschuberth.github.io/cSEM/reference/csem_results.md)
  resulting from a call to
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md).

## Value

A single numeric value.

## Details

The relative GoF is computed as \$\$GoF\_{rel} = \sqrt{T_1 \times
T_2}\$\$ with \$\$T_1 =
\frac{1}{Q}\sum\_{q=1}^{Q}\frac{\sum\_{p=1}^{P_q}\lambda\_{pq}^2}{\gamma_q}\$\$
\$\$T_2 = \frac{1}{J}\sum\_{j=1}^{J}\frac{R^2_j}{\rho^2_j}\$\$ where
\\Q\\ is the number of constructs with more than one indicator, \\P_q\\
the number of indicators of construct \\q\\, \\\lambda\_{pq}\\ the
loading of the \\p\\th indicator of construct \\q\\, \\\gamma_q\\ the
largest eigenvalue of the indicator correlation matrix of construct
\\q\\, \\J\\ the number of endogenous constructs, \\R^2_j\\ the R
squared of the \\j\\th endogenous construct, and \\\rho_j\\ the first
canonical correlation between the indicators of the \\j\\th endogenous
construct and the indicators of all constructs explaining it. Constructs
with a single indicator are excluded from \\T_1\\.

\\T_1\\ follows Eq. (3) in Tenenhaus et al. (2004) . Eq. (2.22) in Vinzi
et al. (2010) divides by the total number of indicators instead of the
number of constructs. As printed, this bounds the relative GoF by
\\1/\sqrt{2}\\, which contradicts the upper bound of 1 stated there.

The relative GoF is defined for PLS without correction for attenuation.
If constructs modeled as common factors are disattenuated (e.g., PLSc,
the default for such constructs), \\R^2_j\\ can exceed \\\rho^2_j\\ and
the relative GoF can exceed 1. A warning is given in this case. Use
`.disattenuate = FALSE` in
[`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) to
obtain the index as originally defined.

## References

Henseler J, Sarstedt M (2013). “Goodness-of-fit Indices for Partial
Least Squares Path Modeling.” *Computational Statistics*, **28**(2),
565–580.
[doi:10.1007/s00180-012-0317-1](https://doi.org/10.1007/s00180-012-0317-1)
.  
  
Tenenhaus M, Amanto S, Vinzi VE (2004). “A Global Goodness-of-Fit Index
for PLS Structural Equation Modelling.” In *Proceedings of the XLII SIS
Scientific Meeting*, 739–742.  
  
Vinzi VE, Trinchera L, Amato S (2010). “PLS path modeling: From
foundations to recent developments and open issues for model assessment
and improvement.” In Vinzi VE, Wang H (eds.), *Handbook of Partial Least
Squares*, 47–82. Springer.

## See also

[`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md),
[cSEMResults](https://floschuberth.github.io/cSEM/reference/csem_results.md)
