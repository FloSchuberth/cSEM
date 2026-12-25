# Goodness of Fit (GoF)

Calculate the Goodness of Fit (GoF) proposed by Tenenhaus et al. (2004)
. Note that, contrary to what the name suggests, the GoF is **not** a
measure of model fit in the sense of SEM. See e.g. Henseler and Sarstedt
(2013) for a discussion.

## Usage

``` r
calculateGoF(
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

The GoF is computed as in Eq. (2.21) of Vinzi et al. (2010) , i.e., as
the square root of the product of the mean squared loading of all
indicators of constructs with more than one indicator and the mean R
squared of the endogenous constructs. If constructs modeled as common
factors are disattenuated (e.g., PLSc), the disattenuated loadings and R
squared values are used. Use `.disattenuate = FALSE` in
[`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) to
compute the GoF from the PLS proxies as originally defined.

The GoF is inherently tied to the common factor model. It is therefore
unclear how to meaningfully interpret the GoF in the context of a model
that contains constructs modeled as composites.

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
