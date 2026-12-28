
<!-- README.md is generated from README.Rmd. Please edit that file -->

# cSEM: Composite-based SEM <img src='man/figures/cSEMsticker.svg' align="right" height="200" /></a>

[![CRAN
status](https://www.r-pkg.org/badges/version/cSEM)](https://cran.r-project.org/package=cSEM)
[![R-CMD-check](https://github.com/FloSchuberth/cSEM/workflows/R-CMD-check/badge.svg)](https://github.com/FloSchuberth/cSEM/actions)
<!-- [![Build Status](https://travis-ci.com/M-E-Rademaker/cSEM.svg?branch=master)](https://travis-ci.com/M-E-Rademaker/cSEM) -->
[![AppVeyor build
status](https://ci.appveyor.com/api/projects/status/github/M-E-Rademaker/cSEM?branch=master&svg=true)](https://ci.appveyor.com/project/M-E-Rademaker/csem)
![Lifecycle
Status](https://img.shields.io/badge/lifecycle-maturing-blue.svg)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/cSEM)](https://cran.r-project.org/package=cSEM)

## Purpose

Estimate, analyse, test, and study linear, nonlinear, hierarchical and
multi-group structural equation models using composite-based approaches
and procedures, including estimation techniques such as partial least
squares path modeling (PLS-PM) and its derivatives (PLSc, OrdPLSc,
robustPLSc), generalized structured component analysis (GSCA),
generalized structured component analysis with uniqueness terms (GSCAm),
generalized canonical correlation analysis (GCCA), principal component
analysis (PCA), factor score regression (FSR) using sum score,
regression or Bartlett scores (including bias correction using Croon’s
approach), as well as several tests and typical post-estimation
procedures (e.g., verify admissibility of the estimates, assess the
model fit, test the model fit, compute confidence intervals, compare
groups, etc.).

## News (2026-12-27):

- Fix: the BCa confidence interval (`infer(.quantity = "CI_bca")`)
  computed the acceleration from the bootstrap instead of jackknife
  estimates, so it was close to the BC interval. The jackknife now also
  covers `.user_funs`, and `calculateHTMT()` with `.ci = "CI_bca"` no
  longer returns `NaN`. BCa intervals therefore differ from earlier
  versions. Thanks to M-Colley for this contribution.

- Fix: `testMGD()` with `.approach_mgd = "CI_para"` alone returned `NA`
  for the bootstrap seed, the number of bootstrap runs and the number of
  admissible results, also in `print()`. The test decisions were not
  affected. The help page now names the approach `"CI_para"` instead of
  `"CI_param"`. Thanks to M-Colley for this contribution.

- Fix: `print()` for the output of `assess()` failed for models with
  fewer than two constructs modeled as common factors. It now states
  that the HTMT and HTMT2 could not be computed. `exportToExcel()` now
  writes `NA` to the HTMT and HTMT2 sheets in this case. Thanks to
  M-Colley for this contribution.

- Fix: `predict()` with ordinal indicators failed, or assigned test
  observations to the wrong category, if a category did not occur in the
  training data (e.g., in a cross-validation fold). Empty categories,
  including the last one, are now handled, and
  `.approach_score_target = "mode"` and
  `.approach_score_benchmark = "mode"` return the correct category in
  this case. Estimates are not affected. Predictions differ from earlier
  versions only for data with empty categories or extreme scores. Thanks
  to M-Colley for this contribution.

- Fix: `calculateRelativeGoF()` averaged the outer model term over all
  indicators instead of over constructs, so the relative GoF was too
  small by the factor sqrt(Q/P), with Q the number of constructs with
  more than one indicator and P their number of indicators. It now
  follows Tenenhaus et al. (2004) and reproduces Henseler and Sarstedt
  (2013). The function warns if constructs modeled as common factors are
  disattenuated (e.g., PLSc), since the index can then exceed 1. Results
  therefore differ from earlier versions. Thanks to M-Colley for this
  contribution.

- Fix: for multi-group results, `calculateDf()` ignored `.null_model`
  and `calculateCN()` ignored `.alpha`, so both returned the values for
  the default arguments. `assess()` is not affected. Thanks to M-Colley
  for this contribution.

- Fix: the GFI returned by `assess()` and `calculateGFI()` was wrong for
  `.type_gfi = "ML"` (the default) and `"GLS"`. GFI values, including
  those used by `testOMF()` with `.fit_measures = TRUE`, therefore
  differ from earlier versions. The GFI based on ULS is not affected.
  Thanks to M-Colley for this contribution.

- Fix: the default `lm` benchmark of `predict()` was fitted without an
  intercept, so its predictions, residuals, RMSE and MAE were wrong for
  data that are not centered. Results for `.benchmark = "lm"` therefore
  differ from earlier versions. Thanks to M-Colley for this
  contribution.

- Fix: `.approach_weights = "GENVAR"` returned the `"SUMCORR"` solution,
  and `"SSQCORR"` minimized the absolute sum of the composite
  correlations. Both criteria are now optimized as defined by Kettenring
  (1971), so their estimates differ from earlier versions. The signs of
  the weights of all Kettenring approaches are now determined by the
  composite loadings. Thanks to M-Colley for this contribution.

- `predict()` is now an S3 method for `stats::predict()`. Previously,
  loading cSEM masked `stats::predict()`, so `predict()` failed for
  other models such as `lm`. The first argument is renamed from
  `.object` to `object`. `predict(.object = res)` still works but is
  deprecated. Thanks to stolucc for reporting this issue and to M-Colley
  for this contribution.

- Fix: PCA weights (`.approach_weights = "PCA"` or mode `"PCA"` in
  `.PLS_modes`) failed for constructs with a single indicator. Thanks to
  stolucc for reporting this issue.

- Fix: `print.assess()` prints now RMS_theta_mi correctly.

- Fix: `.sign_change_option = "individual"` in `csem()` and
  `resamplecSEMResults()` failed as soon as a sign flipped (for
  second-order models in every resample), and total and indirect effects
  were flipped according to the weights.

- Revision of `testMICOM()`. Results can differ from cSEM 0.7.1:

  - Stop for models with categorical indicators (OrdPLS), for which
    MICOM is not applicable.

  - Fix: the Step 2 composite scores are now computed from the
    standardized pooled indicators. Previously, the test statistic and
    its p-value depended on the units of the indicators. Thanks to
    bashar-al-aghao for reporting this issue.

  - P-values are now computed with the correction of Phipson and Smyth
    (2010), as in `testMGD()`, so they never equal 0. Step 3 p-values
    are based on the equal-tailed permutation distribution, in line with
    Henseler et al. (2016).

  - New argument `.alpha` to set the significance level(s). For each
    level, `testMICOM()` returns the quantile of the Step 2 permutation
    distribution, the Step 3 percentile intervals, and the test
    decisions.

  - Fix: with three or more groups, results could be reported under the
    wrong group pair.

  - Additional warnings (more than two groups without p-value
    adjustment, inadmissible pooled estimation in Step 3), and `.R`
    larger than 10,000 is now possible.

- Release of cSEM version 0.7.1.

- Extend calculateHTMT() to allow for asymptotic inference for the HTMT.
  Thanks to Jason Berger for his contribution.

- Fix bug in calculating the moments used to estimate non-linear models.

- Fix bug in testMICOM(). Thanks to manzi0 for this contribution!

- Fix issue with setting a seed in non-interactive session. Thanks to
  Kjell S. Slupphaug and Jason Berger for their contribution.

- Fix bug in PLS-PM estimation of non-linear models involving
  second-order constructs. Thanks to Kjell S. Slupphaug for this
  contribution.

- Fix smaller issue in the print function for `assess()`.

- Replace helper function from the matrixcalc package. Thanks to
  Kjell S. Slupphaug for this contribution.

- Replace the polycor package by a more efficient implementation to
  calculate polychoric/polyserial correlations. Thanks to Kjell S.
  Slupphaug who contributed this implementation.

- Adjust p-value calculation in testMGD in case of permutation-based
  tests to prevent that p-values can be exactly 0. Thanks to Michael

- Fix bug in BasicCIResample(). Thanks to Michael Truong.

- Implementation of doModelSearch() to perform AGAS-PLS. Thanks to
  Gloria Pietropolli.

- Release of cSEM version 0.6.1

- Release of cSEM Version 0.6.0

- Implementation of a `plot()` function to visualize cSEM models. Thanks
  to Nguyen.

- Enhancement of the `predict()` function

## Installation

The package is available on [CRAN](https://cran.r-project.org/):

``` r
install.packages("cSEM")
```

To install the development version, which is recommended, use:

``` r
# install.packages("pak")
pak::pak("FloSchuberth/cSEM")
```

## Getting started

The best place to get started is the
[cSEM-website](https://floschuberth.github.io/cSEM/).

## Basic usage

The basic usage is illustrated below.

<img src="man/figures/api.png" alt="" width="80%" style="display: block; margin: auto;" />

Usually, using `cSEM` is the same 3 step procedure:

> 1.  Pick a dataset and specify a model using [lavaan
>     syntax](https://lavaan.ugent.be/tutorial/syntax1.html)
> 2.  Use `csem()`
> 3.  Apply one of the post-estimation functions listed below on the
>     resulting object.

## Post-Estimation Functions

There are five major post-estimation verbs, three test family functions
and three do-family of function:

- `assess()` : assess the model using common quality criteria
- `infer()` : calculate common inferential quantities (e.g., standard
  errors, confidence intervals)
- `predict()` : predict endogenous indicator values
- `plot()` : Plot the cSEM model
- `summarize()` : summarize the results
- `verify()` : verify admissibility of the estimates

Tests are performed by using the test family of functions. Currently,
the following tests are implemented:

- `testCVPAT()` performs a cross-validated predictive ability test
- `testOMF()` : performs a test for overall model fit
- `testMICOM()` : performs a test for composite measurement invariance
- `testMGD()` : performs several tests to assess multi-group differences
- `testHausman()` : performs the regression-based Hausman test to test
  for endogeneity

Other miscellaneous post-estimation functions belong do the do-family of
functions. Currently, three do functions are implemented:

- `doRedundancyAnalysis()`: performs a redundancy analysis
- `doIPMA()`: performs an importance-performance matrix analysis
- `doNonlinearEffectsAnalysis()`: performs a nonlinear effects analysis
  such as floodlight and surface analysis
- `doModelSearch()`: performs an automated model search

All functions require a `cSEMResults` object.

## Example

Models are defined using [lavaan
syntax](https://lavaan.ugent.be/tutorial/syntax1.html) with some slight
modifications (see the [Specifying a
model](https://floschuberth.github.io/cSEM/articles/cSEM.html#using-csem)
section on the [cSEM-website](https://floschuberth.github.io/cSEM/)).
For illustration we use the build-in and well-known `satisfaction`
dataset.

``` r
require(cSEM)
    
## Note: The operator "<~" tells cSEM that the construct to its left is modeled
##       as a composite.
##       The operator "=~" tells cSEM that the construct to its left is modeled
##       as a common factor.
##       The operator "~" tells cSEM which are the dependent (left-hand side) and
##       independent variables (right-hand side).
    
model <- "
# Structural model
EXPE ~ IMAG
QUAL ~ EXPE
VAL  ~ EXPE + QUAL
SAT  ~ IMAG + EXPE + QUAL + VAL 
LOY  ~ IMAG + SAT

# Composite model
IMAG <~ imag1 + imag2 + imag3
EXPE <~ expe1 + expe2 + expe3 
QUAL <~ qual1 + qual2 + qual3 + qual4 + qual5
VAL  <~ val1  + val2  + val3

# Reflective measurement model
SAT  =~ sat1  + sat2  + sat3  + sat4
LOY  =~ loy1  + loy2  + loy3  + loy4
"
```

The estimation is conducted using the `csem()` function.

``` r
# Estimate using defaults
res <- csem(.data = satisfaction, .model = model)
res
```

    ## ________________________________________________________________________________
    ## ----------------------------------- Overview -----------------------------------
    ## 
    ## Estimation was successful.
    ## 
    ## The result is a list of class cSEMResults with list elements:
    ## 
    ##  - Estimates
    ##  - Information
    ## 
    ## To get an overview or help type:
    ## 
    ##  - ?cSEMResults
    ##  - str(<object-name>)
    ##  - listviewer::jsondedit(<object-name>, mode = 'view')
    ## 
    ## If you wish to access the list elements directly type e.g. 
    ## 
    ##  - <object-name>$Estimates
    ## 
    ## Available postestimation commands:
    ## 
    ##  - assess(<object-name>)
    ##  - infer(<object-name)
    ##  - predict(<object-name>)
    ##  - summarize(<object-name>)
    ##  - verify(<object-name>)
    ## ________________________________________________________________________________

This is equal to:

``` r
csem(
   .data                        = satisfaction,
   .model                       = model,
   .approach_cor_robust         = "none",
   .approach_nl                 = "sequential",
   .approach_paths              = "OLS",
   .approach_weights            = "PLS-PM",
   .conv_criterion              = "diff_absolute",
   .disattenuate                = TRUE,
   .dominant_indicators         = NULL,
   .estimate_structural         = TRUE,
   .id                          = NULL,
   .iter_max                    = 100,
   .normality                   = FALSE,
   .PLS_approach_cf             = "dist_squared_euclid",
   .PLS_ignore_structural_model = FALSE,
   .PLS_modes                   = NULL,
   .PLS_weight_scheme_inner     = "path",
   .reliabilities               = NULL,
   .starting_values             = NULL,
   .tolerance                   = 1e-05,
   .resample_method             = "none", 
   .resample_method2            = "none",
   .R                           = 499,
   .R2                          = 199,
   .handle_inadmissibles        = "drop",
   .user_funs                   = NULL,
   .eval_plan                   = "sequential",
   .seed                        = NULL,
   .sign_change_option          = "none"
    )
```

The result is always a named list of class `cSEMResults`.

To access list elements use `$`:

``` r
res$Estimates$Loading_estimates 
res$Information$Model
```

A useful tool to examine a list is the [listviewer
package](https://github.com/timelyportfolio/listviewer/). If you are new
to `cSEM` this might be a good way to familiarize yourself with the
structure of a `cSEMResults` object.

``` r
listviewer::jsonedit(res, mode = "view") # requires the listviewer package.
```

Apply post-estimation functions:

``` r
## Get a summary
summarize(res) 
```

    ## ________________________________________________________________________________
    ## ----------------------------------- Overview -----------------------------------
    ## 
    ##  General information:
    ##  ------------------------
    ##  Estimation status                  = Ok
    ##  Number of observations             = 250
    ##  Weight estimator                   = PLS-PM
    ##  Inner weighting scheme             = "path"
    ##  Type of indicator correlation      = Pearson
    ##  Path model estimator               = OLS
    ##  Second-order approach              = NA
    ##  Type of path model                 = Linear
    ##  Disattenuated                      = Yes (PLSc)
    ## 
    ##  Construct details:
    ##  ------------------
    ##  Name  Modeled as     Order         Mode      
    ## 
    ##  IMAG  Composite      First order   "modeB"   
    ##  EXPE  Composite      First order   "modeB"   
    ##  QUAL  Composite      First order   "modeB"   
    ##  VAL   Composite      First order   "modeB"   
    ##  SAT   Common factor  First order   "modeA"   
    ##  LOY   Common factor  First order   "modeA"   
    ## 
    ## ----------------------------------- Estimates ----------------------------------
    ## 
    ## Estimated path coefficients:
    ## ============================
    ##   Path           Estimate  Std. error   t-stat.   p-value
    ##   EXPE ~ IMAG      0.4714          NA        NA        NA
    ##   QUAL ~ EXPE      0.8344          NA        NA        NA
    ##   VAL ~ EXPE       0.0457          NA        NA        NA
    ##   VAL ~ QUAL       0.7013          NA        NA        NA
    ##   SAT ~ IMAG       0.2450          NA        NA        NA
    ##   SAT ~ EXPE      -0.0172          NA        NA        NA
    ##   SAT ~ QUAL       0.2215          NA        NA        NA
    ##   SAT ~ VAL        0.5270          NA        NA        NA
    ##   LOY ~ IMAG       0.1819          NA        NA        NA
    ##   LOY ~ SAT        0.6283          NA        NA        NA
    ## 
    ## Estimated loadings:
    ## ===================
    ##   Loading          Estimate  Std. error   t-stat.   p-value
    ##   IMAG =~ imag1      0.6306          NA        NA        NA
    ##   IMAG =~ imag2      0.9246          NA        NA        NA
    ##   IMAG =~ imag3      0.9577          NA        NA        NA
    ##   EXPE =~ expe1      0.7525          NA        NA        NA
    ##   EXPE =~ expe2      0.9348          NA        NA        NA
    ##   EXPE =~ expe3      0.7295          NA        NA        NA
    ##   QUAL =~ qual1      0.7861          NA        NA        NA
    ##   QUAL =~ qual2      0.9244          NA        NA        NA
    ##   QUAL =~ qual3      0.7560          NA        NA        NA
    ##   QUAL =~ qual4      0.7632          NA        NA        NA
    ##   QUAL =~ qual5      0.7834          NA        NA        NA
    ##   VAL =~ val1        0.9518          NA        NA        NA
    ##   VAL =~ val2        0.8056          NA        NA        NA
    ##   VAL =~ val3        0.6763          NA        NA        NA
    ##   SAT =~ sat1        0.9243          NA        NA        NA
    ##   SAT =~ sat2        0.8813          NA        NA        NA
    ##   SAT =~ sat3        0.7127          NA        NA        NA
    ##   SAT =~ sat4        0.7756          NA        NA        NA
    ##   LOY =~ loy1        0.9097          NA        NA        NA
    ##   LOY =~ loy2        0.5775          NA        NA        NA
    ##   LOY =~ loy3        0.9043          NA        NA        NA
    ##   LOY =~ loy4        0.4917          NA        NA        NA
    ## 
    ## Estimated weights:
    ## ==================
    ##   Weight           Estimate  Std. error   t-stat.   p-value
    ##   IMAG <~ imag1      0.0156          NA        NA        NA
    ##   IMAG <~ imag2      0.4473          NA        NA        NA
    ##   IMAG <~ imag3      0.6020          NA        NA        NA
    ##   EXPE <~ expe1      0.2946          NA        NA        NA
    ##   EXPE <~ expe2      0.6473          NA        NA        NA
    ##   EXPE <~ expe3      0.2374          NA        NA        NA
    ##   QUAL <~ qual1      0.2370          NA        NA        NA
    ##   QUAL <~ qual2      0.4712          NA        NA        NA
    ##   QUAL <~ qual3      0.1831          NA        NA        NA
    ##   QUAL <~ qual4      0.1037          NA        NA        NA
    ##   QUAL <~ qual5      0.2049          NA        NA        NA
    ##   VAL <~ val1        0.7163          NA        NA        NA
    ##   VAL <~ val2        0.2202          NA        NA        NA
    ##   VAL <~ val3        0.2082          NA        NA        NA
    ##   SAT <~ sat1        0.3209          NA        NA        NA
    ##   SAT <~ sat2        0.3059          NA        NA        NA
    ##   SAT <~ sat3        0.2474          NA        NA        NA
    ##   SAT <~ sat4        0.2692          NA        NA        NA
    ##   LOY <~ loy1        0.3834          NA        NA        NA
    ##   LOY <~ loy2        0.2434          NA        NA        NA
    ##   LOY <~ loy3        0.3812          NA        NA        NA
    ##   LOY <~ loy4        0.2073          NA        NA        NA
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##   Correlation       Estimate  Std. error   t-stat.   p-value
    ##   imag1 ~~ imag2      0.6437          NA        NA        NA
    ##   imag1 ~~ imag3      0.5433          NA        NA        NA
    ##   imag2 ~~ imag3      0.7761          NA        NA        NA
    ##   expe1 ~~ expe2      0.5353          NA        NA        NA
    ##   expe1 ~~ expe3      0.4694          NA        NA        NA
    ##   expe2 ~~ expe3      0.5467          NA        NA        NA
    ##   qual1 ~~ qual2      0.6053          NA        NA        NA
    ##   qual1 ~~ qual3      0.5406          NA        NA        NA
    ##   qual1 ~~ qual4      0.5662          NA        NA        NA
    ##   qual1 ~~ qual5      0.5180          NA        NA        NA
    ##   qual2 ~~ qual3      0.6187          NA        NA        NA
    ##   qual2 ~~ qual4      0.6517          NA        NA        NA
    ##   qual2 ~~ qual5      0.6291          NA        NA        NA
    ##   qual3 ~~ qual4      0.4752          NA        NA        NA
    ##   qual3 ~~ qual5      0.5074          NA        NA        NA
    ##   qual4 ~~ qual5      0.6402          NA        NA        NA
    ##   val1 ~~ val2        0.6344          NA        NA        NA
    ##   val1 ~~ val3        0.4602          NA        NA        NA
    ##   val2 ~~ val3        0.6288          NA        NA        NA
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##   Total effect    Estimate  Std. error   t-stat.   p-value
    ##   EXPE ~ IMAG       0.4714          NA        NA        NA
    ##   QUAL ~ IMAG       0.3933          NA        NA        NA
    ##   QUAL ~ EXPE       0.8344          NA        NA        NA
    ##   VAL ~ IMAG        0.2974          NA        NA        NA
    ##   VAL ~ EXPE        0.6309          NA        NA        NA
    ##   VAL ~ QUAL        0.7013          NA        NA        NA
    ##   SAT ~ IMAG        0.4807          NA        NA        NA
    ##   SAT ~ EXPE        0.5001          NA        NA        NA
    ##   SAT ~ QUAL        0.5911          NA        NA        NA
    ##   SAT ~ VAL         0.5270          NA        NA        NA
    ##   LOY ~ IMAG        0.4840          NA        NA        NA
    ##   LOY ~ EXPE        0.3142          NA        NA        NA
    ##   LOY ~ QUAL        0.3714          NA        NA        NA
    ##   LOY ~ VAL         0.3311          NA        NA        NA
    ##   LOY ~ SAT         0.6283          NA        NA        NA
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value
    ##   QUAL ~ IMAG          0.3933          NA        NA        NA
    ##   VAL ~ IMAG           0.2974          NA        NA        NA
    ##   VAL ~ EXPE           0.5852          NA        NA        NA
    ##   SAT ~ IMAG           0.2357          NA        NA        NA
    ##   SAT ~ EXPE           0.5173          NA        NA        NA
    ##   SAT ~ QUAL           0.3696          NA        NA        NA
    ##   LOY ~ IMAG           0.3020          NA        NA        NA
    ##   LOY ~ EXPE           0.3142          NA        NA        NA
    ##   LOY ~ QUAL           0.3714          NA        NA        NA
    ##   LOY ~ VAL            0.3311          NA        NA        NA
    ## ________________________________________________________________________________

``` r
## Verify admissibility of the results
verify(res) 
```

    ## ________________________________________________________________________________
    ## 
    ## Verify admissibility:
    ## 
    ##   admissible
    ## 
    ## Details:
    ## 
    ##   Code   Status    Description
    ##   1      ok        Convergence achieved                                   
    ##   2      ok        All absolute standardized loading estimates <= 1       
    ##   3      ok        Construct VCV is positive semi-definite                
    ##   4      ok        All reliability estimates <= 1                         
    ##   5      ok        Model-implied indicator VCV is positive semi-definite  
    ## ________________________________________________________________________________

``` r
## Test overall model fit
testOMF(res, .seed = 2026)
```

    ## ________________________________________________________________________________
    ## --------- Test for overall model fit based on Beran & Srivastava (1985) --------
    ## 
    ## Null hypothesis:
    ## 
    ##        ┌──────────────────────────────────────────────────────────────────┐
    ##        │                                                                  │
    ##        │   H0: The model-implied indicator covariance matrix equals the   │
    ##        │   population indicator covariance matrix.                        │
    ##        │                                                                  │
    ##        └──────────────────────────────────────────────────────────────────┘
    ## 
    ## Test statistic and critical value: 
    ## 
    ##                                      Critical value
    ##  Distance measure    Test statistic    95%   
    ##  dG                      0.6493      0.3230  
    ##  SRMR                    0.0940      0.0535  
    ##  dL                      2.2340      0.7249  
    ##  dML                     2.9219      1.6030  
    ##  
    ## 
    ## Decision: 
    ## 
    ##                          Significance level
    ##  Distance measure          95%   
    ##  dG                      reject  
    ##  SRMR                    reject  
    ##  dL                      reject  
    ##  dML                     reject  
    ##  
    ## Additional information:
    ## 
    ##  Out of 499 bootstrap replications 467 are admissible.
    ##  See ?verify() for what constitutes an inadmissible result.
    ## 
    ##  The seed used was: 2026
    ## ________________________________________________________________________________

``` r
## Assess the model
assess(res)
```

    ## ________________________________________________________________________________
    ## 
    ##  Construct        AVE           R2          R2_adj    
    ##  SAT            0.6851        0.7624        0.7585    
    ##  LOY            0.5552        0.5868        0.5834    
    ##  EXPE             NA          0.2222        0.2190    
    ##  QUAL             NA          0.6963        0.6951    
    ##  VAL              NA          0.5474        0.5438    
    ## 
    ## -------------- Common (internal consistency) reliability estimates -------------
    ## 
    ##  Construct Cronbachs_alpha   Joereskogs_rho   Dijkstra-Henselers_rho_A 
    ##  SAT        0.8940           0.8960                0.9051          
    ##  LOY        0.8194           0.8237                0.8761          
    ## 
    ## ----------- Alternative (internal consistency) reliability estimates -----------
    ## 
    ##  Construct       RhoC         RhoC_mm    RhoC_weighted
    ##  SAT            0.8960        0.8938        0.9051    
    ##  LOY            0.8237        0.8011        0.8761    
    ## 
    ##  Construct  RhoC_weighted_mm     RhoT      RhoT_weighted
    ##  SAT            0.9051        0.8940        0.8869    
    ##  LOY            0.8761        0.8194        0.7850    
    ## 
    ## --------------------------- Distance and fit measures --------------------------
    ## 
    ##  Geodesic distance             = 0.6493432
    ##  Squared Euclidean distance    = 2.23402
    ##  ML distance                   = 2.921932
    ## 
    ##  Chi_square       = 727.5611
    ##  Chi_square_df    = 3.954137
    ##  CFI              = 0.8598825
    ##  CN               = 75.14588
    ##  GFI              = 0.812637
    ##  IFI              = 0.8615598
    ##  NFI              = 0.8229918
    ##  NNFI             = 0.8240917
    ##  RMSEA            = 0.108922
    ##  RMS_theta        = 0.05069299
    ##  SRMR             = 0.09396871
    ## 
    ##  Degrees of freedom       = 184
    ## 
    ## --------------------------- Model selection criteria ---------------------------
    ## 
    ##  Construct        AIC          AICc          AICu     
    ##  EXPE          -59.8152      192.2824      -57.8072   
    ##  QUAL          -294.9343     -42.8367      -292.9263  
    ##  VAL           -193.2127      58.9506      -190.1945  
    ##  SAT           -350.2874     -97.9418      -345.2368  
    ##  LOY           -215.9322      36.2311      -212.9141  
    ## 
    ##  Construct        BIC           FPE           GM      
    ##  EXPE          -52.7723       0.7872       259.8087   
    ##  QUAL          -287.8914      0.3074       271.8568   
    ##  VAL           -182.6483      0.4617       312.7010   
    ##  SAT           -332.6801      0.2463       278.2973   
    ##  LOY           -205.3678      0.4216       291.0665   
    ## 
    ##  Construct        HQ            HQc       Mallows_Cp  
    ##  EXPE          -56.9806      -56.8695       2.7658    
    ##  QUAL          -292.0997     -291.9886      14.8139   
    ##  VAL           -188.9608     -188.7516      52.1366   
    ##  SAT           -343.2010     -342.7088      10.6900   
    ##  LOY           -211.6804     -211.4711      30.5022   
    ## 
    ## ----------------------- Variance inflation factors (VIFs) ----------------------
    ## 
    ##   Dependent construct: 'VAL'
    ## 
    ##  Independent construct    VIF value 
    ##  EXPE                      3.2928   
    ##  QUAL                      3.2928   
    ## 
    ##   Dependent construct: 'SAT'
    ## 
    ##  Independent construct    VIF value 
    ##  EXPE                      3.2985   
    ##  QUAL                      4.4151   
    ##  IMAG                      1.7280   
    ##  VAL                       2.6726   
    ## 
    ##   Dependent construct: 'LOY'
    ## 
    ##  Independent construct    VIF value 
    ##  IMAG                      1.9345   
    ##  SAT                       1.9345   
    ## 
    ## -------------- Variance inflation factors (VIFs) for modeB weights -------------
    ## 
    ##   Construct: 'IMAG'
    ## 
    ##  Weight    VIF value 
    ##  imag1      1.7215   
    ##  imag2      3.0515   
    ##  imag3      2.5356   
    ## 
    ##   Construct: 'EXPE'
    ## 
    ##  Weight    VIF value 
    ##  expe1      1.4949   
    ##  expe2      1.6623   
    ##  expe3      1.5212   
    ## 
    ##   Construct: 'QUAL'
    ## 
    ##  Weight    VIF value 
    ##  qual1      1.8401   
    ##  qual2      2.5005   
    ##  qual3      1.7796   
    ##  qual4      2.1557   
    ##  qual5      2.0206   
    ## 
    ##   Construct: 'VAL'
    ## 
    ##  Weight    VIF value 
    ##  val1       1.6912   
    ##  val2       2.2049   
    ##  val3       1.6714   
    ## 
    ## -------------------------- Effect sizes (Cohen's f^2) --------------------------
    ## 
    ##   Dependent construct: 'EXPE'
    ## 
    ##  Independent construct       f^2    
    ##  IMAG                      0.2856   
    ## 
    ##   Dependent construct: 'QUAL'
    ## 
    ##  Independent construct       f^2    
    ##  EXPE                      2.2928   
    ## 
    ##   Dependent construct: 'VAL'
    ## 
    ##  Independent construct       f^2    
    ##  EXPE                      0.0014   
    ##  QUAL                      0.3301   
    ## 
    ##   Dependent construct: 'SAT'
    ## 
    ##  Independent construct       f^2    
    ##  IMAG                      0.1462   
    ##  EXPE                      0.0004   
    ##  QUAL                      0.0468   
    ##  VAL                       0.4373   
    ## 
    ##   Dependent construct: 'LOY'
    ## 
    ##  Independent construct       f^2    
    ##  IMAG                      0.0414   
    ##  SAT                       0.4938   
    ## 
    ## ----------------------- Discriminant validity assessment -----------------------
    ## 
    ##  Heterotrait-monotrait ratio of correlations matrix (HTMT matrix)
    ##  ----------------------------------------------------------------
    ## 
    ##  Values in the lower triangular part are the absolute HTMT values.
    ## 
    ##           SAT LOY
    ## SAT 1.0000000   0
    ## LOY 0.7432489   1
    ## 
    ## 
    ##  Advanced heterotrait-monotrait ratio of correlations matrix (HTMT2 matrix)
    ##  --------------------------------------------------------------------------
    ## 
    ##  Values in the lower triangular part are the absolute HTMT2 values.
    ## 
    ##           SAT LOY
    ## SAT 1.0000000   0
    ## LOY 0.7140046   1
    ## 
    ## 
    ##  Fornell-Larcker matrix
    ##  ----------------------
    ##           SAT       LOY
    ## SAT 0.6851491 0.5696460
    ## LOY 0.5696460 0.5551718
    ## 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##   Total effect    Estimate  Std. error   t-stat.   p-value
    ##   EXPE ~ IMAG       0.4714          NA        NA        NA
    ##   QUAL ~ IMAG       0.3933          NA        NA        NA
    ##   QUAL ~ EXPE       0.8344          NA        NA        NA
    ##   VAL ~ IMAG        0.2974          NA        NA        NA
    ##   VAL ~ EXPE        0.6309          NA        NA        NA
    ##   VAL ~ QUAL        0.7013          NA        NA        NA
    ##   SAT ~ IMAG        0.4807          NA        NA        NA
    ##   SAT ~ EXPE        0.5001          NA        NA        NA
    ##   SAT ~ QUAL        0.5911          NA        NA        NA
    ##   SAT ~ VAL         0.5270          NA        NA        NA
    ##   LOY ~ IMAG        0.4840          NA        NA        NA
    ##   LOY ~ EXPE        0.3142          NA        NA        NA
    ##   LOY ~ QUAL        0.3714          NA        NA        NA
    ##   LOY ~ VAL         0.3311          NA        NA        NA
    ##   LOY ~ SAT         0.6283          NA        NA        NA
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value
    ##   QUAL ~ IMAG          0.3933          NA        NA        NA
    ##   VAL ~ IMAG           0.2974          NA        NA        NA
    ##   VAL ~ EXPE           0.5852          NA        NA        NA
    ##   SAT ~ IMAG           0.2357          NA        NA        NA
    ##   SAT ~ EXPE           0.5173          NA        NA        NA
    ##   SAT ~ QUAL           0.3696          NA        NA        NA
    ##   LOY ~ IMAG           0.3020          NA        NA        NA
    ##   LOY ~ EXPE           0.3142          NA        NA        NA
    ##   LOY ~ QUAL           0.3714          NA        NA        NA
    ##   LOY ~ VAL            0.3311          NA        NA        NA
    ## 
    ## Variance accounted for (VAF):
    ## =============================
    ##   Effects        Estimate  Std. error   t-stat.   p-value
    ##   QUAL ~ IMAG      1.0000          NA        NA        NA
    ##   VAL ~ IMAG       1.0000          NA        NA        NA
    ##   VAL ~ EXPE       0.9275          NA        NA        NA
    ##   SAT ~ IMAG       0.4904          NA        NA        NA
    ##   SAT ~ EXPE       1.0345          NA        NA        NA
    ##   SAT ~ QUAL       0.6252          NA        NA        NA
    ##   LOY ~ IMAG       0.6241          NA        NA        NA
    ##   LOY ~ EXPE       1.0000          NA        NA        NA
    ##   LOY ~ QUAL       1.0000          NA        NA        NA
    ##   LOY ~ VAL        1.0000          NA        NA        NA
    ## ________________________________________________________________________________

``` r
## Predict indicator scores of endogenous constructs
predict(res, .seed = 2026)
```

    ## ________________________________________________________________________________
    ## ----------------------------------- Overview -----------------------------------
    ## 
    ##  Number of obs. training            = 225
    ##  Number of obs. test                = 25
    ##  Number of cv folds                 = 10
    ##  Number of repetitions              = 1
    ##  Handle inadmissibles               = stop
    ##  Estimator target                   = 'PLS-PM'
    ##  Estimator benchmark                = 'lm'
    ##  Disattenuation target              = 'TRUE'
    ##  Disattenuation benchmark           = 'FALSE'
    ##  Approach to predict                = 'earliest'
    ## 
    ## ------------------------------ Prediction metrics ------------------------------
    ## 
    ## 
    ##   Name      MAE target  MAE benchmark  RMSE target RMSE benchmark   Q2_predict
    ##   expe1         1.4532         1.4590       1.9004         1.9010       0.0631
    ##   expe2         1.4217         1.4297       1.9432         1.9497       0.1961
    ##   expe3         1.6329         1.6363       2.1318         2.1406       0.1152
    ##   qual1         1.4806         1.4925       1.9320         1.9655       0.1172
    ##   qual2         1.5966         1.5783       2.0563         2.0517       0.2128
    ##   qual3         1.7353         1.7315       2.2299         2.2411       0.1113
    ##   qual4         1.2348         1.1802       1.6014         1.5670       0.2319
    ##   qual5         1.5132         1.4832       1.9493         1.8764       0.1926
    ##   val1          1.4588         1.3789       1.8922         1.7820       0.2402
    ##   val2          1.2273         1.1849       1.6524         1.6031       0.1746
    ##   val3          1.4783         1.3772       1.9662         1.8878       0.1486
    ##   sat1          1.2634         1.2410       1.6664         1.6331       0.3263
    ##   sat2          1.2440         1.2215       1.6606         1.6359       0.2992
    ##   sat3          1.3457         1.2995       1.6799         1.6617       0.2035
    ##   sat4          1.3257         1.2865       1.6797         1.6477       0.2656
    ##   loy1          1.7154         1.7065       2.2619         2.2821       0.2580
    ##   loy2          1.4833         1.4593       1.9092         1.9004       0.1365
    ##   loy3          1.7231         1.7177       2.3143         2.3332       0.2538
    ##   loy4          1.7023         1.7152       2.1922         2.2272       0.0796
    ## ________________________________________________________________________________

#### Resampling and Inference

By default no inferential statistics are calculated since most
composite-based estimators have no closed-form expressions for standard
errors. Resampling is used instead. `cSEM` mostly relies on the
`bootstrap` procedure (although `jackknife` is implemented as well) to
estimate standard errors, test statistics, and critical quantiles.

`cSEM` offers two ways for resampling:

1.  Setting `.resample_method` in `csem()` to `"jackknife"` or
    `"bootstrap"` and subsequently using post-estimation functions
    `summarize()` or `infer()`.
2.  The same result is achieved by passing a `cSEMResults` object to
    `resamplecSEMResults()` and subsequently using post-estimation
    functions `summarize()` or `infer()`.

``` r
# Setting `.resample_method`
b1 <- csem(.data = satisfaction, .model = model, .resample_method = "bootstrap")
# Using resamplecSEMResults()
b2 <- resamplecSEMResults(res)
```

The `summarize()` function reports the inferential statistics:

``` r
summarize(b1)
```

    ## ________________________________________________________________________________
    ## ----------------------------------- Overview -----------------------------------
    ## 
    ##  General information:
    ##  ------------------------
    ##  Estimation status                  = Ok
    ##  Number of observations             = 250
    ##  Weight estimator                   = PLS-PM
    ##  Inner weighting scheme             = "path"
    ##  Type of indicator correlation      = Pearson
    ##  Path model estimator               = OLS
    ##  Second-order approach              = NA
    ##  Type of path model                 = Linear
    ##  Disattenuated                      = Yes (PLSc)
    ## 
    ##  Resample information:
    ##  ---------------------
    ##  Resample method                    = "bootstrap"
    ##  Number of resamples                = 499
    ##  Number of admissible results       = 482
    ##  Approach to handle inadmissibles   = "drop"
    ##  Sign change option                 = "none"
    ##  Random seed                        = 2026
    ## 
    ##  Construct details:
    ##  ------------------
    ##  Name  Modeled as     Order         Mode      
    ## 
    ##  IMAG  Composite      First order   "modeB"   
    ##  EXPE  Composite      First order   "modeB"   
    ##  QUAL  Composite      First order   "modeB"   
    ##  VAL   Composite      First order   "modeB"   
    ##  SAT   Common factor  First order   "modeA"   
    ##  LOY   Common factor  First order   "modeA"   
    ## 
    ## ----------------------------------- Estimates ----------------------------------
    ## 
    ## Estimated path coefficients:
    ## ============================
    ##                                                              CI_percentile   
    ##   Path           Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG      0.4714      0.0709    6.6489    0.0000 [ 0.3331; 0.6053 ] 
    ##   QUAL ~ EXPE      0.8344      0.0231   36.1700    0.0000 [ 0.7818; 0.8723 ] 
    ##   VAL ~ EXPE       0.0457      0.0899    0.5084    0.6112 [-0.1325; 0.2354 ] 
    ##   VAL ~ QUAL       0.7013      0.0856    8.1943    0.0000 [ 0.5281; 0.8616 ] 
    ##   SAT ~ IMAG       0.2450      0.0563    4.3484    0.0000 [ 0.1243; 0.3552 ] 
    ##   SAT ~ EXPE      -0.0172      0.0692   -0.2492    0.8032 [-0.1576; 0.1095 ] 
    ##   SAT ~ QUAL       0.2215      0.1013    2.1866    0.0288 [ 0.0414; 0.4327 ] 
    ##   SAT ~ VAL        0.5270      0.0856    6.1590    0.0000 [ 0.3592; 0.6844 ] 
    ##   LOY ~ IMAG       0.1819      0.0784    2.3207    0.0203 [ 0.0305; 0.3305 ] 
    ##   LOY ~ SAT        0.6283      0.0787    7.9872    0.0000 [ 0.4828; 0.7924 ] 
    ## 
    ## Estimated loadings:
    ## ===================
    ##                                                                CI_percentile   
    ##   Loading          Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG =~ imag1      0.6306      0.0999    6.3116    0.0000 [ 0.4230; 0.7978 ] 
    ##   IMAG =~ imag2      0.9246      0.0420   22.0154    0.0000 [ 0.8195; 0.9783 ] 
    ##   IMAG =~ imag3      0.9577      0.0274   34.9545    0.0000 [ 0.8928; 0.9911 ] 
    ##   EXPE =~ expe1      0.7525      0.0796    9.4527    0.0000 [ 0.5510; 0.8789 ] 
    ##   EXPE =~ expe2      0.9348      0.0276   33.9150    0.0000 [ 0.8655; 0.9702 ] 
    ##   EXPE =~ expe3      0.7295      0.0717   10.1807    0.0000 [ 0.5686; 0.8394 ] 
    ##   QUAL =~ qual1      0.7861      0.0698   11.2610    0.0000 [ 0.6254; 0.8891 ] 
    ##   QUAL =~ qual2      0.9244      0.0220   41.9410    0.0000 [ 0.8689; 0.9556 ] 
    ##   QUAL =~ qual3      0.7560      0.0624   12.1081    0.0000 [ 0.6028; 0.8512 ] 
    ##   QUAL =~ qual4      0.7632      0.0536   14.2484    0.0000 [ 0.6461; 0.8407 ] 
    ##   QUAL =~ qual5      0.7834      0.0458   17.1006    0.0000 [ 0.6933; 0.8650 ] 
    ##   VAL =~ val1        0.9518      0.0237   40.2008    0.0000 [ 0.8956; 0.9845 ] 
    ##   VAL =~ val2        0.8056      0.0654   12.3215    0.0000 [ 0.6577; 0.9005 ] 
    ##   VAL =~ val3        0.6763      0.0708    9.5494    0.0000 [ 0.5379; 0.7996 ] 
    ##   SAT =~ sat1        0.9243      0.0233   39.7501    0.0000 [ 0.8748; 0.9614 ] 
    ##   SAT =~ sat2        0.8813      0.0289   30.4798    0.0000 [ 0.8167; 0.9308 ] 
    ##   SAT =~ sat3        0.7127      0.0530   13.4483    0.0000 [ 0.6016; 0.8078 ] 
    ##   SAT =~ sat4        0.7756      0.0492   15.7596    0.0000 [ 0.6750; 0.8576 ] 
    ##   LOY =~ loy1        0.9097      0.0508   17.9089    0.0000 [ 0.7884; 0.9879 ] 
    ##   LOY =~ loy2        0.5775      0.0854    6.7605    0.0000 [ 0.4023; 0.7188 ] 
    ##   LOY =~ loy3        0.9043      0.0411   22.0100    0.0000 [ 0.8080; 0.9744 ] 
    ##   LOY =~ loy4        0.4917      0.0996    4.9386    0.0000 [ 0.2906; 0.6661 ] 
    ## 
    ## Estimated weights:
    ## ==================
    ##                                                                CI_percentile   
    ##   Weight           Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG <~ imag1      0.0156      0.1171    0.1335    0.8938 [-0.2110; 0.2467 ] 
    ##   IMAG <~ imag2      0.4473      0.1471    3.0398    0.0024 [ 0.1571; 0.7249 ] 
    ##   IMAG <~ imag3      0.6020      0.1389    4.3348    0.0000 [ 0.3074; 0.8543 ] 
    ##   EXPE <~ expe1      0.2946      0.1186    2.4844    0.0130 [ 0.0572; 0.5185 ] 
    ##   EXPE <~ expe2      0.6473      0.0826    7.8394    0.0000 [ 0.4725; 0.7909 ] 
    ##   EXPE <~ expe3      0.2374      0.0939    2.5292    0.0114 [ 0.0533; 0.4147 ] 
    ##   QUAL <~ qual1      0.2370      0.0890    2.6622    0.0078 [ 0.0699; 0.4282 ] 
    ##   QUAL <~ qual2      0.4712      0.0751    6.2735    0.0000 [ 0.3020; 0.5996 ] 
    ##   QUAL <~ qual3      0.1831      0.0772    2.3703    0.0178 [ 0.0107; 0.3303 ] 
    ##   QUAL <~ qual4      0.1037      0.0622    1.6680    0.0953 [-0.0148; 0.2340 ] 
    ##   QUAL <~ qual5      0.2049      0.0633    3.2347    0.0012 [ 0.0799; 0.3139 ] 
    ##   VAL <~ val1        0.7163      0.0953    7.5162    0.0000 [ 0.5239; 0.8774 ] 
    ##   VAL <~ val2        0.2202      0.0907    2.4287    0.0152 [ 0.0566; 0.3986 ] 
    ##   VAL <~ val3        0.2082      0.0589    3.5366    0.0004 [ 0.0964; 0.3326 ] 
    ##   SAT <~ sat1        0.3209      0.0156   20.5364    0.0000 [ 0.2933; 0.3541 ] 
    ##   SAT <~ sat2        0.3059      0.0139   22.0701    0.0000 [ 0.2814; 0.3358 ] 
    ##   SAT <~ sat3        0.2474      0.0109   22.7352    0.0000 [ 0.2254; 0.2681 ] 
    ##   SAT <~ sat4        0.2692      0.0114   23.5559    0.0000 [ 0.2464; 0.2911 ] 
    ##   LOY <~ loy1        0.3834      0.0277   13.8455    0.0000 [ 0.3328; 0.4399 ] 
    ##   LOY <~ loy2        0.2434      0.0298    8.1591    0.0000 [ 0.1779; 0.2973 ] 
    ##   LOY <~ loy3        0.3812      0.0264   14.4145    0.0000 [ 0.3344; 0.4321 ] 
    ##   LOY <~ loy4        0.2073      0.0375    5.5273    0.0000 [ 0.1312; 0.2756 ] 
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##                                                                 CI_percentile   
    ##   Correlation       Estimate  Std. error   t-stat.   p-value         95%        
    ##   imag1 ~~ imag2      0.6437      0.0649    9.9228    0.0000 [ 0.5038; 0.7517 ] 
    ##   imag1 ~~ imag3      0.5433      0.0678    8.0175    0.0000 [ 0.3992; 0.6696 ] 
    ##   imag2 ~~ imag3      0.7761      0.0399   19.4337    0.0000 [ 0.6923; 0.8511 ] 
    ##   expe1 ~~ expe2      0.5353      0.0598    8.9479    0.0000 [ 0.3993; 0.6442 ] 
    ##   expe1 ~~ expe3      0.4694      0.0597    7.8598    0.0000 [ 0.3519; 0.5827 ] 
    ##   expe2 ~~ expe3      0.5467      0.0589    9.2857    0.0000 [ 0.4157; 0.6510 ] 
    ##   qual1 ~~ qual2      0.6053      0.0599   10.1037    0.0000 [ 0.4726; 0.7032 ] 
    ##   qual1 ~~ qual3      0.5406      0.0632    8.5588    0.0000 [ 0.4105; 0.6494 ] 
    ##   qual1 ~~ qual4      0.5662      0.0692    8.1803    0.0000 [ 0.4185; 0.6847 ] 
    ##   qual1 ~~ qual5      0.5180      0.0674    7.6885    0.0000 [ 0.3809; 0.6376 ] 
    ##   qual2 ~~ qual3      0.6187      0.0568   10.8878    0.0000 [ 0.4890; 0.7104 ] 
    ##   qual2 ~~ qual4      0.6517      0.0600   10.8551    0.0000 [ 0.5212; 0.7600 ] 
    ##   qual2 ~~ qual5      0.6291      0.0589   10.6757    0.0000 [ 0.5037; 0.7295 ] 
    ##   qual3 ~~ qual4      0.4752      0.0641    7.4160    0.0000 [ 0.3454; 0.5888 ] 
    ##   qual3 ~~ qual5      0.5074      0.0677    7.4971    0.0000 [ 0.3652; 0.6295 ] 
    ##   qual4 ~~ qual5      0.6402      0.0567   11.2819    0.0000 [ 0.5199; 0.7418 ] 
    ##   val1 ~~ val2        0.6344      0.0565   11.2226    0.0000 [ 0.5109; 0.7375 ] 
    ##   val1 ~~ val3        0.4602      0.0660    6.9724    0.0000 [ 0.3303; 0.5835 ] 
    ##   val2 ~~ val3        0.6288      0.0618   10.1816    0.0000 [ 0.5110; 0.7433 ] 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##                                                               CI_percentile   
    ##   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG       0.4714      0.0709    6.6489    0.0000 [ 0.3331; 0.6053 ] 
    ##   QUAL ~ IMAG       0.3933      0.0649    6.0609    0.0000 [ 0.2677; 0.5227 ] 
    ##   QUAL ~ EXPE       0.8344      0.0231   36.1700    0.0000 [ 0.7818; 0.8723 ] 
    ##   VAL ~ IMAG        0.2974      0.0640    4.6435    0.0000 [ 0.1813; 0.4323 ] 
    ##   VAL ~ EXPE        0.6309      0.0520   12.1431    0.0000 [ 0.5212; 0.7206 ] 
    ##   VAL ~ QUAL        0.7013      0.0856    8.1943    0.0000 [ 0.5281; 0.8616 ] 
    ##   SAT ~ IMAG        0.4807      0.0699    6.8769    0.0000 [ 0.3318; 0.6113 ] 
    ##   SAT ~ EXPE        0.5001      0.0572    8.7408    0.0000 [ 0.3769; 0.5990 ] 
    ##   SAT ~ QUAL        0.5911      0.0938    6.3014    0.0000 [ 0.4271; 0.7741 ] 
    ##   SAT ~ VAL         0.5270      0.0856    6.1590    0.0000 [ 0.3592; 0.6844 ] 
    ##   LOY ~ IMAG        0.4840      0.0669    7.2332    0.0000 [ 0.3408; 0.6064 ] 
    ##   LOY ~ EXPE        0.3142      0.0530    5.9336    0.0000 [ 0.2181; 0.4271 ] 
    ##   LOY ~ QUAL        0.3714      0.0817    4.5446    0.0000 [ 0.2351; 0.5528 ] 
    ##   LOY ~ VAL         0.3311      0.0732    4.5242    0.0000 [ 0.2136; 0.4840 ] 
    ##   LOY ~ SAT         0.6283      0.0787    7.9872    0.0000 [ 0.4828; 0.7924 ] 
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##                                                                  CI_percentile   
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   QUAL ~ IMAG          0.3933      0.0649    6.0609    0.0000 [ 0.2677; 0.5227 ] 
    ##   VAL ~ IMAG           0.2974      0.0640    4.6435    0.0000 [ 0.1813; 0.4323 ] 
    ##   VAL ~ EXPE           0.5852      0.0731    8.0064    0.0000 [ 0.4387; 0.7221 ] 
    ##   SAT ~ IMAG           0.2357      0.0505    4.6666    0.0000 [ 0.1391; 0.3354 ] 
    ##   SAT ~ EXPE           0.5173      0.0667    7.7523    0.0000 [ 0.3970; 0.6524 ] 
    ##   SAT ~ QUAL           0.3696      0.0617    5.9940    0.0000 [ 0.2478; 0.4828 ] 
    ##   LOY ~ IMAG           0.3020      0.0571    5.2906    0.0000 [ 0.2061; 0.4280 ] 
    ##   LOY ~ EXPE           0.3142      0.0530    5.9336    0.0000 [ 0.2181; 0.4271 ] 
    ##   LOY ~ QUAL           0.3714      0.0817    4.5446    0.0000 [ 0.2351; 0.5528 ] 
    ##   LOY ~ VAL            0.3311      0.0732    4.5242    0.0000 [ 0.2136; 0.4840 ] 
    ## ________________________________________________________________________________

Several bootstrap-based confidence intervals are implemented, see
`?infer()`:

``` r
infer(b1, .quantity = c("CI_standard_z", "CI_percentile")) # no print method yet
```

Both bootstrap and jackknife resampling support platform-independent
multiprocessing as well as setting random seeds via the [future
framework](https://github.com/futureverse/future/). For multiprocessing
set `.eval_plan = "multisession"`, in which case the resamples are
computed in separate R sessions running in the background. On Linux and
macOS, `.eval_plan = "multicore"` (forked processes) is available as
well; it is not supported on Windows and when running R from RStudio.
Note that this naturally has some overhead. So for a small number of
resamples multiprocessing will not always be faster compared to
sequential (single core) processing (the default). Seeds are set via the
`.seed` argument.

``` r
b <- csem(
  .data            = satisfaction,
  .model           = model, 
  .resample_method = "bootstrap",
  .R               = 999,
  .seed            = 98234,
  .eval_plan       = "multisession")
```
