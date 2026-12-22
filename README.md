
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

## News (2026-12-21):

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
  second-order constructs. Thanks Thanks to Kjell S. Slupphaug for this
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
testOMF(res)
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
    ##  dG                      0.6493      0.3118  
    ##  SRMR                    0.0940      0.0519  
    ##  dL                      2.2340      0.6803  
    ##  dML                     2.9219      1.6055  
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
    ##  Out of 499 bootstrap replications 479 are admissible.
    ##  See ?verify() for what constitutes an inadmissible result.
    ## 
    ##  The seed used was: -1935735499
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
    ##  GFI              = 0.7280612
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
predict(res)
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
    ##   expe1         1.4523         1.6006       1.9039         2.1059       0.0594
    ##   expe2         1.4104         1.4944       1.9332         2.0305       0.2061
    ##   expe3         1.6300         1.7480       2.1248         2.2280       0.1228
    ##   qual1         1.4735         1.5635       1.9266         2.0701       0.1195
    ##   qual2         1.5765         1.5343       2.0357         2.0535       0.2226
    ##   qual3         1.7323         1.7358       2.2247         2.2804       0.1209
    ##   qual4         1.2321         1.1955       1.5940         1.6194       0.2376
    ##   qual5         1.5015         1.5101       1.9291         1.9504       0.2006
    ##   val1          1.4462         1.3633       1.8742         1.7627       0.2494
    ##   val2          1.2277         1.2130       1.6555         1.7189       0.1684
    ##   val3          1.4817         1.3879       1.9773         1.9363       0.1453
    ##   sat1          1.2439         1.2190       1.6493         1.6103       0.3435
    ##   sat2          1.2435         1.1967       1.6599         1.6185       0.3017
    ##   sat3          1.3515         1.2918       1.6830         1.7185       0.2114
    ##   sat4          1.3278         1.2695       1.6729         1.6472       0.2780
    ##   loy1          1.6936         1.6656       2.2342         2.2349       0.2717
    ##   loy2          1.4806         1.4779       1.9089         1.9701       0.1353
    ##   loy3          1.7010         1.6760       2.2858         2.2822       0.2706
    ##   loy4          1.7003         1.6992       2.1870         2.3268       0.0818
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
    ##  Number of admissible results       = 487
    ##  Approach to handle inadmissibles   = "drop"
    ##  Sign change option                 = "none"
    ##  Random seed                        = -750209919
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
    ##   EXPE ~ IMAG      0.4714      0.0643    7.3304    0.0000 [ 0.3478; 0.5937 ] 
    ##   QUAL ~ EXPE      0.8344      0.0230   36.3520    0.0000 [ 0.7839; 0.8747 ] 
    ##   VAL ~ EXPE       0.0457      0.0853    0.5357    0.5922 [-0.1102; 0.2299 ] 
    ##   VAL ~ QUAL       0.7013      0.0807    8.6869    0.0000 [ 0.5286; 0.8452 ] 
    ##   SAT ~ IMAG       0.2450      0.0576    4.2527    0.0000 [ 0.1377; 0.3528 ] 
    ##   SAT ~ EXPE      -0.0172      0.0702   -0.2457    0.8059 [-0.1602; 0.1252 ] 
    ##   SAT ~ QUAL       0.2215      0.0988    2.2427    0.0249 [ 0.0433; 0.4287 ] 
    ##   SAT ~ VAL        0.5270      0.0893    5.8988    0.0000 [ 0.3312; 0.6753 ] 
    ##   LOY ~ IMAG       0.1819      0.0799    2.2777    0.0227 [ 0.0421; 0.3475 ] 
    ##   LOY ~ SAT        0.6283      0.0824    7.6245    0.0000 [ 0.4449; 0.7869 ] 
    ## 
    ## Estimated loadings:
    ## ===================
    ##                                                                CI_percentile   
    ##   Loading          Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG =~ imag1      0.6306      0.0999    6.3154    0.0000 [ 0.4015; 0.7875 ] 
    ##   IMAG =~ imag2      0.9246      0.0392   23.6053    0.0000 [ 0.8317; 0.9744 ] 
    ##   IMAG =~ imag3      0.9577      0.0275   34.8823    0.0000 [ 0.8868; 0.9904 ] 
    ##   EXPE =~ expe1      0.7525      0.0780    9.6457    0.0000 [ 0.5640; 0.8711 ] 
    ##   EXPE =~ expe2      0.9348      0.0283   33.0717    0.0000 [ 0.8592; 0.9721 ] 
    ##   EXPE =~ expe3      0.7295      0.0694   10.5138    0.0000 [ 0.5752; 0.8558 ] 
    ##   QUAL =~ qual1      0.7861      0.0686   11.4573    0.0000 [ 0.6219; 0.8908 ] 
    ##   QUAL =~ qual2      0.9244      0.0225   41.1025    0.0000 [ 0.8682; 0.9581 ] 
    ##   QUAL =~ qual3      0.7560      0.0625   12.0899    0.0000 [ 0.6180; 0.8585 ] 
    ##   QUAL =~ qual4      0.7632      0.0518   14.7198    0.0000 [ 0.6585; 0.8530 ] 
    ##   QUAL =~ qual5      0.7834      0.0474   16.5204    0.0000 [ 0.6765; 0.8582 ] 
    ##   VAL =~ val1        0.9518      0.0221   43.0757    0.0000 [ 0.8988; 0.9847 ] 
    ##   VAL =~ val2        0.8056      0.0654   12.3119    0.0000 [ 0.6445; 0.8972 ] 
    ##   VAL =~ val3        0.6763      0.0717    9.4344    0.0000 [ 0.5240; 0.7967 ] 
    ##   SAT =~ sat1        0.9243      0.0225   41.1617    0.0000 [ 0.8755; 0.9637 ] 
    ##   SAT =~ sat2        0.8813      0.0293   30.0594    0.0000 [ 0.8151; 0.9295 ] 
    ##   SAT =~ sat3        0.7127      0.0507   14.0669    0.0000 [ 0.6082; 0.8111 ] 
    ##   SAT =~ sat4        0.7756      0.0508   15.2712    0.0000 [ 0.6676; 0.8652 ] 
    ##   LOY =~ loy1        0.9097      0.0517   17.5924    0.0000 [ 0.7950; 0.9898 ] 
    ##   LOY =~ loy2        0.5775      0.0802    7.2046    0.0000 [ 0.4146; 0.7299 ] 
    ##   LOY =~ loy3        0.9043      0.0429   21.0974    0.0000 [ 0.8086; 0.9807 ] 
    ##   LOY =~ loy4        0.4917      0.0953    5.1625    0.0000 [ 0.3221; 0.6884 ] 
    ## 
    ## Estimated weights:
    ## ==================
    ##                                                                CI_percentile   
    ##   Weight           Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG <~ imag1      0.0156      0.1148    0.1363    0.8916 [-0.2033; 0.2368 ] 
    ##   IMAG <~ imag2      0.4473      0.1468    3.0467    0.0023 [ 0.1494; 0.6970 ] 
    ##   IMAG <~ imag3      0.6020      0.1361    4.4220    0.0000 [ 0.3324; 0.8500 ] 
    ##   EXPE <~ expe1      0.2946      0.1175    2.5071    0.0122 [ 0.0611; 0.5277 ] 
    ##   EXPE <~ expe2      0.6473      0.0831    7.7910    0.0000 [ 0.4624; 0.7960 ] 
    ##   EXPE <~ expe3      0.2374      0.0903    2.6295    0.0086 [ 0.0684; 0.4221 ] 
    ##   QUAL <~ qual1      0.2370      0.0913    2.5975    0.0094 [ 0.0680; 0.4104 ] 
    ##   QUAL <~ qual2      0.4712      0.0761    6.1940    0.0000 [ 0.2929; 0.6017 ] 
    ##   QUAL <~ qual3      0.1831      0.0781    2.3427    0.0191 [ 0.0180; 0.3261 ] 
    ##   QUAL <~ qual4      0.1037      0.0553    1.8756    0.0607 [-0.0002; 0.2217 ] 
    ##   QUAL <~ qual5      0.2049      0.0639    3.2051    0.0014 [ 0.0722; 0.3234 ] 
    ##   VAL <~ val1        0.7163      0.0936    7.6540    0.0000 [ 0.5283; 0.8944 ] 
    ##   VAL <~ val2        0.2202      0.0935    2.3548    0.0185 [ 0.0471; 0.3835 ] 
    ##   VAL <~ val3        0.2082      0.0583    3.5714    0.0004 [ 0.0906; 0.3171 ] 
    ##   SAT <~ sat1        0.3209      0.0156   20.5427    0.0000 [ 0.2934; 0.3572 ] 
    ##   SAT <~ sat2        0.3059      0.0131   23.2739    0.0000 [ 0.2846; 0.3342 ] 
    ##   SAT <~ sat3        0.2474      0.0111   22.2428    0.0000 [ 0.2260; 0.2698 ] 
    ##   SAT <~ sat4        0.2692      0.0117   23.0572    0.0000 [ 0.2456; 0.2898 ] 
    ##   LOY <~ loy1        0.3834      0.0251   15.2717    0.0000 [ 0.3321; 0.4262 ] 
    ##   LOY <~ loy2        0.2434      0.0283    8.6166    0.0000 [ 0.1841; 0.2891 ] 
    ##   LOY <~ loy3        0.3812      0.0264   14.4438    0.0000 [ 0.3270; 0.4346 ] 
    ##   LOY <~ loy4        0.2073      0.0360    5.7586    0.0000 [ 0.1368; 0.2782 ] 
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##                                                                 CI_percentile   
    ##   Correlation       Estimate  Std. error   t-stat.   p-value         95%        
    ##   imag1 ~~ imag2      0.6437      0.0639   10.0670    0.0000 [ 0.5209; 0.7512 ] 
    ##   imag1 ~~ imag3      0.5433      0.0697    7.7919    0.0000 [ 0.4110; 0.6684 ] 
    ##   imag2 ~~ imag3      0.7761      0.0365   21.2424    0.0000 [ 0.7008; 0.8418 ] 
    ##   expe1 ~~ expe2      0.5353      0.0639    8.3798    0.0000 [ 0.3984; 0.6467 ] 
    ##   expe1 ~~ expe3      0.4694      0.0613    7.6528    0.0000 [ 0.3509; 0.5889 ] 
    ##   expe2 ~~ expe3      0.5467      0.0594    9.2079    0.0000 [ 0.4327; 0.6532 ] 
    ##   qual1 ~~ qual2      0.6053      0.0601   10.0717    0.0000 [ 0.4813; 0.7119 ] 
    ##   qual1 ~~ qual3      0.5406      0.0609    8.8770    0.0000 [ 0.4216; 0.6483 ] 
    ##   qual1 ~~ qual4      0.5662      0.0698    8.1170    0.0000 [ 0.4296; 0.6940 ] 
    ##   qual1 ~~ qual5      0.5180      0.0690    7.5130    0.0000 [ 0.3906; 0.6505 ] 
    ##   qual2 ~~ qual3      0.6187      0.0572   10.8188    0.0000 [ 0.5116; 0.7317 ] 
    ##   qual2 ~~ qual4      0.6517      0.0633   10.3027    0.0000 [ 0.5196; 0.7599 ] 
    ##   qual2 ~~ qual5      0.6291      0.0566   11.1109    0.0000 [ 0.5200; 0.7383 ] 
    ##   qual3 ~~ qual4      0.4752      0.0611    7.7731    0.0000 [ 0.3589; 0.5885 ] 
    ##   qual3 ~~ qual5      0.5074      0.0616    8.2395    0.0000 [ 0.3961; 0.6296 ] 
    ##   qual4 ~~ qual5      0.6402      0.0578   11.0709    0.0000 [ 0.5145; 0.7436 ] 
    ##   val1 ~~ val2        0.6344      0.0540   11.7536    0.0000 [ 0.5161; 0.7265 ] 
    ##   val1 ~~ val3        0.4602      0.0679    6.7759    0.0000 [ 0.3270; 0.5828 ] 
    ##   val2 ~~ val3        0.6288      0.0649    9.6855    0.0000 [ 0.4988; 0.7504 ] 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##                                                               CI_percentile   
    ##   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG       0.4714      0.0643    7.3304    0.0000 [ 0.3478; 0.5937 ] 
    ##   QUAL ~ IMAG       0.3933      0.0593    6.6272    0.0000 [ 0.2837; 0.5071 ] 
    ##   QUAL ~ EXPE       0.8344      0.0230   36.3520    0.0000 [ 0.7839; 0.8747 ] 
    ##   VAL ~ IMAG        0.2974      0.0595    4.9962    0.0000 [ 0.1919; 0.4245 ] 
    ##   VAL ~ EXPE        0.6309      0.0511   12.3516    0.0000 [ 0.5326; 0.7351 ] 
    ##   VAL ~ QUAL        0.7013      0.0807    8.6869    0.0000 [ 0.5286; 0.8452 ] 
    ##   SAT ~ IMAG        0.4807      0.0669    7.1871    0.0000 [ 0.3531; 0.6151 ] 
    ##   SAT ~ EXPE        0.5001      0.0598    8.3606    0.0000 [ 0.3751; 0.6134 ] 
    ##   SAT ~ QUAL        0.5911      0.0901    6.5587    0.0000 [ 0.3993; 0.7669 ] 
    ##   SAT ~ VAL         0.5270      0.0893    5.8988    0.0000 [ 0.3312; 0.6753 ] 
    ##   LOY ~ IMAG        0.4840      0.0657    7.3680    0.0000 [ 0.3555; 0.6246 ] 
    ##   LOY ~ EXPE        0.3142      0.0553    5.6808    0.0000 [ 0.2044; 0.4287 ] 
    ##   LOY ~ QUAL        0.3714      0.0819    4.5371    0.0000 [ 0.2196; 0.5416 ] 
    ##   LOY ~ VAL         0.3311      0.0745    4.4448    0.0000 [ 0.1762; 0.4586 ] 
    ##   LOY ~ SAT         0.6283      0.0824    7.6245    0.0000 [ 0.4449; 0.7869 ] 
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##                                                                  CI_percentile   
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   QUAL ~ IMAG          0.3933      0.0593    6.6272    0.0000 [ 0.2837; 0.5071 ] 
    ##   VAL ~ IMAG           0.2974      0.0595    4.9962    0.0000 [ 0.1919; 0.4245 ] 
    ##   VAL ~ EXPE           0.5852      0.0700    8.3551    0.0000 [ 0.4344; 0.7130 ] 
    ##   SAT ~ IMAG           0.2357      0.0479    4.9239    0.0000 [ 0.1493; 0.3394 ] 
    ##   SAT ~ EXPE           0.5173      0.0688    7.5193    0.0000 [ 0.3900; 0.6627 ] 
    ##   SAT ~ QUAL           0.3696      0.0642    5.7537    0.0000 [ 0.2425; 0.4958 ] 
    ##   LOY ~ IMAG           0.3020      0.0581    5.1978    0.0000 [ 0.2007; 0.4292 ] 
    ##   LOY ~ EXPE           0.3142      0.0553    5.6808    0.0000 [ 0.2044; 0.4287 ] 
    ##   LOY ~ QUAL           0.3714      0.0819    4.5371    0.0000 [ 0.2196; 0.5416 ] 
    ##   LOY ~ VAL            0.3311      0.0745    4.4448    0.0000 [ 0.1762; 0.4586 ] 
    ## ________________________________________________________________________________

Several bootstrap-based confidence intervals are implemented, see
`?infer()`:

``` r
infer(b1, .quantity = c("CI_standard_z", "CI_percentile")) # no print method yet
```

Both bootstrap and jackknife resampling support platform-independent
multiprocessing as well as setting random seeds via the [future
framework](https://github.com/futureverse/future/). For multiprocessing
simply set `.eval_plan = "multisession"` in which case the maximum
number of available cores is used if not on Windows. On Windows as many
separate R instances are opened in the background as there are cores
available instead. Note that this naturally has some overhead so for a
small number of resamples multiprocessing will not always be faster
compared to sequential (single core) processing (the default). Seeds are
set via the `.seed` argument.

``` r
b <- csem(
  .data            = satisfaction,
  .model           = model, 
  .resample_method = "bootstrap",
  .R               = 999,
  .seed            = 98234,
  .eval_plan       = "multisession")
```
