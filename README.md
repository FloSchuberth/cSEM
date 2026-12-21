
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

- Revision of `testMICOM()`. Results can differ from cSEM 0.7.1:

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

- Fix bug in PLS-PM estimation of non-linear models involing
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
    ##  dG                      0.6493      0.3186  
    ##  SRMR                    0.0940      0.0530  
    ##  dL                      2.2340      0.7116  
    ##  dML                     2.9219      1.6188  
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
    ##  Out of 499 bootstrap replications 476 are admissible.
    ##  See ?verify() for what constitutes an inadmissible result.
    ## 
    ##  The seed used was: -517638535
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
    ##   expe1         1.4517         1.5951       1.8997         2.1032       0.0630
    ##   expe2         1.4188         1.4974       1.9386         2.0333       0.2046
    ##   expe3         1.6294         1.7468       2.1219         2.2315       0.1263
    ##   qual1         1.4765         1.5559       1.9245         2.0552       0.1202
    ##   qual2         1.5800         1.5475       2.0374         2.0596       0.2183
    ##   qual3         1.7367         1.7558       2.2282         2.3024       0.1192
    ##   qual4         1.2318         1.1974       1.5962         1.6338       0.2323
    ##   qual5         1.5121         1.5156       1.9379         1.9550       0.1971
    ##   val1          1.4418         1.3723       1.8650         1.7815       0.2521
    ##   val2          1.2302         1.2225       1.6503         1.7196       0.1722
    ##   val3          1.4819         1.3910       1.9701         1.9364       0.1493
    ##   sat1          1.2569         1.2367       1.6504         1.6290       0.3359
    ##   sat2          1.2436         1.2128       1.6494         1.6389       0.3051
    ##   sat3          1.3409         1.2931       1.6755         1.7248       0.2079
    ##   sat4          1.3181         1.2628       1.6692         1.6375       0.2749
    ##   loy1          1.6937         1.6560       2.2362         2.2207       0.2662
    ##   loy2          1.4826         1.4869       1.9095         1.9855       0.1312
    ##   loy3          1.7117         1.6666       2.2832         2.2605       0.2664
    ##   loy4          1.6846         1.6768       2.1686         2.2892       0.0907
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
    ##  Random seed                        = -1961395491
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
    ##   EXPE ~ IMAG      0.4714      0.0663    7.1066    0.0000 [ 0.3443; 0.6036 ] 
    ##   QUAL ~ EXPE      0.8344      0.0226   36.9691    0.0000 [ 0.7865; 0.8752 ] 
    ##   VAL ~ EXPE       0.0457      0.0853    0.5360    0.5919 [-0.1112; 0.2282 ] 
    ##   VAL ~ QUAL       0.7013      0.0809    8.6656    0.0000 [ 0.5334; 0.8514 ] 
    ##   SAT ~ IMAG       0.2450      0.0547    4.4783    0.0000 [ 0.1421; 0.3508 ] 
    ##   SAT ~ EXPE      -0.0172      0.0675   -0.2552    0.7986 [-0.1489; 0.1223 ] 
    ##   SAT ~ QUAL       0.2215      0.1036    2.1394    0.0324 [ 0.0191; 0.4369 ] 
    ##   SAT ~ VAL        0.5270      0.0876    6.0174    0.0000 [ 0.3614; 0.6905 ] 
    ##   LOY ~ IMAG       0.1819      0.0795    2.2894    0.0221 [ 0.0239; 0.3383 ] 
    ##   LOY ~ SAT        0.6283      0.0804    7.8162    0.0000 [ 0.4716; 0.7859 ] 
    ## 
    ## Estimated loadings:
    ## ===================
    ##                                                                CI_percentile   
    ##   Loading          Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG =~ imag1      0.6306      0.0978    6.4450    0.0000 [ 0.4313; 0.7924 ] 
    ##   IMAG =~ imag2      0.9246      0.0396   23.3658    0.0000 [ 0.8142; 0.9748 ] 
    ##   IMAG =~ imag3      0.9577      0.0304   31.4645    0.0000 [ 0.8764; 0.9924 ] 
    ##   EXPE =~ expe1      0.7525      0.0793    9.4899    0.0000 [ 0.5661; 0.8818 ] 
    ##   EXPE =~ expe2      0.9348      0.0294   31.8115    0.0000 [ 0.8614; 0.9746 ] 
    ##   EXPE =~ expe3      0.7295      0.0683   10.6869    0.0000 [ 0.5643; 0.8390 ] 
    ##   QUAL =~ qual1      0.7861      0.0682   11.5308    0.0000 [ 0.6430; 0.8931 ] 
    ##   QUAL =~ qual2      0.9244      0.0234   39.5682    0.0000 [ 0.8629; 0.9574 ] 
    ##   QUAL =~ qual3      0.7560      0.0583   12.9649    0.0000 [ 0.6303; 0.8550 ] 
    ##   QUAL =~ qual4      0.7632      0.0550   13.8856    0.0000 [ 0.6411; 0.8626 ] 
    ##   QUAL =~ qual5      0.7834      0.0494   15.8691    0.0000 [ 0.6739; 0.8603 ] 
    ##   VAL =~ val1        0.9518      0.0225   42.2343    0.0000 [ 0.8971; 0.9833 ] 
    ##   VAL =~ val2        0.8056      0.0644   12.5000    0.0000 [ 0.6698; 0.9026 ] 
    ##   VAL =~ val3        0.6763      0.0697    9.6990    0.0000 [ 0.5295; 0.8026 ] 
    ##   SAT =~ sat1        0.9243      0.0235   39.3900    0.0000 [ 0.8766; 0.9653 ] 
    ##   SAT =~ sat2        0.8813      0.0279   31.6162    0.0000 [ 0.8185; 0.9284 ] 
    ##   SAT =~ sat3        0.7127      0.0539   13.2237    0.0000 [ 0.6020; 0.8097 ] 
    ##   SAT =~ sat4        0.7756      0.0509   15.2442    0.0000 [ 0.6629; 0.8604 ] 
    ##   LOY =~ loy1        0.9097      0.0485   18.7527    0.0000 [ 0.7930; 0.9883 ] 
    ##   LOY =~ loy2        0.5775      0.0859    6.7232    0.0000 [ 0.3941; 0.7276 ] 
    ##   LOY =~ loy3        0.9043      0.0420   21.5542    0.0000 [ 0.8201; 0.9817 ] 
    ##   LOY =~ loy4        0.4917      0.0973    5.0541    0.0000 [ 0.3019; 0.6829 ] 
    ## 
    ## Estimated weights:
    ## ==================
    ##                                                                CI_percentile   
    ##   Weight           Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG <~ imag1      0.0156      0.1158    0.1350    0.8926 [-0.1962; 0.2226 ] 
    ##   IMAG <~ imag2      0.4473      0.1545    2.8957    0.0038 [ 0.1319; 0.7361 ] 
    ##   IMAG <~ imag3      0.6020      0.1409    4.2727    0.0000 [ 0.3046; 0.8639 ] 
    ##   EXPE <~ expe1      0.2946      0.1170    2.5174    0.0118 [ 0.0667; 0.5221 ] 
    ##   EXPE <~ expe2      0.6473      0.0897    7.2188    0.0000 [ 0.4541; 0.8043 ] 
    ##   EXPE <~ expe3      0.2374      0.0921    2.5775    0.0100 [ 0.0499; 0.4149 ] 
    ##   QUAL <~ qual1      0.2370      0.0925    2.5623    0.0104 [ 0.0757; 0.4312 ] 
    ##   QUAL <~ qual2      0.4712      0.0807    5.8408    0.0000 [ 0.3025; 0.6105 ] 
    ##   QUAL <~ qual3      0.1831      0.0784    2.3363    0.0195 [ 0.0186; 0.3453 ] 
    ##   QUAL <~ qual4      0.1037      0.0600    1.7298    0.0837 [-0.0024; 0.2208 ] 
    ##   QUAL <~ qual5      0.2049      0.0605    3.3880    0.0007 [ 0.0679; 0.3080 ] 
    ##   VAL <~ val1        0.7163      0.0919    7.7949    0.0000 [ 0.5309; 0.8688 ] 
    ##   VAL <~ val2        0.2202      0.0909    2.4236    0.0154 [ 0.0660; 0.4056 ] 
    ##   VAL <~ val3        0.2082      0.0598    3.4806    0.0005 [ 0.1012; 0.3285 ] 
    ##   SAT <~ sat1        0.3209      0.0158   20.2918    0.0000 [ 0.2956; 0.3580 ] 
    ##   SAT <~ sat2        0.3059      0.0141   21.7451    0.0000 [ 0.2839; 0.3365 ] 
    ##   SAT <~ sat3        0.2474      0.0113   21.8060    0.0000 [ 0.2240; 0.2689 ] 
    ##   SAT <~ sat4        0.2692      0.0122   22.0550    0.0000 [ 0.2450; 0.2918 ] 
    ##   LOY <~ loy1        0.3834      0.0260   14.7619    0.0000 [ 0.3321; 0.4362 ] 
    ##   LOY <~ loy2        0.2434      0.0303    8.0236    0.0000 [ 0.1759; 0.2928 ] 
    ##   LOY <~ loy3        0.3812      0.0273   13.9672    0.0000 [ 0.3349; 0.4337 ] 
    ##   LOY <~ loy4        0.2073      0.0361    5.7430    0.0000 [ 0.1345; 0.2734 ] 
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##                                                                 CI_percentile   
    ##   Correlation       Estimate  Std. error   t-stat.   p-value         95%        
    ##   imag1 ~~ imag2      0.6437      0.0605   10.6355    0.0000 [ 0.5233; 0.7535 ] 
    ##   imag1 ~~ imag3      0.5433      0.0694    7.8267    0.0000 [ 0.4068; 0.6672 ] 
    ##   imag2 ~~ imag3      0.7761      0.0400   19.3984    0.0000 [ 0.6935; 0.8430 ] 
    ##   expe1 ~~ expe2      0.5353      0.0596    8.9882    0.0000 [ 0.4196; 0.6413 ] 
    ##   expe1 ~~ expe3      0.4694      0.0616    7.6247    0.0000 [ 0.3315; 0.5842 ] 
    ##   expe2 ~~ expe3      0.5467      0.0602    9.0806    0.0000 [ 0.4220; 0.6565 ] 
    ##   qual1 ~~ qual2      0.6053      0.0556   10.8869    0.0000 [ 0.4931; 0.6995 ] 
    ##   qual1 ~~ qual3      0.5406      0.0552    9.7998    0.0000 [ 0.4285; 0.6453 ] 
    ##   qual1 ~~ qual4      0.5662      0.0711    7.9686    0.0000 [ 0.4251; 0.6881 ] 
    ##   qual1 ~~ qual5      0.5180      0.0737    7.0290    0.0000 [ 0.3564; 0.6386 ] 
    ##   qual2 ~~ qual3      0.6187      0.0543   11.3918    0.0000 [ 0.5046; 0.7194 ] 
    ##   qual2 ~~ qual4      0.6517      0.0641   10.1743    0.0000 [ 0.5250; 0.7653 ] 
    ##   qual2 ~~ qual5      0.6291      0.0602   10.4513    0.0000 [ 0.5069; 0.7363 ] 
    ##   qual3 ~~ qual4      0.4752      0.0653    7.2719    0.0000 [ 0.3415; 0.5999 ] 
    ##   qual3 ~~ qual5      0.5074      0.0644    7.8820    0.0000 [ 0.3789; 0.6262 ] 
    ##   qual4 ~~ qual5      0.6402      0.0530   12.0682    0.0000 [ 0.5285; 0.7468 ] 
    ##   val1 ~~ val2        0.6344      0.0563   11.2690    0.0000 [ 0.5208; 0.7388 ] 
    ##   val1 ~~ val3        0.4602      0.0678    6.7841    0.0000 [ 0.3317; 0.6006 ] 
    ##   val2 ~~ val3        0.6288      0.0598   10.5222    0.0000 [ 0.5138; 0.7498 ] 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##                                                               CI_percentile   
    ##   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG       0.4714      0.0663    7.1066    0.0000 [ 0.3443; 0.6036 ] 
    ##   QUAL ~ IMAG       0.3933      0.0617    6.3716    0.0000 [ 0.2804; 0.5193 ] 
    ##   QUAL ~ EXPE       0.8344      0.0226   36.9691    0.0000 [ 0.7865; 0.8752 ] 
    ##   VAL ~ IMAG        0.2974      0.0617    4.8213    0.0000 [ 0.1950; 0.4262 ] 
    ##   VAL ~ EXPE        0.6309      0.0519   12.1646    0.0000 [ 0.5269; 0.7291 ] 
    ##   VAL ~ QUAL        0.7013      0.0809    8.6656    0.0000 [ 0.5334; 0.8514 ] 
    ##   SAT ~ IMAG        0.4807      0.0650    7.3897    0.0000 [ 0.3596; 0.6059 ] 
    ##   SAT ~ EXPE        0.5001      0.0608    8.2248    0.0000 [ 0.3734; 0.6089 ] 
    ##   SAT ~ QUAL        0.5911      0.0914    6.4672    0.0000 [ 0.4237; 0.7863 ] 
    ##   SAT ~ VAL         0.5270      0.0876    6.0174    0.0000 [ 0.3614; 0.6905 ] 
    ##   LOY ~ IMAG        0.4840      0.0672    7.2009    0.0000 [ 0.3474; 0.6150 ] 
    ##   LOY ~ EXPE        0.3142      0.0546    5.7579    0.0000 [ 0.2050; 0.4174 ] 
    ##   LOY ~ QUAL        0.3714      0.0806    4.6083    0.0000 [ 0.2174; 0.5437 ] 
    ##   LOY ~ VAL         0.3311      0.0734    4.5102    0.0000 [ 0.1899; 0.4708 ] 
    ##   LOY ~ SAT         0.6283      0.0804    7.8162    0.0000 [ 0.4716; 0.7859 ] 
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##                                                                  CI_percentile   
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   QUAL ~ IMAG          0.3933      0.0617    6.3716    0.0000 [ 0.2804; 0.5193 ] 
    ##   VAL ~ IMAG           0.2974      0.0617    4.8213    0.0000 [ 0.1950; 0.4262 ] 
    ##   VAL ~ EXPE           0.5852      0.0695    8.4151    0.0000 [ 0.4450; 0.7086 ] 
    ##   SAT ~ IMAG           0.2357      0.0493    4.7787    0.0000 [ 0.1470; 0.3340 ] 
    ##   SAT ~ EXPE           0.5173      0.0660    7.8410    0.0000 [ 0.3957; 0.6529 ] 
    ##   SAT ~ QUAL           0.3696      0.0636    5.8095    0.0000 [ 0.2429; 0.4979 ] 
    ##   LOY ~ IMAG           0.3020      0.0549    5.5024    0.0000 [ 0.2030; 0.4146 ] 
    ##   LOY ~ EXPE           0.3142      0.0546    5.7579    0.0000 [ 0.2050; 0.4174 ] 
    ##   LOY ~ QUAL           0.3714      0.0806    4.6083    0.0000 [ 0.2174; 0.5437 ] 
    ##   LOY ~ VAL            0.3311      0.0734    4.5102    0.0000 [ 0.1899; 0.4708 ] 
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
