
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
    ##  dG                      0.6493      0.3218  
    ##  SRMR                    0.0940      0.0514  
    ##  dL                      2.2340      0.6690  
    ##  dML                     2.9219      1.6209  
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
    ##  Out of 499 bootstrap replications 469 are admissible.
    ##  See ?verify() for what constitutes an inadmissible result.
    ## 
    ##  The seed used was: -1638828561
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
    ##   expe1         1.4482         1.5972       1.8989         2.1094       0.0595
    ##   expe2         1.4099         1.5109       1.9265         2.0493       0.2053
    ##   expe3         1.6334         1.7539       2.1275         2.2407       0.1257
    ##   qual1         1.4802         1.5761       1.9283         2.0882       0.1153
    ##   qual2         1.5757         1.5545       2.0334         2.0723       0.2186
    ##   qual3         1.7296         1.7416       2.2234         2.2860       0.1190
    ##   qual4         1.2404         1.2159       1.6097         1.6749       0.2201
    ##   qual5         1.5031         1.5216       1.9334         1.9675       0.1970
    ##   val1          1.4430         1.3640       1.8696         1.7622       0.2491
    ##   val2          1.2255         1.2189       1.6483         1.7169       0.1753
    ##   val3          1.4839         1.3927       1.9735         1.9387       0.1466
    ##   sat1          1.2410         1.2230       1.6415         1.6147       0.3410
    ##   sat2          1.2333         1.2056       1.6424         1.6368       0.3075
    ##   sat3          1.3321         1.2896       1.6637         1.7281       0.2149
    ##   sat4          1.3202         1.2686       1.6682         1.6430       0.2770
    ##   loy1          1.6880         1.6676       2.2348         2.2425       0.2661
    ##   loy2          1.4843         1.4880       1.9078         1.9842       0.1315
    ##   loy3          1.7022         1.6836       2.2842         2.2947       0.2648
    ##   loy4          1.6925         1.6938       2.1812         2.3311       0.0834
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
    ##  Number of admissible results       = 485
    ##  Approach to handle inadmissibles   = "drop"
    ##  Sign change option                 = "none"
    ##  Random seed                        = 426363589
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
    ##   EXPE ~ IMAG      0.4714      0.0640    7.3620    0.0000 [ 0.3383; 0.5913 ] 
    ##   QUAL ~ EXPE      0.8344      0.0229   36.4077    0.0000 [ 0.7803; 0.8718 ] 
    ##   VAL ~ EXPE       0.0457      0.0856    0.5343    0.5931 [-0.1247; 0.2148 ] 
    ##   VAL ~ QUAL       0.7013      0.0802    8.7444    0.0000 [ 0.5470; 0.8592 ] 
    ##   SAT ~ IMAG       0.2450      0.0571    4.2889    0.0000 [ 0.1399; 0.3511 ] 
    ##   SAT ~ EXPE      -0.0172      0.0682   -0.2526    0.8006 [-0.1506; 0.1095 ] 
    ##   SAT ~ QUAL       0.2215      0.1019    2.1745    0.0297 [ 0.0484; 0.4372 ] 
    ##   SAT ~ VAL        0.5270      0.0876    6.0137    0.0000 [ 0.3386; 0.6892 ] 
    ##   LOY ~ IMAG       0.1819      0.0761    2.3918    0.0168 [ 0.0404; 0.3383 ] 
    ##   LOY ~ SAT        0.6283      0.0786    7.9968    0.0000 [ 0.4738; 0.7892 ] 
    ## 
    ## Estimated loadings:
    ## ===================
    ##                                                                CI_percentile   
    ##   Loading          Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG =~ imag1      0.6306      0.1054    5.9858    0.0000 [ 0.4088; 0.8045 ] 
    ##   IMAG =~ imag2      0.9246      0.0461   20.0576    0.0000 [ 0.8087; 0.9803 ] 
    ##   IMAG =~ imag3      0.9577      0.0288   33.2721    0.0000 [ 0.8870; 0.9924 ] 
    ##   EXPE =~ expe1      0.7525      0.0847    8.8842    0.0000 [ 0.5309; 0.8770 ] 
    ##   EXPE =~ expe2      0.9348      0.0289   32.3195    0.0000 [ 0.8585; 0.9726 ] 
    ##   EXPE =~ expe3      0.7295      0.0686   10.6381    0.0000 [ 0.5635; 0.8396 ] 
    ##   QUAL =~ qual1      0.7861      0.0754   10.4238    0.0000 [ 0.5914; 0.8955 ] 
    ##   QUAL =~ qual2      0.9244      0.0235   39.4099    0.0000 [ 0.8655; 0.9562 ] 
    ##   QUAL =~ qual3      0.7560      0.0600   12.5946    0.0000 [ 0.6200; 0.8573 ] 
    ##   QUAL =~ qual4      0.7632      0.0548   13.9305    0.0000 [ 0.6367; 0.8566 ] 
    ##   QUAL =~ qual5      0.7834      0.0480   16.3330    0.0000 [ 0.6833; 0.8642 ] 
    ##   VAL =~ val1        0.9518      0.0235   40.4546    0.0000 [ 0.8928; 0.9861 ] 
    ##   VAL =~ val2        0.8056      0.0660   12.2074    0.0000 [ 0.6586; 0.9100 ] 
    ##   VAL =~ val3        0.6763      0.0684    9.8856    0.0000 [ 0.5349; 0.8027 ] 
    ##   SAT =~ sat1        0.9243      0.0214   43.2238    0.0000 [ 0.8804; 0.9645 ] 
    ##   SAT =~ sat2        0.8813      0.0289   30.4588    0.0000 [ 0.8206; 0.9260 ] 
    ##   SAT =~ sat3        0.7127      0.0534   13.3552    0.0000 [ 0.5941; 0.8064 ] 
    ##   SAT =~ sat4        0.7756      0.0501   15.4761    0.0000 [ 0.6640; 0.8596 ] 
    ##   LOY =~ loy1        0.9097      0.0491   18.5275    0.0000 [ 0.8000; 0.9822 ] 
    ##   LOY =~ loy2        0.5775      0.0833    6.9343    0.0000 [ 0.3820; 0.7243 ] 
    ##   LOY =~ loy3        0.9043      0.0417   21.6754    0.0000 [ 0.8107; 0.9717 ] 
    ##   LOY =~ loy4        0.4917      0.0997    4.9339    0.0000 [ 0.2929; 0.6691 ] 
    ## 
    ## Estimated weights:
    ## ==================
    ##                                                                CI_percentile   
    ##   Weight           Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG <~ imag1      0.0156      0.1188    0.1317    0.8952 [-0.2155; 0.2563 ] 
    ##   IMAG <~ imag2      0.4473      0.1590    2.8139    0.0049 [ 0.1463; 0.7450 ] 
    ##   IMAG <~ imag3      0.6020      0.1524    3.9505    0.0001 [ 0.2756; 0.8612 ] 
    ##   EXPE <~ expe1      0.2946      0.1260    2.3383    0.0194 [ 0.0249; 0.5289 ] 
    ##   EXPE <~ expe2      0.6473      0.0846    7.6527    0.0000 [ 0.4556; 0.7944 ] 
    ##   EXPE <~ expe3      0.2374      0.0897    2.6471    0.0081 [ 0.0613; 0.4056 ] 
    ##   QUAL <~ qual1      0.2370      0.0966    2.4550    0.0141 [ 0.0513; 0.4369 ] 
    ##   QUAL <~ qual2      0.4712      0.0783    6.0216    0.0000 [ 0.3061; 0.6087 ] 
    ##   QUAL <~ qual3      0.1831      0.0814    2.2492    0.0245 [ 0.0235; 0.3391 ] 
    ##   QUAL <~ qual4      0.1037      0.0614    1.6881    0.0914 [-0.0015; 0.2432 ] 
    ##   QUAL <~ qual5      0.2049      0.0629    3.2584    0.0011 [ 0.0795; 0.3247 ] 
    ##   VAL <~ val1        0.7163      0.0970    7.3822    0.0000 [ 0.5171; 0.8793 ] 
    ##   VAL <~ val2        0.2202      0.0955    2.3060    0.0211 [ 0.0581; 0.4223 ] 
    ##   VAL <~ val3        0.2082      0.0573    3.6313    0.0003 [ 0.1041; 0.3388 ] 
    ##   SAT <~ sat1        0.3209      0.0153   20.9209    0.0000 [ 0.2949; 0.3545 ] 
    ##   SAT <~ sat2        0.3059      0.0138   22.1642    0.0000 [ 0.2821; 0.3367 ] 
    ##   SAT <~ sat3        0.2474      0.0115   21.5360    0.0000 [ 0.2231; 0.2679 ] 
    ##   SAT <~ sat4        0.2692      0.0121   22.2899    0.0000 [ 0.2473; 0.2936 ] 
    ##   LOY <~ loy1        0.3834      0.0261   14.7082    0.0000 [ 0.3347; 0.4348 ] 
    ##   LOY <~ loy2        0.2434      0.0298    8.1602    0.0000 [ 0.1730; 0.2948 ] 
    ##   LOY <~ loy3        0.3812      0.0269   14.1797    0.0000 [ 0.3333; 0.4378 ] 
    ##   LOY <~ loy4        0.2073      0.0370    5.6034    0.0000 [ 0.1308; 0.2699 ] 
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##                                                                 CI_percentile   
    ##   Correlation       Estimate  Std. error   t-stat.   p-value         95%        
    ##   imag1 ~~ imag2      0.6437      0.0673    9.5703    0.0000 [ 0.5002; 0.7623 ] 
    ##   imag1 ~~ imag3      0.5433      0.0714    7.6087    0.0000 [ 0.3858; 0.6592 ] 
    ##   imag2 ~~ imag3      0.7761      0.0411   18.9000    0.0000 [ 0.6844; 0.8414 ] 
    ##   expe1 ~~ expe2      0.5353      0.0593    9.0256    0.0000 [ 0.4092; 0.6346 ] 
    ##   expe1 ~~ expe3      0.4694      0.0629    7.4575    0.0000 [ 0.3347; 0.5874 ] 
    ##   expe2 ~~ expe3      0.5467      0.0562    9.7259    0.0000 [ 0.4279; 0.6488 ] 
    ##   qual1 ~~ qual2      0.6053      0.0604   10.0141    0.0000 [ 0.4694; 0.7092 ] 
    ##   qual1 ~~ qual3      0.5406      0.0611    8.8502    0.0000 [ 0.4041; 0.6459 ] 
    ##   qual1 ~~ qual4      0.5662      0.0718    7.8902    0.0000 [ 0.4014; 0.6894 ] 
    ##   qual1 ~~ qual5      0.5180      0.0713    7.2663    0.0000 [ 0.3656; 0.6442 ] 
    ##   qual2 ~~ qual3      0.6187      0.0557   11.1068    0.0000 [ 0.5039; 0.7195 ] 
    ##   qual2 ~~ qual4      0.6517      0.0639   10.2002    0.0000 [ 0.5137; 0.7627 ] 
    ##   qual2 ~~ qual5      0.6291      0.0584   10.7663    0.0000 [ 0.5063; 0.7282 ] 
    ##   qual3 ~~ qual4      0.4752      0.0628    7.5712    0.0000 [ 0.3433; 0.5820 ] 
    ##   qual3 ~~ qual5      0.5074      0.0596    8.5143    0.0000 [ 0.3918; 0.6222 ] 
    ##   qual4 ~~ qual5      0.6402      0.0559   11.4619    0.0000 [ 0.5121; 0.7299 ] 
    ##   val1 ~~ val2        0.6344      0.0547   11.5955    0.0000 [ 0.5148; 0.7355 ] 
    ##   val1 ~~ val3        0.4602      0.0664    6.9342    0.0000 [ 0.3384; 0.5845 ] 
    ##   val2 ~~ val3        0.6288      0.0607   10.3678    0.0000 [ 0.5070; 0.7395 ] 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##                                                               CI_percentile   
    ##   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG       0.4714      0.0640    7.3620    0.0000 [ 0.3383; 0.5913 ] 
    ##   QUAL ~ IMAG       0.3933      0.0587    6.7021    0.0000 [ 0.2696; 0.5028 ] 
    ##   QUAL ~ EXPE       0.8344      0.0229   36.4077    0.0000 [ 0.7803; 0.8718 ] 
    ##   VAL ~ IMAG        0.2974      0.0586    5.0745    0.0000 [ 0.1835; 0.4159 ] 
    ##   VAL ~ EXPE        0.6309      0.0495   12.7392    0.0000 [ 0.5222; 0.7168 ] 
    ##   VAL ~ QUAL        0.7013      0.0802    8.7444    0.0000 [ 0.5470; 0.8592 ] 
    ##   SAT ~ IMAG        0.4807      0.0671    7.1603    0.0000 [ 0.3478; 0.6083 ] 
    ##   SAT ~ EXPE        0.5001      0.0579    8.6416    0.0000 [ 0.3872; 0.6103 ] 
    ##   SAT ~ QUAL        0.5911      0.0901    6.5580    0.0000 [ 0.4211; 0.7707 ] 
    ##   SAT ~ VAL         0.5270      0.0876    6.0137    0.0000 [ 0.3386; 0.6892 ] 
    ##   LOY ~ IMAG        0.4840      0.0622    7.7760    0.0000 [ 0.3636; 0.6094 ] 
    ##   LOY ~ EXPE        0.3142      0.0542    5.7971    0.0000 [ 0.2161; 0.4131 ] 
    ##   LOY ~ QUAL        0.3714      0.0779    4.7688    0.0000 [ 0.2375; 0.5379 ] 
    ##   LOY ~ VAL         0.3311      0.0732    4.5243    0.0000 [ 0.1863; 0.4864 ] 
    ##   LOY ~ SAT         0.6283      0.0786    7.9968    0.0000 [ 0.4738; 0.7892 ] 
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##                                                                  CI_percentile   
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   QUAL ~ IMAG          0.3933      0.0587    6.7021    0.0000 [ 0.2696; 0.5028 ] 
    ##   VAL ~ IMAG           0.2974      0.0586    5.0745    0.0000 [ 0.1835; 0.4159 ] 
    ##   VAL ~ EXPE           0.5852      0.0685    8.5403    0.0000 [ 0.4606; 0.7270 ] 
    ##   SAT ~ IMAG           0.2357      0.0467    5.0431    0.0000 [ 0.1452; 0.3295 ] 
    ##   SAT ~ EXPE           0.5173      0.0656    7.8912    0.0000 [ 0.3963; 0.6516 ] 
    ##   SAT ~ QUAL           0.3696      0.0630    5.8703    0.0000 [ 0.2461; 0.4914 ] 
    ##   LOY ~ IMAG           0.3020      0.0571    5.2857    0.0000 [ 0.1998; 0.4206 ] 
    ##   LOY ~ EXPE           0.3142      0.0542    5.7971    0.0000 [ 0.2161; 0.4131 ] 
    ##   LOY ~ QUAL           0.3714      0.0779    4.7688    0.0000 [ 0.2375; 0.5379 ] 
    ##   LOY ~ VAL            0.3311      0.0732    4.5243    0.0000 [ 0.1863; 0.4864 ] 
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
