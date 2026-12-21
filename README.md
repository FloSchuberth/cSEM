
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
    ##  dG                      0.6493      0.3215  
    ##  SRMR                    0.0940      0.0533  
    ##  dL                      2.2340      0.7194  
    ##  dML                     2.9219      1.6262  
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
    ##  Out of 499 bootstrap replications 473 are admissible.
    ##  See ?verify() for what constitutes an inadmissible result.
    ## 
    ##  The seed used was: -402574104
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
    ##   expe1         1.4529         1.5888       1.9033         2.0922       0.0565
    ##   expe2         1.4025         1.4937       1.9195         2.0219       0.2113
    ##   expe3         1.6289         1.7429       2.1247         2.2218       0.1236
    ##   qual1         1.4728         1.5579       1.9244         2.0662       0.1187
    ##   qual2         1.5761         1.5453       2.0329         2.0574       0.2249
    ##   qual3         1.7267         1.7382       2.2188         2.2843       0.1239
    ##   qual4         1.2373         1.1924       1.6028         1.6224       0.2344
    ##   qual5         1.4968         1.5046       1.9264         1.9454       0.2050
    ##   val1          1.4417         1.3690       1.8662         1.7638       0.2494
    ##   val2          1.2223         1.2221       1.6400         1.7192       0.1784
    ##   val3          1.4803         1.3875       1.9719         1.9291       0.1474
    ##   sat1          1.2372         1.2242       1.6309         1.6096       0.3488
    ##   sat2          1.2193         1.1905       1.6256         1.6129       0.3210
    ##   sat3          1.3325         1.2811       1.6644         1.7106       0.2160
    ##   sat4          1.3134         1.2567       1.6628         1.6293       0.2795
    ##   loy1          1.6856         1.6544       2.2232         2.2167       0.2734
    ##   loy2          1.4961         1.4897       1.9252         1.9880       0.1273
    ##   loy3          1.6927         1.6604       2.2653         2.2562       0.2773
    ##   loy4          1.6822         1.6729       2.1693         2.2884       0.0892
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
    ##  Number of admissible results       = 484
    ##  Approach to handle inadmissibles   = "drop"
    ##  Sign change option                 = "none"
    ##  Random seed                        = -21997137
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
    ##   EXPE ~ IMAG      0.4714      0.0679    6.9455    0.0000 [ 0.3363; 0.6049 ] 
    ##   QUAL ~ EXPE      0.8344      0.0243   34.3788    0.0000 [ 0.7789; 0.8753 ] 
    ##   VAL ~ EXPE       0.0457      0.0852    0.5366    0.5915 [-0.1146; 0.2148 ] 
    ##   VAL ~ QUAL       0.7013      0.0830    8.4521    0.0000 [ 0.5345; 0.8664 ] 
    ##   SAT ~ IMAG       0.2450      0.0554    4.4198    0.0000 [ 0.1350; 0.3510 ] 
    ##   SAT ~ EXPE      -0.0172      0.0704   -0.2448    0.8066 [-0.1587; 0.1213 ] 
    ##   SAT ~ QUAL       0.2215      0.1049    2.1125    0.0346 [ 0.0379; 0.4312 ] 
    ##   SAT ~ VAL        0.5270      0.0911    5.7842    0.0000 [ 0.3428; 0.6908 ] 
    ##   LOY ~ IMAG       0.1819      0.0809    2.2494    0.0245 [ 0.0452; 0.3501 ] 
    ##   LOY ~ SAT        0.6283      0.0797    7.8874    0.0000 [ 0.4677; 0.7675 ] 
    ## 
    ## Estimated loadings:
    ## ===================
    ##                                                                CI_percentile   
    ##   Loading          Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG =~ imag1      0.6306      0.1000    6.3086    0.0000 [ 0.4239; 0.8130 ] 
    ##   IMAG =~ imag2      0.9246      0.0408   22.6574    0.0000 [ 0.8319; 0.9773 ] 
    ##   IMAG =~ imag3      0.9577      0.0316   30.2754    0.0000 [ 0.8763; 0.9929 ] 
    ##   EXPE =~ expe1      0.7525      0.0803    9.3745    0.0000 [ 0.5712; 0.8761 ] 
    ##   EXPE =~ expe2      0.9348      0.0282   33.1340    0.0000 [ 0.8638; 0.9725 ] 
    ##   EXPE =~ expe3      0.7295      0.0739    9.8782    0.0000 [ 0.5549; 0.8446 ] 
    ##   QUAL =~ qual1      0.7861      0.0695   11.3049    0.0000 [ 0.6157; 0.8887 ] 
    ##   QUAL =~ qual2      0.9244      0.0221   41.7607    0.0000 [ 0.8729; 0.9608 ] 
    ##   QUAL =~ qual3      0.7560      0.0610   12.3920    0.0000 [ 0.6149; 0.8447 ] 
    ##   QUAL =~ qual4      0.7632      0.0554   13.7671    0.0000 [ 0.6364; 0.8568 ] 
    ##   QUAL =~ qual5      0.7834      0.0487   16.0797    0.0000 [ 0.6784; 0.8636 ] 
    ##   VAL =~ val1        0.9518      0.0229   41.5833    0.0000 [ 0.8952; 0.9819 ] 
    ##   VAL =~ val2        0.8056      0.0654   12.3197    0.0000 [ 0.6590; 0.9138 ] 
    ##   VAL =~ val3        0.6763      0.0730    9.2593    0.0000 [ 0.5196; 0.8090 ] 
    ##   SAT =~ sat1        0.9243      0.0227   40.6726    0.0000 [ 0.8755; 0.9673 ] 
    ##   SAT =~ sat2        0.8813      0.0296   29.7466    0.0000 [ 0.8162; 0.9280 ] 
    ##   SAT =~ sat3        0.7127      0.0559   12.7483    0.0000 [ 0.5897; 0.8052 ] 
    ##   SAT =~ sat4        0.7756      0.0530   14.6395    0.0000 [ 0.6608; 0.8685 ] 
    ##   LOY =~ loy1        0.9097      0.0511   17.7946    0.0000 [ 0.7900; 0.9886 ] 
    ##   LOY =~ loy2        0.5775      0.0894    6.4603    0.0000 [ 0.3823; 0.7395 ] 
    ##   LOY =~ loy3        0.9043      0.0411   21.9863    0.0000 [ 0.8165; 0.9749 ] 
    ##   LOY =~ loy4        0.4917      0.1040    4.7272    0.0000 [ 0.3176; 0.6980 ] 
    ## 
    ## Estimated weights:
    ## ==================
    ##                                                                CI_percentile   
    ##   Weight           Estimate  Std. error   t-stat.   p-value         95%        
    ##   IMAG <~ imag1      0.0156      0.1131    0.1383    0.8900 [-0.1989; 0.2619 ] 
    ##   IMAG <~ imag2      0.4473      0.1512    2.9577    0.0031 [ 0.1438; 0.7288 ] 
    ##   IMAG <~ imag3      0.6020      0.1463    4.1152    0.0000 [ 0.3149; 0.8540 ] 
    ##   EXPE <~ expe1      0.2946      0.1206    2.4437    0.0145 [ 0.0495; 0.5182 ] 
    ##   EXPE <~ expe2      0.6473      0.0846    7.6547    0.0000 [ 0.4637; 0.7988 ] 
    ##   EXPE <~ expe3      0.2374      0.0973    2.4400    0.0147 [ 0.0399; 0.4152 ] 
    ##   QUAL <~ qual1      0.2370      0.0907    2.6139    0.0090 [ 0.0859; 0.4418 ] 
    ##   QUAL <~ qual2      0.4712      0.0758    6.2131    0.0000 [ 0.3294; 0.6246 ] 
    ##   QUAL <~ qual3      0.1831      0.0813    2.2515    0.0244 [ 0.0117; 0.3252 ] 
    ##   QUAL <~ qual4      0.1037      0.0565    1.8342    0.0666 [-0.0004; 0.2235 ] 
    ##   QUAL <~ qual5      0.2049      0.0629    3.2569    0.0011 [ 0.0792; 0.3183 ] 
    ##   VAL <~ val1        0.7163      0.0946    7.5719    0.0000 [ 0.5309; 0.8754 ] 
    ##   VAL <~ val2        0.2202      0.0941    2.3408    0.0192 [ 0.0375; 0.4063 ] 
    ##   VAL <~ val3        0.2082      0.0598    3.4802    0.0005 [ 0.0928; 0.3292 ] 
    ##   SAT <~ sat1        0.3209      0.0162   19.8494    0.0000 [ 0.2939; 0.3565 ] 
    ##   SAT <~ sat2        0.3059      0.0148   20.7294    0.0000 [ 0.2804; 0.3377 ] 
    ##   SAT <~ sat3        0.2474      0.0123   20.1341    0.0000 [ 0.2223; 0.2702 ] 
    ##   SAT <~ sat4        0.2692      0.0120   22.4943    0.0000 [ 0.2467; 0.2911 ] 
    ##   LOY <~ loy1        0.3834      0.0285   13.4391    0.0000 [ 0.3257; 0.4397 ] 
    ##   LOY <~ loy2        0.2434      0.0311    7.8192    0.0000 [ 0.1760; 0.2951 ] 
    ##   LOY <~ loy3        0.3812      0.0274   13.9309    0.0000 [ 0.3246; 0.4301 ] 
    ##   LOY <~ loy4        0.2073      0.0383    5.4068    0.0000 [ 0.1405; 0.2826 ] 
    ## 
    ## Estimated indicator correlations:
    ## =================================
    ##                                                                 CI_percentile   
    ##   Correlation       Estimate  Std. error   t-stat.   p-value         95%        
    ##   imag1 ~~ imag2      0.6437      0.0652    9.8652    0.0000 [ 0.5022; 0.7517 ] 
    ##   imag1 ~~ imag3      0.5433      0.0689    7.8807    0.0000 [ 0.4026; 0.6676 ] 
    ##   imag2 ~~ imag3      0.7761      0.0389   19.9282    0.0000 [ 0.6948; 0.8441 ] 
    ##   expe1 ~~ expe2      0.5353      0.0599    8.9314    0.0000 [ 0.4090; 0.6440 ] 
    ##   expe1 ~~ expe3      0.4694      0.0580    8.0875    0.0000 [ 0.3435; 0.5712 ] 
    ##   expe2 ~~ expe3      0.5467      0.0576    9.4984    0.0000 [ 0.4240; 0.6455 ] 
    ##   qual1 ~~ qual2      0.6053      0.0567   10.6819    0.0000 [ 0.4811; 0.7063 ] 
    ##   qual1 ~~ qual3      0.5406      0.0620    8.7263    0.0000 [ 0.4258; 0.6619 ] 
    ##   qual1 ~~ qual4      0.5662      0.0720    7.8625    0.0000 [ 0.4229; 0.6875 ] 
    ##   qual1 ~~ qual5      0.5180      0.0704    7.3633    0.0000 [ 0.3748; 0.6455 ] 
    ##   qual2 ~~ qual3      0.6187      0.0525   11.7886    0.0000 [ 0.5100; 0.7120 ] 
    ##   qual2 ~~ qual4      0.6517      0.0631   10.3242    0.0000 [ 0.5149; 0.7554 ] 
    ##   qual2 ~~ qual5      0.6291      0.0609   10.3281    0.0000 [ 0.4788; 0.7289 ] 
    ##   qual3 ~~ qual4      0.4752      0.0656    7.2435    0.0000 [ 0.3524; 0.6008 ] 
    ##   qual3 ~~ qual5      0.5074      0.0611    8.3023    0.0000 [ 0.3839; 0.6236 ] 
    ##   qual4 ~~ qual5      0.6402      0.0553   11.5859    0.0000 [ 0.5255; 0.7390 ] 
    ##   val1 ~~ val2        0.6344      0.0553   11.4774    0.0000 [ 0.5227; 0.7364 ] 
    ##   val1 ~~ val3        0.4602      0.0722    6.3769    0.0000 [ 0.3172; 0.5963 ] 
    ##   val2 ~~ val3        0.6288      0.0632    9.9532    0.0000 [ 0.5061; 0.7425 ] 
    ## 
    ## ------------------------------------ Effects -----------------------------------
    ## 
    ## Estimated total effects:
    ## ========================
    ##                                                               CI_percentile   
    ##   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   EXPE ~ IMAG       0.4714      0.0679    6.9455    0.0000 [ 0.3363; 0.6049 ] 
    ##   QUAL ~ IMAG       0.3933      0.0630    6.2408    0.0000 [ 0.2656; 0.5165 ] 
    ##   QUAL ~ EXPE       0.8344      0.0243   34.3788    0.0000 [ 0.7789; 0.8753 ] 
    ##   VAL ~ IMAG        0.2974      0.0616    4.8247    0.0000 [ 0.1855; 0.4319 ] 
    ##   VAL ~ EXPE        0.6309      0.0506   12.4611    0.0000 [ 0.5194; 0.7287 ] 
    ##   VAL ~ QUAL        0.7013      0.0830    8.4521    0.0000 [ 0.5345; 0.8664 ] 
    ##   SAT ~ IMAG        0.4807      0.0662    7.2647    0.0000 [ 0.3416; 0.6114 ] 
    ##   SAT ~ EXPE        0.5001      0.0580    8.6266    0.0000 [ 0.3839; 0.6068 ] 
    ##   SAT ~ QUAL        0.5911      0.0962    6.1467    0.0000 [ 0.4032; 0.7838 ] 
    ##   SAT ~ VAL         0.5270      0.0911    5.7842    0.0000 [ 0.3428; 0.6908 ] 
    ##   LOY ~ IMAG        0.4840      0.0670    7.2226    0.0000 [ 0.3706; 0.6138 ] 
    ##   LOY ~ EXPE        0.3142      0.0520    6.0397    0.0000 [ 0.2138; 0.4128 ] 
    ##   LOY ~ QUAL        0.3714      0.0812    4.5711    0.0000 [ 0.2303; 0.5374 ] 
    ##   LOY ~ VAL         0.3311      0.0775    4.2697    0.0000 [ 0.1974; 0.4880 ] 
    ##   LOY ~ SAT         0.6283      0.0797    7.8874    0.0000 [ 0.4677; 0.7675 ] 
    ## 
    ## Estimated indirect effects:
    ## ===========================
    ##                                                                  CI_percentile   
    ##   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
    ##   QUAL ~ IMAG          0.3933      0.0630    6.2408    0.0000 [ 0.2656; 0.5165 ] 
    ##   VAL ~ IMAG           0.2974      0.0616    4.8247    0.0000 [ 0.1855; 0.4319 ] 
    ##   VAL ~ EXPE           0.5852      0.0729    8.0269    0.0000 [ 0.4450; 0.7328 ] 
    ##   SAT ~ IMAG           0.2357      0.0492    4.7914    0.0000 [ 0.1469; 0.3479 ] 
    ##   SAT ~ EXPE           0.5173      0.0680    7.6097    0.0000 [ 0.3955; 0.6567 ] 
    ##   SAT ~ QUAL           0.3696      0.0659    5.6113    0.0000 [ 0.2487; 0.4928 ] 
    ##   LOY ~ IMAG           0.3020      0.0537    5.6286    0.0000 [ 0.2029; 0.4088 ] 
    ##   LOY ~ EXPE           0.3142      0.0520    6.0397    0.0000 [ 0.2138; 0.4128 ] 
    ##   LOY ~ QUAL           0.3714      0.0812    4.5711    0.0000 [ 0.2303; 0.5374 ] 
    ##   LOY ~ VAL            0.3311      0.0775    4.2697    0.0000 [ 0.1974; 0.4880 ] 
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
