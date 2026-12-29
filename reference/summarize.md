# Summarize model

**\[stable\]**

## Usage

``` r
summarize(
 .object = NULL, 
 .alpha  = 0.05,
 .ci     = NULL,
 ...
 )
```

## Arguments

- .object:

  An R object of class
  [cSEMResults](https://floschuberth.github.io/cSEM/reference/csem_results.md)
  resulting from a call to
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md).

- .alpha:

  An integer or a numeric vector of significance levels. Defaults to
  `0.05`.

- .ci:

  A vector of character strings naming the confidence interval to
  compute. For possible choices see
  [`infer()`](https://floschuberth.github.io/cSEM/reference/infer.md).

- ...:

  Further arguments to `summarize()`. Currently ignored.

## Value

An object of class `cSEMSummarize`. A `cSEMSummarize` object has the
same structure as the
[cSEMResults](https://floschuberth.github.io/cSEM/reference/csem_results.md)
object with a couple differences:

1.  Elements `$Path_estimates`, `$Loadings_estimates`,
    `$Weight_estimates`, `$Weight_estimates`, and
    `$Residual_correlation` are standardized data frames instead of
    matrices.

2.  Data frames `$Effect_estimates`, `$Indicator_correlation`, and
    `$Exo_construct_correlation` are added to `$Estimates`.

The data frame format is usually much more convenient if users intend to
present the results in e.g., a paper or a presentation.

## Details

The summary is mainly focused on estimated parameters. For quality
criteria such as the average variance extracted (AVE), reliability
estimates, effect size estimates etc., use
[`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md).

If `.object` contains resamples, standard errors, t-values and p-values
(assuming estimates are standard normally distributed) are printed as
well. By default the percentile confidence interval is given as well.
For other confidence intervals use the `.ci` argument. See
[`infer()`](https://floschuberth.github.io/cSEM/reference/infer.md) for
possible choices and a description.

## See also

[csem](https://floschuberth.github.io/cSEM/reference/csem.md),
[`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md),
[cSEMResults](https://floschuberth.github.io/cSEM/reference/csem_results.md),
[`exportToExcel()`](https://floschuberth.github.io/cSEM/reference/exportToExcel.md)

## Examples

``` r
## Take a look at the dataset
#?threecommonfactors

## Specify the (correct) model
model <- "
# Structural model
eta2 ~ eta1
eta3 ~ eta1 + eta2

# (Reflective) measurement model
eta1 =~ y11 + y12 + y13
eta2 =~ y21 + y22 + y23
eta3 =~ y31 + y32 + y33
"

## Estimate
res <- csem(threecommonfactors, model, .resample_method = "bootstrap", .R = 40)

## Postestimation
res_summarize <- summarize(res)
res_summarize
#> ________________________________________________________________________________
#> ----------------------------------- Overview -----------------------------------
#> 
#>  General information:
#>  ------------------------
#>  Estimation status                  = Ok
#>  Number of observations             = 500
#>  Weight estimator                   = PLS-PM
#>  Inner weighting scheme             = "path"
#>  Type of indicator correlation      = Pearson
#>  Path model estimator               = OLS
#>  Second-order approach              = NA
#>  Type of path model                 = Linear
#>  Disattenuated                      = Yes (PLSc)
#> 
#>  Resample information:
#>  ---------------------
#>  Resample method                    = "bootstrap"
#>  Number of resamples                = 40
#>  Number of admissible results       = 40
#>  Approach to handle inadmissibles   = "drop"
#>  Sign change option                 = "none"
#>  Random seed                        = 1039767941
#> 
#>  Construct details:
#>  ------------------
#>  Name  Modeled as     Order         Mode      
#> 
#>  eta1  Common factor  First order   "modeA"   
#>  eta2  Common factor  First order   "modeA"   
#>  eta3  Common factor  First order   "modeA"   
#> 
#> ----------------------------------- Estimates ----------------------------------
#> 
#> Estimated path coefficients:
#> ============================
#>                                                              CI_percentile   
#>   Path           Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1      0.6713      0.0455   14.7667    0.0000 [ 0.5812; 0.7535 ] 
#>   eta3 ~ eta1      0.4585      0.0715    6.4158    0.0000 [ 0.3061; 0.5473 ] 
#>   eta3 ~ eta2      0.3052      0.0741    4.1201    0.0000 [ 0.2023; 0.4567 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0390   17.0097    0.0000 [ 0.5926; 0.7355 ] 
#>   eta1 =~ y12      0.6493      0.0386   16.8078    0.0000 [ 0.5695; 0.7262 ] 
#>   eta1 =~ y13      0.7613      0.0333   22.8842    0.0000 [ 0.7071; 0.8145 ] 
#>   eta2 =~ y21      0.5165      0.0474   10.9044    0.0000 [ 0.4484; 0.6200 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0346    0.0000 [ 0.6883; 0.8173 ] 
#>   eta2 =~ y23      0.7997      0.0324   24.6717    0.0000 [ 0.7423; 0.8490 ] 
#>   eta3 =~ y31      0.8223      0.0315   26.0958    0.0000 [ 0.7577; 0.8766 ] 
#>   eta3 =~ y32      0.6581      0.0418   15.7256    0.0000 [ 0.5722; 0.7113 ] 
#>   eta3 =~ y33      0.7474      0.0350   21.3277    0.0000 [ 0.6937; 0.8203 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0208   19.0582    0.0000 [ 0.3579; 0.4340 ] 
#>   eta1 <~ y12      0.3873      0.0212   18.2330    0.0000 [ 0.3440; 0.4208 ] 
#>   eta1 <~ y13      0.4542      0.0192   23.7035    0.0000 [ 0.4238; 0.4871 ] 
#>   eta2 <~ y21      0.3058      0.0216   14.1328    0.0000 [ 0.2797; 0.3548 ] 
#>   eta2 <~ y22      0.4473      0.0217   20.6569    0.0000 [ 0.4032; 0.4848 ] 
#>   eta2 <~ y23      0.4735      0.0204   23.2504    0.0000 [ 0.4305; 0.5144 ] 
#>   eta3 <~ y31      0.4400      0.0190   23.1063    0.0000 [ 0.4070; 0.4751 ] 
#>   eta3 <~ y32      0.3521      0.0177   19.8730    0.0000 [ 0.3075; 0.3751 ] 
#>   eta3 <~ y33      0.3999      0.0186   21.5296    0.0000 [ 0.3713; 0.4383 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0455   14.7667    0.0000 [ 0.5812; 0.7535 ] 
#>   eta3 ~ eta1       0.6634      0.0351   18.9154    0.0000 [ 0.5923; 0.7043 ] 
#>   eta3 ~ eta2       0.3052      0.0741    4.1201    0.0000 [ 0.2023; 0.4567 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0507    4.0390    0.0001 [ 0.1341; 0.3041 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03898196 17.00966  6.964048e-65
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03862963 16.80777  2.140734e-63
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03326952 22.88418 6.677860e-116
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04736205 10.90440  1.098141e-27
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03770417 20.03459  2.750833e-89
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03241218 24.67170 2.152945e-134
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03150999 26.09576 4.072671e-150
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04184692 15.72562  1.009507e-55
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03504483 21.32766 6.287784e-101
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5926096          0.7354571
#> 2          0.5695257          0.7262338
#> 3          0.7070573          0.8144545
#> 4          0.4484212          0.6199617
#> 5          0.6882949          0.8172763
#> 6          0.7423187          0.8489771
#> 7          0.7576903          0.8766020
#> 8          0.5722418          0.7113396
#> 9          0.6937202          0.8202820

## By default only the 95% percentile confidence interval is printed. User
## can have several confidence interval computed, however, only the first
## will be printed.

res_summarize <- summarize(res, .ci = c("CI_standard_t", "CI_percentile"), 
                           .alpha = c(0.05, 0.01))
res_summarize
#> ________________________________________________________________________________
#> ----------------------------------- Overview -----------------------------------
#> 
#>  General information:
#>  ------------------------
#>  Estimation status                  = Ok
#>  Number of observations             = 500
#>  Weight estimator                   = PLS-PM
#>  Inner weighting scheme             = "path"
#>  Type of indicator correlation      = Pearson
#>  Path model estimator               = OLS
#>  Second-order approach              = NA
#>  Type of path model                 = Linear
#>  Disattenuated                      = Yes (PLSc)
#> 
#>  Resample information:
#>  ---------------------
#>  Resample method                    = "bootstrap"
#>  Number of resamples                = 40
#>  Number of admissible results       = 40
#>  Approach to handle inadmissibles   = "drop"
#>  Sign change option                 = "none"
#>  Random seed                        = 1039767941
#> 
#>  Construct details:
#>  ------------------
#>  Name  Modeled as     Order         Mode      
#> 
#>  eta1  Common factor  First order   "modeA"   
#>  eta2  Common factor  First order   "modeA"   
#>  eta3  Common factor  First order   "modeA"   
#> 
#> ----------------------------------- Estimates ----------------------------------By default, only one confidence interval supplied to `.ci` is printed.
#> Use `xxx` to print all confidence intervals (not yet implemented).
#> 
#> 
#> 
#> Estimated path coefficients:
#> ============================
#>                                                              CI_standard_t   
#>   Path           Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1      0.6713      0.0455   14.7667    0.0000 [ 0.5456; 0.7807 ] 
#>   eta3 ~ eta1      0.4585      0.0715    6.4158    0.0000 [ 0.2850; 0.6546 ] 
#>   eta3 ~ eta2      0.3052      0.0741    4.1201    0.0000 [ 0.1130; 0.4960 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0390   17.0097    0.0000 [ 0.5587; 0.7603 ] 
#>   eta1 =~ y12      0.6493      0.0386   16.8078    0.0000 [ 0.5531; 0.7529 ] 
#>   eta1 =~ y13      0.7613      0.0333   22.8842    0.0000 [ 0.6758; 0.8478 ] 
#>   eta2 =~ y21      0.5165      0.0474   10.9044    0.0000 [ 0.3804; 0.6253 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0346    0.0000 [ 0.6651; 0.8600 ] 
#>   eta2 =~ y23      0.7997      0.0324   24.6717    0.0000 [ 0.7190; 0.8866 ] 
#>   eta3 =~ y31      0.8223      0.0315   26.0958    0.0000 [ 0.7439; 0.9068 ] 
#>   eta3 =~ y32      0.6581      0.0418   15.7256    0.0000 [ 0.5551; 0.7715 ] 
#>   eta3 =~ y33      0.7474      0.0350   21.3277    0.0000 [ 0.6504; 0.8316 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0208   19.0582    0.0000 [ 0.3399; 0.4472 ] 
#>   eta1 <~ y12      0.3873      0.0212   18.2330    0.0000 [ 0.3347; 0.4446 ] 
#>   eta1 <~ y13      0.4542      0.0192   23.7035    0.0000 [ 0.4049; 0.5040 ] 
#>   eta2 <~ y21      0.3058      0.0216   14.1328    0.0000 [ 0.2427; 0.3546 ] 
#>   eta2 <~ y22      0.4473      0.0217   20.6569    0.0000 [ 0.3961; 0.5081 ] 
#>   eta2 <~ y23      0.4735      0.0204   23.2504    0.0000 [ 0.4232; 0.5285 ] 
#>   eta3 <~ y31      0.4400      0.0190   23.1063    0.0000 [ 0.3920; 0.4904 ] 
#>   eta3 <~ y32      0.3521      0.0177   19.8730    0.0000 [ 0.3091; 0.4007 ] 
#>   eta3 <~ y33      0.3999      0.0186   21.5296    0.0000 [ 0.3481; 0.4442 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0455   14.7667    0.0000 [ 0.5456; 0.7807 ] 
#>   eta3 ~ eta1       0.6634      0.0351   18.9154    0.0000 [ 0.5813; 0.7627 ] 
#>   eta3 ~ eta2       0.3052      0.0741    4.1201    0.0000 [ 0.1130; 0.4960 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0507    4.0390    0.0001 [ 0.0711; 0.3334 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04546261 14.766716 2.401319e-49
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07146490  6.415832 1.400559e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07406316  4.120147 3.786300e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5455550          0.7806619          0.5737867          0.7524302
#> 2          0.2849972          0.6545733          0.3293761          0.6101945
#> 3          0.1130094          0.4960223          0.1590018          0.4500299
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5768349          0.7617969          0.5812135          0.7535387
#> 2          0.2937105          0.5947858          0.3060768          0.5473249
#> 3          0.1585248          0.4629156          0.2023042          0.4566972
```
