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
#>  Random seed                        = 1977523829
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
#>   eta2 ~ eta1      0.6713      0.0457   14.6877    0.0000 [ 0.5862; 0.7366 ] 
#>   eta3 ~ eta1      0.4585      0.0809    5.6710    0.0000 [ 0.3086; 0.6009 ] 
#>   eta3 ~ eta2      0.3052      0.0782    3.9006    0.0001 [ 0.1777; 0.4317 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0376   17.6346    0.0000 [ 0.5975; 0.7288 ] 
#>   eta1 =~ y12      0.6493      0.0456   14.2376    0.0000 [ 0.5782; 0.7296 ] 
#>   eta1 =~ y13      0.7613      0.0284   26.7727    0.0000 [ 0.6983; 0.8050 ] 
#>   eta2 =~ y21      0.5165      0.0538    9.5989    0.0000 [ 0.3737; 0.6043 ] 
#>   eta2 =~ y22      0.7554      0.0398   18.9689    0.0000 [ 0.6879; 0.8294 ] 
#>   eta2 =~ y23      0.7997      0.0373   21.4437    0.0000 [ 0.7332; 0.8705 ] 
#>   eta3 =~ y31      0.8223      0.0298   27.5695    0.0000 [ 0.7555; 0.8652 ] 
#>   eta3 =~ y32      0.6581      0.0390   16.8823    0.0000 [ 0.5956; 0.7387 ] 
#>   eta3 =~ y33      0.7474      0.0436   17.1389    0.0000 [ 0.6460; 0.8067 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0212   18.6304    0.0000 [ 0.3581; 0.4327 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.4580    0.0000 [ 0.3522; 0.4190 ] 
#>   eta1 <~ y13      0.4542      0.0209   21.6828    0.0000 [ 0.4191; 0.4833 ] 
#>   eta2 <~ y21      0.3058      0.0262   11.6611    0.0000 [ 0.2358; 0.3459 ] 
#>   eta2 <~ y22      0.4473      0.0259   17.2993    0.0000 [ 0.4084; 0.5173 ] 
#>   eta2 <~ y23      0.4735      0.0211   22.4601    0.0000 [ 0.4388; 0.5122 ] 
#>   eta3 <~ y31      0.4400      0.0167   26.3952    0.0000 [ 0.4097; 0.4728 ] 
#>   eta3 <~ y32      0.3521      0.0192   18.3007    0.0000 [ 0.3284; 0.3957 ] 
#>   eta3 <~ y33      0.3999      0.0218   18.3538    0.0000 [ 0.3527; 0.4293 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0457   14.6877    0.0000 [ 0.5862; 0.7366 ] 
#>   eta3 ~ eta1       0.6634      0.0446   14.8779    0.0000 [ 0.6089; 0.7525 ] 
#>   eta3 ~ eta2       0.3052      0.0782    3.9006    0.0001 [ 0.1777; 0.4317 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0574    3.5709    0.0004 [ 0.1102; 0.3077 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03760049 17.63460  1.336268e-69
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04560319 14.23756  5.356760e-46
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02843741 26.77268 6.723741e-158
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05380354  9.59890  8.080188e-22
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03982239 18.96892  3.081906e-80
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03729132 21.44370 5.229136e-102
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02982564 27.56948 2.585314e-167
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03897987 16.88228  6.075711e-64
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04360970 17.13894  7.602103e-66
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5974545          0.7287693
#> 2          0.5782276          0.7296073
#> 3          0.6983495          0.8049835
#> 4          0.3737316          0.6042619
#> 5          0.6878944          0.8294217
#> 6          0.7332401          0.8705118
#> 7          0.7554765          0.8651696
#> 8          0.5955892          0.7386620
#> 9          0.6460492          0.8066918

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
#>  Random seed                        = 1977523829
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
#>   eta2 ~ eta1      0.6713      0.0457   14.6877    0.0000 [ 0.5525; 0.7888 ] 
#>   eta3 ~ eta1      0.4585      0.0809    5.6710    0.0000 [ 0.2393; 0.6575 ] 
#>   eta3 ~ eta2      0.3052      0.0782    3.9006    0.0001 [ 0.1060; 0.5106 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0376   17.6346    0.0000 [ 0.5593; 0.7537 ] 
#>   eta1 =~ y12      0.6493      0.0456   14.2376    0.0000 [ 0.5312; 0.7670 ] 
#>   eta1 =~ y13      0.7613      0.0284   26.7727    0.0000 [ 0.6928; 0.8399 ] 
#>   eta2 =~ y21      0.5165      0.0538    9.5989    0.0000 [ 0.3845; 0.6627 ] 
#>   eta2 =~ y22      0.7554      0.0398   18.9689    0.0000 [ 0.6492; 0.8552 ] 
#>   eta2 =~ y23      0.7997      0.0373   21.4437    0.0000 [ 0.6993; 0.8922 ] 
#>   eta3 =~ y31      0.8223      0.0298   27.5695    0.0000 [ 0.7524; 0.9067 ] 
#>   eta3 =~ y32      0.6581      0.0390   16.8823    0.0000 [ 0.5425; 0.7441 ] 
#>   eta3 =~ y33      0.7474      0.0436   17.1389    0.0000 [ 0.6444; 0.8699 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0212   18.6304    0.0000 [ 0.3373; 0.4471 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.4580    0.0000 [ 0.3393; 0.4372 ] 
#>   eta1 <~ y13      0.4542      0.0209   21.6828    0.0000 [ 0.4034; 0.5118 ] 
#>   eta2 <~ y21      0.3058      0.0262   11.6611    0.0000 [ 0.2433; 0.3789 ] 
#>   eta2 <~ y22      0.4473      0.0259   17.2993    0.0000 [ 0.3792; 0.5129 ] 
#>   eta2 <~ y23      0.4735      0.0211   22.4601    0.0000 [ 0.4175; 0.5265 ] 
#>   eta3 <~ y31      0.4400      0.0167   26.3952    0.0000 [ 0.4000; 0.4862 ] 
#>   eta3 <~ y32      0.3521      0.0192   18.3007    0.0000 [ 0.2940; 0.3935 ] 
#>   eta3 <~ y33      0.3999      0.0218   18.3538    0.0000 [ 0.3482; 0.4609 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0457   14.6877    0.0000 [ 0.5525; 0.7888 ] 
#>   eta3 ~ eta1       0.6634      0.0446   14.8779    0.0000 [ 0.5388; 0.7694 ] 
#>   eta3 ~ eta2       0.3052      0.0782    3.9006    0.0001 [ 0.1060; 0.5106 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0574    3.5709    0.0004 [ 0.0574; 0.3540 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04570712 14.687720 7.726987e-49
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08085146  5.670977 1.419854e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07823109  3.900638 9.593966e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5524639          0.7888353          0.5808475          0.7604517
#> 2          0.2393392          0.6574573          0.2895471          0.6072495
#> 3          0.1060473          0.5106144          0.1546279          0.4620338
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5672090          0.7686598          0.5862112          0.7365615
#> 2          0.2966162          0.6288628          0.3086195          0.6008974
#> 3          0.1398231          0.4664779          0.1777176          0.4316574
```
