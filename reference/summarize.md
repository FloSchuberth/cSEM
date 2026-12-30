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
#>  Random seed                        = 1770268846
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
#>   eta2 ~ eta1      0.6713      0.0494   13.6002    0.0000 [ 0.5867; 0.7598 ] 
#>   eta3 ~ eta1      0.4585      0.1044    4.3915    0.0000 [ 0.2571; 0.6589 ] 
#>   eta3 ~ eta2      0.3052      0.1022    2.9847    0.0028 [ 0.0958; 0.5237 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0410   16.1595    0.0000 [ 0.5919; 0.7346 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2610    0.0000 [ 0.5689; 0.7121 ] 
#>   eta1 =~ y13      0.7613      0.0321   23.7205    0.0000 [ 0.6980; 0.8071 ] 
#>   eta2 =~ y21      0.5165      0.0591    8.7335    0.0000 [ 0.3668; 0.6131 ] 
#>   eta2 =~ y22      0.7554      0.0345   21.9200    0.0000 [ 0.6799; 0.8078 ] 
#>   eta2 =~ y23      0.7997      0.0459   17.4045    0.0000 [ 0.7240; 0.8895 ] 
#>   eta3 =~ y31      0.8223      0.0372   22.1045    0.0000 [ 0.7506; 0.8862 ] 
#>   eta3 =~ y32      0.6581      0.0314   20.9570    0.0000 [ 0.5942; 0.7143 ] 
#>   eta3 =~ y33      0.7474      0.0433   17.2528    0.0000 [ 0.6671; 0.8056 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0240   16.4674    0.0000 [ 0.3586; 0.4429 ] 
#>   eta1 <~ y12      0.3873      0.0195   19.8876    0.0000 [ 0.3467; 0.4154 ] 
#>   eta1 <~ y13      0.4542      0.0176   25.8228    0.0000 [ 0.4252; 0.4901 ] 
#>   eta2 <~ y21      0.3058      0.0313    9.7854    0.0000 [ 0.2273; 0.3580 ] 
#>   eta2 <~ y22      0.4473      0.0247   18.1039    0.0000 [ 0.4044; 0.4983 ] 
#>   eta2 <~ y23      0.4735      0.0226   20.9316    0.0000 [ 0.4381; 0.5206 ] 
#>   eta3 <~ y31      0.4400      0.0200   22.0016    0.0000 [ 0.4099; 0.4767 ] 
#>   eta3 <~ y32      0.3521      0.0138   25.5644    0.0000 [ 0.3210; 0.3788 ] 
#>   eta3 <~ y33      0.3999      0.0212   18.8807    0.0000 [ 0.3547; 0.4400 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0494   13.6002    0.0000 [ 0.5867; 0.7598 ] 
#>   eta3 ~ eta1       0.6634      0.0456   14.5587    0.0000 [ 0.5702; 0.7446 ] 
#>   eta3 ~ eta2       0.3052      0.1022    2.9847    0.0028 [ 0.0958; 0.5237 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0711    2.8827    0.0039 [ 0.0659; 0.3915 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04103287 16.159482  9.737589e-59
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03992844 16.261038  1.865495e-59
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03209654 23.720495 2.215999e-124
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05913473  8.733528  2.468486e-18
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03446114 21.919987 1.675037e-106
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04594570 17.404539  7.621686e-68
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03719955 22.104495 2.861151e-108
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03140087 20.957030  1.618790e-97
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04332191 17.252796  1.066131e-66
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5918625          0.7346086
#> 2          0.5688511          0.7121342
#> 3          0.6980224          0.8071458
#> 4          0.3667511          0.6131366
#> 5          0.6798774          0.8078300
#> 6          0.7240100          0.8895430
#> 7          0.7505866          0.8861957
#> 8          0.5941809          0.7143126
#> 9          0.6670909          0.8056143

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
#>  Random seed                        = 1770268846
#> 
#>  Construct details:
#>  ------------------
#>  Name  Modeled as     Order         Mode      
#> 
#>  eta1  Common factor  First order   "modeA"   
#>  eta2  Common factor  First order   "modeA"   
#>  eta3  Common factor  First order   "modeA"   
#> 
#> ----------------------------------- Estimates ----------------------------------By default, only the first confidence interval is printed.
#> All intervals are in the estimate tables of the summarize() output, e.g., `$Estimates$Path_estimates`.
#> 
#> 
#> 
#> Estimated path coefficients:
#> ============================
#>                                                              CI_standard_t   
#>   Path           Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1      0.6713      0.0494   13.6002    0.0000 [ 0.5434; 0.7987 ] 
#>   eta3 ~ eta1      0.4585      0.1044    4.3915    0.0000 [ 0.2083; 0.7482 ] 
#>   eta3 ~ eta2      0.3052      0.1022    2.9847    0.0028 [ 0.0228; 0.5515 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0410   16.1595    0.0000 [ 0.5611; 0.7733 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2610    0.0000 [ 0.5585; 0.7650 ] 
#>   eta1 =~ y13      0.7613      0.0321   23.7205    0.0000 [ 0.6824; 0.8484 ] 
#>   eta2 =~ y21      0.5165      0.0591    8.7335    0.0000 [ 0.3697; 0.6755 ] 
#>   eta2 =~ y22      0.7554      0.0345   21.9200    0.0000 [ 0.6692; 0.8474 ] 
#>   eta2 =~ y23      0.7997      0.0459   17.4045    0.0000 [ 0.6839; 0.9215 ] 
#>   eta3 =~ y31      0.8223      0.0372   22.1045    0.0000 [ 0.7268; 0.9192 ] 
#>   eta3 =~ y32      0.6581      0.0314   20.9570    0.0000 [ 0.5743; 0.7366 ] 
#>   eta3 =~ y33      0.7474      0.0433   17.2528    0.0000 [ 0.6414; 0.8654 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0240   16.4674    0.0000 [ 0.3302; 0.4544 ] 
#>   eta1 <~ y12      0.3873      0.0195   19.8876    0.0000 [ 0.3391; 0.4398 ] 
#>   eta1 <~ y13      0.4542      0.0176   25.8228    0.0000 [ 0.4046; 0.4956 ] 
#>   eta2 <~ y21      0.3058      0.0313    9.7854    0.0000 [ 0.2268; 0.3885 ] 
#>   eta2 <~ y22      0.4473      0.0247   18.1039    0.0000 [ 0.3817; 0.5094 ] 
#>   eta2 <~ y23      0.4735      0.0226   20.9316    0.0000 [ 0.4136; 0.5306 ] 
#>   eta3 <~ y31      0.4400      0.0200   22.0016    0.0000 [ 0.3875; 0.4909 ] 
#>   eta3 <~ y32      0.3521      0.0138   25.5644    0.0000 [ 0.3143; 0.3855 ] 
#>   eta3 <~ y33      0.3999      0.0212   18.8807    0.0000 [ 0.3474; 0.4569 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0494   13.6002    0.0000 [ 0.5434; 0.7987 ] 
#>   eta3 ~ eta1       0.6634      0.0456   14.5587    0.0000 [ 0.5541; 0.7897 ] 
#>   eta3 ~ eta2       0.3052      0.1022    2.9847    0.0028 [ 0.0228; 0.5515 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0711    2.8827    0.0039 [ 0.0099; 0.3774 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04936214 13.600170 3.995057e-42
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.10440794  4.391493 1.125749e-05
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.10223959  2.984667 2.838872e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54342651          0.7986996         0.57407982          0.7680463
#> 2         0.20828909          0.7482280         0.27312520          0.6833919
#> 3         0.02276263          0.5514880         0.08625222          0.4879985
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.56913845          0.7692012         0.58670754          0.7598251
#> 2         0.23081087          0.6792549         0.25710370          0.6588505
#> 3         0.07053105          0.5453258         0.09583435          0.5236553
```
