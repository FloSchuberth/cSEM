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
#>  Random seed                        = 540757738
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
#>   eta2 ~ eta1      0.6713      0.0409   16.3952    0.0000 [ 0.5901; 0.7372 ] 
#>   eta3 ~ eta1      0.4585      0.0848    5.4044    0.0000 [ 0.3367; 0.6279 ] 
#>   eta3 ~ eta2      0.3052      0.0837    3.6462    0.0003 [ 0.1538; 0.4552 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0418   15.8734    0.0000 [ 0.5880; 0.7298 ] 
#>   eta1 =~ y12      0.6493      0.0311   20.8870    0.0000 [ 0.5660; 0.7000 ] 
#>   eta1 =~ y13      0.7613      0.0351   21.7133    0.0000 [ 0.6982; 0.8141 ] 
#>   eta2 =~ y21      0.5165      0.0515   10.0290    0.0000 [ 0.3903; 0.6177 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.2898    0.0000 [ 0.6926; 0.8031 ] 
#>   eta2 =~ y23      0.7997      0.0425   18.8021    0.0000 [ 0.7302; 0.8659 ] 
#>   eta3 =~ y31      0.8223      0.0316   26.0304    0.0000 [ 0.7664; 0.8817 ] 
#>   eta3 =~ y32      0.6581      0.0392   16.8020    0.0000 [ 0.5950; 0.7419 ] 
#>   eta3 =~ y33      0.7474      0.0450   16.5918    0.0000 [ 0.6645; 0.8230 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0192   20.6154    0.0000 [ 0.3647; 0.4266 ] 
#>   eta1 <~ y12      0.3873      0.0164   23.6388    0.0000 [ 0.3539; 0.4277 ] 
#>   eta1 <~ y13      0.4542      0.0240   18.9522    0.0000 [ 0.4153; 0.5055 ] 
#>   eta2 <~ y21      0.3058      0.0260   11.7519    0.0000 [ 0.2378; 0.3465 ] 
#>   eta2 <~ y22      0.4473      0.0245   18.2854    0.0000 [ 0.3886; 0.4768 ] 
#>   eta2 <~ y23      0.4735      0.0218   21.7000    0.0000 [ 0.4435; 0.5143 ] 
#>   eta3 <~ y31      0.4400      0.0212   20.7901    0.0000 [ 0.4068; 0.4752 ] 
#>   eta3 <~ y32      0.3521      0.0180   19.5803    0.0000 [ 0.3208; 0.3885 ] 
#>   eta3 <~ y33      0.3999      0.0193   20.7734    0.0000 [ 0.3604; 0.4382 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0409   16.3952    0.0000 [ 0.5901; 0.7372 ] 
#>   eta3 ~ eta1       0.6634      0.0403   16.4451    0.0000 [ 0.6061; 0.7452 ] 
#>   eta3 ~ eta2       0.3052      0.0837    3.6462    0.0003 [ 0.1538; 0.4552 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0546    3.7521    0.0002 [ 0.0957; 0.2895 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04177238 15.87340  9.684501e-57
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03108526 20.88700  7.029167e-97
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03506352 21.71333 1.535112e-104
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05149619 10.02899  1.136723e-23
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03388940 22.28979 4.641322e-110
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04253057 18.80209  7.259393e-79
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03158911 26.03041 2.242372e-149
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03916609 16.80201  2.359208e-63
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04504790 16.59177  7.993593e-62
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5879971          0.7298322
#> 2          0.5659863          0.6999636
#> 3          0.6982412          0.8140616
#> 4          0.3903157          0.6176732
#> 5          0.6926340          0.8031430
#> 6          0.7301935          0.8658839
#> 7          0.7663964          0.8816780
#> 8          0.5949646          0.7418974
#> 9          0.6645242          0.8230037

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
#>  Random seed                        = 540757738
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
#>   eta2 ~ eta1      0.6713      0.0409   16.3952    0.0000 [ 0.5692; 0.7810 ] 
#>   eta3 ~ eta1      0.4585      0.0848    5.4044    0.0000 [ 0.2277; 0.6665 ] 
#>   eta3 ~ eta2      0.3052      0.0837    3.6462    0.0003 [ 0.0982; 0.5310 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0418   15.8734    0.0000 [ 0.5611; 0.7772 ] 
#>   eta1 =~ y12      0.6493      0.0311   20.8870    0.0000 [ 0.5743; 0.7351 ] 
#>   eta1 =~ y13      0.7613      0.0351   21.7133    0.0000 [ 0.6742; 0.8555 ] 
#>   eta2 =~ y21      0.5165      0.0515   10.0290    0.0000 [ 0.3784; 0.6447 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.2898    0.0000 [ 0.6727; 0.8479 ] 
#>   eta2 =~ y23      0.7997      0.0425   18.8021    0.0000 [ 0.6876; 0.9075 ] 
#>   eta3 =~ y31      0.8223      0.0316   26.0304    0.0000 [ 0.7411; 0.9044 ] 
#>   eta3 =~ y32      0.6581      0.0392   16.8020    0.0000 [ 0.5482; 0.7508 ] 
#>   eta3 =~ y33      0.7474      0.0450   16.5918    0.0000 [ 0.6332; 0.8662 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0192   20.6154    0.0000 [ 0.3458; 0.4450 ] 
#>   eta1 <~ y12      0.3873      0.0164   23.6388    0.0000 [ 0.3443; 0.4290 ] 
#>   eta1 <~ y13      0.4542      0.0240   18.9522    0.0000 [ 0.3894; 0.5133 ] 
#>   eta2 <~ y21      0.3058      0.0260   11.7519    0.0000 [ 0.2366; 0.3711 ] 
#>   eta2 <~ y22      0.4473      0.0245   18.2854    0.0000 [ 0.3875; 0.5140 ] 
#>   eta2 <~ y23      0.4735      0.0218   21.7000    0.0000 [ 0.4168; 0.5297 ] 
#>   eta3 <~ y31      0.4400      0.0212   20.7901    0.0000 [ 0.3871; 0.4965 ] 
#>   eta3 <~ y32      0.3521      0.0180   19.5803    0.0000 [ 0.3026; 0.3956 ] 
#>   eta3 <~ y33      0.3999      0.0193   20.7734    0.0000 [ 0.3532; 0.4528 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0409   16.3952    0.0000 [ 0.5692; 0.7810 ] 
#>   eta3 ~ eta1       0.6634      0.0403   16.4451    0.0000 [ 0.5557; 0.7643 ] 
#>   eta3 ~ eta2       0.3052      0.0837    3.6462    0.0003 [ 0.0982; 0.5310 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0546    3.7521    0.0002 [ 0.0717; 0.3540 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04094702 16.395174 2.070482e-60
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08483990  5.404376 6.503426e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08369103  3.646163 2.661854e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.56920054          0.7809554          0.5946282          0.7555278
#> 2         0.22773988          0.6664840          0.2804245          0.6137994
#> 3         0.09815174          0.5309545          0.1501229          0.4789833
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5796537          0.7374599          0.5900580          0.7371971
#> 2          0.3316144          0.6319872          0.3366583          0.6278519
#> 3          0.1337328          0.4700664          0.1538033          0.4551747
```
