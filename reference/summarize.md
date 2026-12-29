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
#>  Random seed                        = 164151958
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
#>   eta2 ~ eta1      0.6713      0.0349   19.2155    0.0000 [ 0.6217; 0.7469 ] 
#>   eta3 ~ eta1      0.4585      0.0795    5.7660    0.0000 [ 0.3076; 0.6005 ] 
#>   eta3 ~ eta2      0.3052      0.0792    3.8505    0.0001 [ 0.1902; 0.4653 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0361   18.3632    0.0000 [ 0.5980; 0.7396 ] 
#>   eta1 =~ y12      0.6493      0.0418   15.5165    0.0000 [ 0.5796; 0.7147 ] 
#>   eta1 =~ y13      0.7613      0.0281   27.1145    0.0000 [ 0.7165; 0.8152 ] 
#>   eta2 =~ y21      0.5165      0.0453   11.4008    0.0000 [ 0.4398; 0.5961 ] 
#>   eta2 =~ y22      0.7554      0.0327   23.0953    0.0000 [ 0.7006; 0.8080 ] 
#>   eta2 =~ y23      0.7997      0.0337   23.7243    0.0000 [ 0.7355; 0.8574 ] 
#>   eta3 =~ y31      0.8223      0.0360   22.8689    0.0000 [ 0.7635; 0.8794 ] 
#>   eta3 =~ y32      0.6581      0.0441   14.9297    0.0000 [ 0.5683; 0.7346 ] 
#>   eta3 =~ y33      0.7474      0.0310   24.1228    0.0000 [ 0.6739; 0.7970 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0190   20.8494    0.0000 [ 0.3660; 0.4415 ] 
#>   eta1 <~ y12      0.3873      0.0209   18.5348    0.0000 [ 0.3484; 0.4142 ] 
#>   eta1 <~ y13      0.4542      0.0199   22.8472    0.0000 [ 0.4228; 0.4887 ] 
#>   eta2 <~ y21      0.3058      0.0226   13.5045    0.0000 [ 0.2509; 0.3366 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9413    0.0000 [ 0.4048; 0.4765 ] 
#>   eta2 <~ y23      0.4735      0.0179   26.5076    0.0000 [ 0.4444; 0.5045 ] 
#>   eta3 <~ y31      0.4400      0.0199   22.0806    0.0000 [ 0.4098; 0.4808 ] 
#>   eta3 <~ y32      0.3521      0.0180   19.5862    0.0000 [ 0.3153; 0.3835 ] 
#>   eta3 <~ y33      0.3999      0.0171   23.4456    0.0000 [ 0.3722; 0.4313 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0349   19.2155    0.0000 [ 0.6217; 0.7469 ] 
#>   eta3 ~ eta1       0.6634      0.0413   16.0445    0.0000 [ 0.5828; 0.7328 ] 
#>   eta3 ~ eta2       0.3052      0.0792    3.8505    0.0001 [ 0.1902; 0.4653 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0527    3.8870    0.0001 [ 0.1276; 0.3046 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03610859 18.36322  2.588013e-75
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04184427 15.51653  2.681605e-54
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02807895 27.11447 6.648240e-162
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04529988 11.40080  4.142963e-30
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03270740 23.09532 5.159913e-118
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03370652 23.72430 2.024381e-124
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03595612 22.86891 9.477245e-116
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04407779 14.92972  2.111579e-50
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03098412 24.12282 1.440674e-128
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5979981          0.7396130
#> 2          0.5795689          0.7146601
#> 3          0.7165021          0.8151715
#> 4          0.4398282          0.5961227
#> 5          0.7006097          0.8080266
#> 6          0.7354598          0.8574346
#> 7          0.7635175          0.8794179
#> 8          0.5682939          0.7345562
#> 9          0.6738694          0.7969680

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
#>  Random seed                        = 164151958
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
#>   eta2 ~ eta1      0.6713      0.0349   19.2155    0.0000 [ 0.5767; 0.7574 ] 
#>   eta3 ~ eta1      0.4585      0.0795    5.7660    0.0000 [ 0.2722; 0.6835 ] 
#>   eta3 ~ eta2      0.3052      0.0792    3.8505    0.0001 [ 0.0850; 0.4948 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0361   18.3632    0.0000 [ 0.5673; 0.7540 ] 
#>   eta1 =~ y12      0.6493      0.0418   15.5165    0.0000 [ 0.5520; 0.7684 ] 
#>   eta1 =~ y13      0.7613      0.0281   27.1145    0.0000 [ 0.6785; 0.8237 ] 
#>   eta2 =~ y21      0.5165      0.0453   11.4008    0.0000 [ 0.3921; 0.6264 ] 
#>   eta2 =~ y22      0.7554      0.0327   23.0953    0.0000 [ 0.6742; 0.8433 ] 
#>   eta2 =~ y23      0.7997      0.0337   23.7243    0.0000 [ 0.7123; 0.8866 ] 
#>   eta3 =~ y31      0.8223      0.0360   22.8689    0.0000 [ 0.7191; 0.9050 ] 
#>   eta3 =~ y32      0.6581      0.0441   14.9297    0.0000 [ 0.5526; 0.7805 ] 
#>   eta3 =~ y33      0.7474      0.0310   24.1228    0.0000 [ 0.6729; 0.8332 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0190   20.8494    0.0000 [ 0.3460; 0.4441 ] 
#>   eta1 <~ y12      0.3873      0.0209   18.5348    0.0000 [ 0.3408; 0.4489 ] 
#>   eta1 <~ y13      0.4542      0.0199   22.8472    0.0000 [ 0.3974; 0.5003 ] 
#>   eta2 <~ y21      0.3058      0.0226   13.5045    0.0000 [ 0.2441; 0.3612 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9413    0.0000 [ 0.3977; 0.5031 ] 
#>   eta2 <~ y23      0.4735      0.0179   26.5076    0.0000 [ 0.4285; 0.5209 ] 
#>   eta3 <~ y31      0.4400      0.0199   22.0806    0.0000 [ 0.3821; 0.4851 ] 
#>   eta3 <~ y32      0.3521      0.0180   19.5862    0.0000 [ 0.3098; 0.4028 ] 
#>   eta3 <~ y33      0.3999      0.0171   23.4456    0.0000 [ 0.3580; 0.4462 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0349   19.2155    0.0000 [ 0.5767; 0.7574 ] 
#>   eta3 ~ eta1       0.6634      0.0413   16.0445    0.0000 [ 0.5648; 0.7786 ] 
#>   eta3 ~ eta2       0.3052      0.0792    3.8505    0.0001 [ 0.0850; 0.4948 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0527    3.8870    0.0001 [ 0.0575; 0.3301 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03493701 19.215540 2.743666e-82
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07951931  5.765980 8.118446e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07924946  3.850514 1.178704e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.57673010          0.7574046          0.5984256          0.7357091
#> 2         0.27223584          0.6834648          0.3216164          0.6340842
#> 3         0.08499553          0.4948290          0.1342085          0.4456160
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.6166629          0.7489671          0.6217009          0.7468957
#> 2          0.2988371          0.6458042          0.3075522          0.6004922
#> 3          0.1237562          0.4663234          0.1902414          0.4652871
```
