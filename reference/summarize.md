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
#>  Random seed                        = 916102988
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
#>   eta2 ~ eta1      0.6713      0.0416   16.1521    0.0000 [ 0.5970; 0.7457 ] 
#>   eta3 ~ eta1      0.4585      0.0636    7.2130    0.0000 [ 0.3208; 0.5669 ] 
#>   eta3 ~ eta2      0.3052      0.0672    4.5410    0.0000 [ 0.2097; 0.4527 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0464   14.3001    0.0000 [ 0.5671; 0.7425 ] 
#>   eta1 =~ y12      0.6493      0.0348   18.6625    0.0000 [ 0.5788; 0.7123 ] 
#>   eta1 =~ y13      0.7613      0.0347   21.9326    0.0000 [ 0.6895; 0.8122 ] 
#>   eta2 =~ y21      0.5165      0.0495   10.4315    0.0000 [ 0.4440; 0.6149 ] 
#>   eta2 =~ y22      0.7554      0.0342   22.0576    0.0000 [ 0.6879; 0.8038 ] 
#>   eta2 =~ y23      0.7997      0.0365   21.9380    0.0000 [ 0.7503; 0.8810 ] 
#>   eta3 =~ y31      0.8223      0.0345   23.8053    0.0000 [ 0.7481; 0.8784 ] 
#>   eta3 =~ y32      0.6581      0.0360   18.2675    0.0000 [ 0.6096; 0.7495 ] 
#>   eta3 =~ y33      0.7474      0.0422   17.7024    0.0000 [ 0.6684; 0.8096 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0229   17.2754    0.0000 [ 0.3588; 0.4493 ] 
#>   eta1 <~ y12      0.3873      0.0204   19.0163    0.0000 [ 0.3524; 0.4202 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.6493    0.0000 [ 0.4261; 0.4886 ] 
#>   eta2 <~ y21      0.3058      0.0260   11.7581    0.0000 [ 0.2675; 0.3532 ] 
#>   eta2 <~ y22      0.4473      0.0238   18.8290    0.0000 [ 0.4119; 0.4788 ] 
#>   eta2 <~ y23      0.4735      0.0158   29.9126    0.0000 [ 0.4377; 0.4958 ] 
#>   eta3 <~ y31      0.4400      0.0156   28.1242    0.0000 [ 0.4088; 0.4707 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.8953    0.0000 [ 0.3212; 0.3940 ] 
#>   eta3 <~ y33      0.3999      0.0215   18.6437    0.0000 [ 0.3590; 0.4373 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0416   16.1521    0.0000 [ 0.5970; 0.7457 ] 
#>   eta3 ~ eta1       0.6634      0.0361   18.3752    0.0000 [ 0.5856; 0.7295 ] 
#>   eta3 ~ eta2       0.3052      0.0672    4.5410    0.0000 [ 0.2097; 0.4527 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0463    4.4280    0.0000 [ 0.1398; 0.3022 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04636835 14.30005  2.186451e-46
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03479054 18.66248  9.997273e-78
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03471303 21.93257 1.270553e-106
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04950906 10.43152  1.780165e-25
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03424611 22.05762 8.072100e-108
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03645104 21.93802 1.126962e-106
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03454175 23.80532 2.941875e-125
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03602408 18.26747  1.502546e-74
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04222158 17.70242  4.016771e-70
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5670762          0.7425110
#> 2          0.5788336          0.7123088
#> 3          0.6894609          0.8121939
#> 4          0.4440445          0.6148674
#> 5          0.6878832          0.8038392
#> 6          0.7503385          0.8810459
#> 7          0.7480668          0.8784232
#> 8          0.6096423          0.7495159
#> 9          0.6683774          0.8096040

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
#>  Random seed                        = 916102988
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
#>   eta2 ~ eta1      0.6713      0.0416   16.1521    0.0000 [ 0.5633; 0.7783 ] 
#>   eta3 ~ eta1      0.4585      0.0636    7.2130    0.0000 [ 0.3123; 0.6411 ] 
#>   eta3 ~ eta2      0.3052      0.0672    4.5410    0.0000 [ 0.1109; 0.4584 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0464   14.3001    0.0000 [ 0.5437; 0.7835 ] 
#>   eta1 =~ y12      0.6493      0.0348   18.6625    0.0000 [ 0.5653; 0.7452 ] 
#>   eta1 =~ y13      0.7613      0.0347   21.9326    0.0000 [ 0.6687; 0.8482 ] 
#>   eta2 =~ y21      0.5165      0.0495   10.4315    0.0000 [ 0.3802; 0.6362 ] 
#>   eta2 =~ y22      0.7554      0.0342   22.0576    0.0000 [ 0.6640; 0.8411 ] 
#>   eta2 =~ y23      0.7997      0.0365   21.9380    0.0000 [ 0.6990; 0.8875 ] 
#>   eta3 =~ y31      0.8223      0.0345   23.8053    0.0000 [ 0.7341; 0.9127 ] 
#>   eta3 =~ y32      0.6581      0.0360   18.2675    0.0000 [ 0.5613; 0.7476 ] 
#>   eta3 =~ y33      0.7474      0.0422   17.7024    0.0000 [ 0.6463; 0.8646 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0229   17.2754    0.0000 [ 0.3361; 0.4546 ] 
#>   eta1 <~ y12      0.3873      0.0204   19.0163    0.0000 [ 0.3374; 0.4427 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.6493    0.0000 [ 0.3996; 0.5033 ] 
#>   eta2 <~ y21      0.3058      0.0260   11.7581    0.0000 [ 0.2379; 0.3724 ] 
#>   eta2 <~ y22      0.4473      0.0238   18.8290    0.0000 [ 0.3897; 0.5125 ] 
#>   eta2 <~ y23      0.4735      0.0158   29.9126    0.0000 [ 0.4350; 0.5169 ] 
#>   eta3 <~ y31      0.4400      0.0156   28.1242    0.0000 [ 0.3986; 0.4795 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.8953    0.0000 [ 0.3007; 0.3971 ] 
#>   eta3 <~ y33      0.3999      0.0215   18.6437    0.0000 [ 0.3474; 0.4583 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0416   16.1521    0.0000 [ 0.5633; 0.7783 ] 
#>   eta3 ~ eta1       0.6634      0.0361   18.3752    0.0000 [ 0.5747; 0.7614 ] 
#>   eta3 ~ eta2       0.3052      0.0672    4.5410    0.0000 [ 0.1109; 0.4584 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0463    4.4280    0.0000 [ 0.0717; 0.3110 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04156334 16.152057 1.098363e-58
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.06356686  7.212985 5.473856e-13
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.06719949  4.540974 5.599501e-06
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5633233          0.7782655          0.5891337          0.7524551
#> 2          0.3123468          0.6410787          0.3518211          0.6016044
#> 3          0.1109045          0.4584223          0.1526346          0.4166922
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5887975          0.7551549          0.5969816          0.7456993
#> 2          0.3017195          0.5947535          0.3207768          0.5669319
#> 3          0.1689623          0.4585136          0.2096925          0.4527021
```
