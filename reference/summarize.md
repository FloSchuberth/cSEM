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
#>  Random seed                        = -514203003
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
#>   eta2 ~ eta1      0.6713      0.0437   15.3765    0.0000 [ 0.6029; 0.7443 ] 
#>   eta3 ~ eta1      0.4585      0.0910    5.0386    0.0000 [ 0.2495; 0.5763 ] 
#>   eta3 ~ eta2      0.3052      0.0926    3.2964    0.0010 [ 0.1770; 0.5068 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0370   17.9190    0.0000 [ 0.5974; 0.7335 ] 
#>   eta1 =~ y12      0.6493      0.0330   19.6736    0.0000 [ 0.5890; 0.7115 ] 
#>   eta1 =~ y13      0.7613      0.0373   20.4299    0.0000 [ 0.6835; 0.8187 ] 
#>   eta2 =~ y21      0.5165      0.0636    8.1247    0.0000 [ 0.3665; 0.6089 ] 
#>   eta2 =~ y22      0.7554      0.0370   20.3891    0.0000 [ 0.6915; 0.8391 ] 
#>   eta2 =~ y23      0.7997      0.0363   22.0062    0.0000 [ 0.7219; 0.8560 ] 
#>   eta3 =~ y31      0.8223      0.0321   25.5861    0.0000 [ 0.7779; 0.8741 ] 
#>   eta3 =~ y32      0.6581      0.0403   16.3450    0.0000 [ 0.5941; 0.7302 ] 
#>   eta3 =~ y33      0.7474      0.0341   21.9342    0.0000 [ 0.6842; 0.7992 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0180   21.9400    0.0000 [ 0.3686; 0.4392 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7148    0.0000 [ 0.3614; 0.4220 ] 
#>   eta1 <~ y13      0.4542      0.0210   21.6644    0.0000 [ 0.4106; 0.4790 ] 
#>   eta2 <~ y21      0.3058      0.0329    9.3088    0.0000 [ 0.2343; 0.3533 ] 
#>   eta2 <~ y22      0.4473      0.0212   21.1387    0.0000 [ 0.4075; 0.4863 ] 
#>   eta2 <~ y23      0.4735      0.0269   17.6029    0.0000 [ 0.4304; 0.5184 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9567    0.0000 [ 0.4091; 0.4692 ] 
#>   eta3 <~ y32      0.3521      0.0173   20.3722    0.0000 [ 0.3255; 0.3837 ] 
#>   eta3 <~ y33      0.3999      0.0144   27.8369    0.0000 [ 0.3741; 0.4243 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0437   15.3765    0.0000 [ 0.6029; 0.7443 ] 
#>   eta3 ~ eta1       0.6634      0.0423   15.7004    0.0000 [ 0.5724; 0.7220 ] 
#>   eta3 ~ eta2       0.3052      0.0926    3.2964    0.0010 [ 0.1770; 0.5068 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0619    3.3074    0.0009 [ 0.1099; 0.3232 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03700364 17.919044  8.375447e-72
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03300258 19.673550  3.634203e-86
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03726621 20.429922  9.064639e-93
#> 4 eta2 =~ y21  Common factor 0.5164548 0.06356604  8.124697  4.484828e-16
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03704868 20.389057  2.091364e-92
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03633808 22.006218 2.510846e-107
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03213770 25.586066 2.180408e-144
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04026112 16.345023  4.719929e-60
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03407570 21.934229 1.224953e-106
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5973554          0.7335058
#> 2          0.5890258          0.7114927
#> 3          0.6834617          0.8186717
#> 4          0.3664606          0.6089295
#> 5          0.6915071          0.8390883
#> 6          0.7218576          0.8559502
#> 7          0.7779012          0.8741381
#> 8          0.5941465          0.7301798
#> 9          0.6842071          0.7992489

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
#>  Random seed                        = -514203003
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
#>   eta2 ~ eta1      0.6713      0.0437   15.3765    0.0000 [ 0.5558; 0.7815 ] 
#>   eta3 ~ eta1      0.4585      0.0910    5.0386    0.0000 [ 0.2371; 0.7077 ] 
#>   eta3 ~ eta2      0.3052      0.0926    3.2964    0.0010 [ 0.0517; 0.5305 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0370   17.9190    0.0000 [ 0.5600; 0.7514 ] 
#>   eta1 =~ y12      0.6493      0.0330   19.6736    0.0000 [ 0.5582; 0.7289 ] 
#>   eta1 =~ y13      0.7613      0.0373   20.4299    0.0000 [ 0.6703; 0.8631 ] 
#>   eta2 =~ y21      0.5165      0.0636    8.1247    0.0000 [ 0.3487; 0.6774 ] 
#>   eta2 =~ y22      0.7554      0.0370   20.3891    0.0000 [ 0.6696; 0.8612 ] 
#>   eta2 =~ y23      0.7997      0.0363   22.0062    0.0000 [ 0.7156; 0.9035 ] 
#>   eta3 =~ y31      0.8223      0.0321   25.5861    0.0000 [ 0.7357; 0.9019 ] 
#>   eta3 =~ y32      0.6581      0.0403   16.3450    0.0000 [ 0.5519; 0.7601 ] 
#>   eta3 =~ y33      0.7474      0.0341   21.9342    0.0000 [ 0.6596; 0.8358 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0180   21.9400    0.0000 [ 0.3469; 0.4402 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7148    0.0000 [ 0.3377; 0.4344 ] 
#>   eta1 <~ y13      0.4542      0.0210   21.6644    0.0000 [ 0.4057; 0.5141 ] 
#>   eta2 <~ y21      0.3058      0.0329    9.3088    0.0000 [ 0.2159; 0.3858 ] 
#>   eta2 <~ y22      0.4473      0.0212   21.1387    0.0000 [ 0.3934; 0.5029 ] 
#>   eta2 <~ y23      0.4735      0.0269   17.6029    0.0000 [ 0.4041; 0.5432 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9567    0.0000 [ 0.3853; 0.4939 ] 
#>   eta3 <~ y32      0.3521      0.0173   20.3722    0.0000 [ 0.3079; 0.3973 ] 
#>   eta3 <~ y33      0.3999      0.0144   27.8369    0.0000 [ 0.3646; 0.4389 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0437   15.3765    0.0000 [ 0.5558; 0.7815 ] 
#>   eta3 ~ eta1       0.6634      0.0423   15.7004    0.0000 [ 0.5582; 0.7767 ] 
#>   eta3 ~ eta2       0.3052      0.0926    3.2964    0.0010 [ 0.0517; 0.5305 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0619    3.3074    0.0009 [ 0.0349; 0.3552 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04365961 15.376533 2.352096e-53
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09099866  5.038610 4.689245e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09257112  3.296397 9.793364e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55575449          0.7815373          0.5828666          0.7544252
#> 2         0.23708130          0.7076750          0.2935904          0.6511659
#> 3         0.05172957          0.5304551          0.1092152          0.4729695
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5923573          0.7514181          0.6028504          0.7442836
#> 2          0.2382423          0.6281632          0.2495244          0.5762548
#> 3          0.1262677          0.5096688          0.1770375          0.5067639
```
