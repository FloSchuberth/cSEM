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
#>  Random seed                        = 1366066065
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
#>   eta2 ~ eta1      0.6713      0.0354   18.9717    0.0000 [ 0.6061; 0.7500 ] 
#>   eta3 ~ eta1      0.4585      0.0831    5.5206    0.0000 [ 0.2941; 0.6615 ] 
#>   eta3 ~ eta2      0.3052      0.0849    3.5926    0.0003 [ 0.0988; 0.4769 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0441   15.0460    0.0000 [ 0.5988; 0.7729 ] 
#>   eta1 =~ y12      0.6493      0.0403   16.1042    0.0000 [ 0.5884; 0.7232 ] 
#>   eta1 =~ y13      0.7613      0.0418   18.2197    0.0000 [ 0.6891; 0.8504 ] 
#>   eta2 =~ y21      0.5165      0.0518    9.9637    0.0000 [ 0.4305; 0.6037 ] 
#>   eta2 =~ y22      0.7554      0.0319   23.6908    0.0000 [ 0.7167; 0.8241 ] 
#>   eta2 =~ y23      0.7997      0.0336   23.8053    0.0000 [ 0.7487; 0.8582 ] 
#>   eta3 =~ y31      0.8223      0.0394   20.8904    0.0000 [ 0.7599; 0.8873 ] 
#>   eta3 =~ y32      0.6581      0.0429   15.3477    0.0000 [ 0.5820; 0.7283 ] 
#>   eta3 =~ y33      0.7474      0.0457   16.3550    0.0000 [ 0.6705; 0.7982 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0239   16.5689    0.0000 [ 0.3438; 0.4411 ] 
#>   eta1 <~ y12      0.3873      0.0207   18.7180    0.0000 [ 0.3547; 0.4282 ] 
#>   eta1 <~ y13      0.4542      0.0249   18.2162    0.0000 [ 0.4146; 0.5007 ] 
#>   eta2 <~ y21      0.3058      0.0249   12.3016    0.0000 [ 0.2645; 0.3491 ] 
#>   eta2 <~ y22      0.4473      0.0215   20.7958    0.0000 [ 0.4183; 0.4914 ] 
#>   eta2 <~ y23      0.4735      0.0207   22.8346    0.0000 [ 0.4343; 0.5028 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9866    0.0000 [ 0.4117; 0.4872 ] 
#>   eta3 <~ y32      0.3521      0.0200   17.5785    0.0000 [ 0.3188; 0.3846 ] 
#>   eta3 <~ y33      0.3999      0.0225   17.7642    0.0000 [ 0.3543; 0.4382 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0354   18.9717    0.0000 [ 0.6061; 0.7500 ] 
#>   eta3 ~ eta1       0.6634      0.0389   17.0332    0.0000 [ 0.5999; 0.7318 ] 
#>   eta3 ~ eta2       0.3052      0.0849    3.5926    0.0003 [ 0.0988; 0.4769 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0579    3.5357    0.0004 [ 0.0699; 0.3249 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04406965 15.045954  3.670025e-51
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04031733 16.104189  2.384042e-58
#> 3 eta1 =~ y13  Common factor 0.7613458 0.04178705 18.219661  3.603811e-74
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05183349  9.963728  2.196685e-23
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03188529 23.690788 4.486976e-124
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03359180 23.805328 2.941338e-125
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03936151 20.890393  6.547825e-97
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04287723 15.347748  3.666952e-53
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04570009 16.354980  4.008376e-60
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5988201          0.7728514
#> 2          0.5883660          0.7232023
#> 3          0.6890727          0.8504404
#> 4          0.4304760          0.6036510
#> 5          0.7166664          0.8240776
#> 6          0.7487465          0.8581985
#> 7          0.7598836          0.8872591
#> 8          0.5820276          0.7282634
#> 9          0.6705454          0.7982226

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
#>  Random seed                        = 1366066065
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
#>   eta2 ~ eta1      0.6713      0.0354   18.9717    0.0000 [ 0.5684; 0.7514 ] 
#>   eta3 ~ eta1      0.4585      0.0831    5.5206    0.0000 [ 0.2397; 0.6692 ] 
#>   eta3 ~ eta2      0.3052      0.0849    3.5926    0.0003 [ 0.0946; 0.5339 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0441   15.0460    0.0000 [ 0.5404; 0.7683 ] 
#>   eta1 =~ y12      0.6493      0.0403   16.1042    0.0000 [ 0.5419; 0.7504 ] 
#>   eta1 =~ y13      0.7613      0.0418   18.2197    0.0000 [ 0.6519; 0.8680 ] 
#>   eta2 =~ y21      0.5165      0.0518    9.9637    0.0000 [ 0.3831; 0.6512 ] 
#>   eta2 =~ y22      0.7554      0.0319   23.6908    0.0000 [ 0.6652; 0.8301 ] 
#>   eta2 =~ y23      0.7997      0.0336   23.8053    0.0000 [ 0.7073; 0.8811 ] 
#>   eta3 =~ y31      0.8223      0.0394   20.8904    0.0000 [ 0.7187; 0.9223 ] 
#>   eta3 =~ y32      0.6581      0.0429   15.3477    0.0000 [ 0.5429; 0.7647 ] 
#>   eta3 =~ y33      0.7474      0.0457   16.3550    0.0000 [ 0.6358; 0.8721 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0239   16.5689    0.0000 [ 0.3327; 0.4562 ] 
#>   eta1 <~ y12      0.3873      0.0207   18.7180    0.0000 [ 0.3359; 0.4429 ] 
#>   eta1 <~ y13      0.4542      0.0249   18.2162    0.0000 [ 0.3933; 0.5222 ] 
#>   eta2 <~ y21      0.3058      0.0249   12.3016    0.0000 [ 0.2455; 0.3741 ] 
#>   eta2 <~ y22      0.4473      0.0215   20.7958    0.0000 [ 0.3915; 0.5027 ] 
#>   eta2 <~ y23      0.4735      0.0207   22.8346    0.0000 [ 0.4214; 0.5287 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9866    0.0000 [ 0.3848; 0.4932 ] 
#>   eta3 <~ y32      0.3521      0.0200   17.5785    0.0000 [ 0.2982; 0.4017 ] 
#>   eta3 <~ y33      0.3999      0.0225   17.7642    0.0000 [ 0.3453; 0.4617 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0354   18.9717    0.0000 [ 0.5684; 0.7514 ] 
#>   eta3 ~ eta1       0.6634      0.0389   17.0332    0.0000 [ 0.5620; 0.7634 ] 
#>   eta3 ~ eta2       0.3052      0.0849    3.5926    0.0003 [ 0.0946; 0.5339 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0579    3.5357    0.0004 [ 0.0584; 0.3580 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03538612 18.971662 2.925111e-80
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08305320  5.520640 3.377678e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08493875  3.592602 3.273922e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5683546          0.7513516          0.5903290          0.7293773
#> 2          0.2397328          0.6692371          0.2913079          0.6176620
#> 3          0.0946001          0.5338553          0.1473461          0.4811094
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5976801          0.7539825         0.60609381          0.7500336
#> 2          0.2863083          0.6614798         0.29412297          0.6614555
#> 3          0.0904039          0.4858503         0.09881449          0.4769155
```
