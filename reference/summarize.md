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
#>  Random seed                        = 1853792345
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
#>   eta2 ~ eta1      0.6713      0.0371   18.0903    0.0000 [ 0.6030; 0.7319 ] 
#>   eta3 ~ eta1      0.4585      0.0669    6.8512    0.0000 [ 0.3303; 0.5706 ] 
#>   eta3 ~ eta2      0.3052      0.0662    4.6063    0.0000 [ 0.1908; 0.4240 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0387   17.1340    0.0000 [ 0.5780; 0.7161 ] 
#>   eta1 =~ y12      0.6493      0.0442   14.7003    0.0000 [ 0.5417; 0.7062 ] 
#>   eta1 =~ y13      0.7613      0.0372   20.4786    0.0000 [ 0.6926; 0.8267 ] 
#>   eta2 =~ y21      0.5165      0.0548    9.4205    0.0000 [ 0.4179; 0.6065 ] 
#>   eta2 =~ y22      0.7554      0.0308   24.5565    0.0000 [ 0.6954; 0.8115 ] 
#>   eta2 =~ y23      0.7997      0.0321   24.9210    0.0000 [ 0.7342; 0.8439 ] 
#>   eta3 =~ y31      0.8223      0.0291   28.2990    0.0000 [ 0.7626; 0.8642 ] 
#>   eta3 =~ y32      0.6581      0.0386   17.0673    0.0000 [ 0.6002; 0.7239 ] 
#>   eta3 =~ y33      0.7474      0.0446   16.7492    0.0000 [ 0.6577; 0.8181 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0202   19.6173    0.0000 [ 0.3637; 0.4411 ] 
#>   eta1 <~ y12      0.3873      0.0223   17.3325    0.0000 [ 0.3460; 0.4345 ] 
#>   eta1 <~ y13      0.4542      0.0237   19.2002    0.0000 [ 0.4186; 0.5054 ] 
#>   eta2 <~ y21      0.3058      0.0281   10.8837    0.0000 [ 0.2571; 0.3470 ] 
#>   eta2 <~ y22      0.4473      0.0186   24.0426    0.0000 [ 0.4175; 0.4903 ] 
#>   eta2 <~ y23      0.4735      0.0195   24.2779    0.0000 [ 0.4386; 0.5189 ] 
#>   eta3 <~ y31      0.4400      0.0202   21.7685    0.0000 [ 0.4121; 0.4762 ] 
#>   eta3 <~ y32      0.3521      0.0188   18.7479    0.0000 [ 0.3199; 0.3905 ] 
#>   eta3 <~ y33      0.3999      0.0179   22.3424    0.0000 [ 0.3616; 0.4308 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0371   18.0903    0.0000 [ 0.6030; 0.7319 ] 
#>   eta3 ~ eta1       0.6634      0.0368   18.0188    0.0000 [ 0.5893; 0.7378 ] 
#>   eta3 ~ eta2       0.3052      0.0662    4.6063    0.0000 [ 0.1908; 0.4240 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0429    4.7764    0.0000 [ 0.1343; 0.2832 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03869901 17.134027  8.272543e-66
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04416764 14.700309  6.416611e-49
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03717758 20.478629  3.339273e-93
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05482238  9.420511  4.488985e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03076123 24.556488 3.687109e-133
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03208789 24.921040 4.401415e-137
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02905672 28.299040 3.551191e-176
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03855736 17.067270  2.600814e-65
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04462456 16.749164  5.742773e-63
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5780405          0.7161435
#> 2          0.5417280          0.7061842
#> 3          0.6925945          0.8267411
#> 4          0.4179150          0.6065030
#> 5          0.6953812          0.8114961
#> 6          0.7342227          0.8439114
#> 7          0.7626217          0.8642367
#> 8          0.6002317          0.7238507
#> 9          0.6577327          0.8180668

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
#>  Random seed                        = 1853792345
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
#>   eta2 ~ eta1      0.6713      0.0371   18.0903    0.0000 [ 0.5780; 0.7699 ] 
#>   eta3 ~ eta1      0.4585      0.0669    6.8512    0.0000 [ 0.2916; 0.6377 ] 
#>   eta3 ~ eta2      0.3052      0.0662    4.6063    0.0000 [ 0.1203; 0.4629 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0387   17.1340    0.0000 [ 0.5656; 0.7657 ] 
#>   eta1 =~ y12      0.6493      0.0442   14.7003    0.0000 [ 0.5405; 0.7689 ] 
#>   eta1 =~ y13      0.7613      0.0372   20.4786    0.0000 [ 0.6694; 0.8617 ] 
#>   eta2 =~ y21      0.5165      0.0548    9.4205    0.0000 [ 0.3796; 0.6631 ] 
#>   eta2 =~ y22      0.7554      0.0308   24.5565    0.0000 [ 0.6774; 0.8365 ] 
#>   eta2 =~ y23      0.7997      0.0321   24.9210    0.0000 [ 0.7192; 0.8851 ] 
#>   eta3 =~ y31      0.8223      0.0291   28.2990    0.0000 [ 0.7475; 0.8978 ] 
#>   eta3 =~ y32      0.6581      0.0386   17.0673    0.0000 [ 0.5538; 0.7532 ] 
#>   eta3 =~ y33      0.7474      0.0446   16.7492    0.0000 [ 0.6351; 0.8659 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0202   19.6173    0.0000 [ 0.3418; 0.4461 ] 
#>   eta1 <~ y12      0.3873      0.0223   17.3325    0.0000 [ 0.3298; 0.4453 ] 
#>   eta1 <~ y13      0.4542      0.0237   19.2002    0.0000 [ 0.3916; 0.5140 ] 
#>   eta2 <~ y21      0.3058      0.0281   10.8837    0.0000 [ 0.2349; 0.3802 ] 
#>   eta2 <~ y22      0.4473      0.0186   24.0426    0.0000 [ 0.3977; 0.4939 ] 
#>   eta2 <~ y23      0.4735      0.0195   24.2779    0.0000 [ 0.4220; 0.5229 ] 
#>   eta3 <~ y31      0.4400      0.0202   21.7685    0.0000 [ 0.3881; 0.4926 ] 
#>   eta3 <~ y32      0.3521      0.0188   18.7479    0.0000 [ 0.3015; 0.3986 ] 
#>   eta3 <~ y33      0.3999      0.0179   22.3424    0.0000 [ 0.3559; 0.4485 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0371   18.0903    0.0000 [ 0.5780; 0.7699 ] 
#>   eta3 ~ eta1       0.6634      0.0368   18.0188    0.0000 [ 0.5669; 0.7572 ] 
#>   eta3 ~ eta2       0.3052      0.0662    4.6063    0.0000 [ 0.1203; 0.4629 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0429    4.7764    0.0000 [ 0.0865; 0.3083 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03711020 18.090266 3.802507e-73
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.06692392  6.851164 7.325150e-12
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.06624709  4.606257 4.099819e-06
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5780102          0.7699233          0.6010552          0.7468783
#> 2          0.2916128          0.6377055          0.3331717          0.5961465
#> 3          0.1203379          0.4629305          0.1614766          0.4217918
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5953609          0.7386270          0.6030375          0.7318728
#> 2          0.3167506          0.5939869          0.3302780          0.5705888
#> 3          0.1850741          0.4265864          0.1908268          0.4240387
```
