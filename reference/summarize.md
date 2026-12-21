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
#>  Random seed                        = -1040743411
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
#>   eta2 ~ eta1      0.6713      0.0451   14.8804    0.0000 [ 0.5903; 0.7638 ] 
#>   eta3 ~ eta1      0.4585      0.0783    5.8569    0.0000 [ 0.3353; 0.6105 ] 
#>   eta3 ~ eta2      0.3052      0.0806    3.7874    0.0002 [ 0.1665; 0.4529 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0316   20.9732    0.0000 [ 0.6200; 0.7179 ] 
#>   eta1 =~ y12      0.6493      0.0413   15.7356    0.0000 [ 0.5643; 0.7213 ] 
#>   eta1 =~ y13      0.7613      0.0299   25.5055    0.0000 [ 0.6864; 0.8027 ] 
#>   eta2 =~ y21      0.5165      0.0527    9.7906    0.0000 [ 0.4400; 0.6289 ] 
#>   eta2 =~ y22      0.7554      0.0372   20.2854    0.0000 [ 0.6960; 0.8184 ] 
#>   eta2 =~ y23      0.7997      0.0272   29.4403    0.0000 [ 0.7523; 0.8445 ] 
#>   eta3 =~ y31      0.8223      0.0321   25.6356    0.0000 [ 0.7430; 0.8537 ] 
#>   eta3 =~ y32      0.6581      0.0359   18.3400    0.0000 [ 0.5894; 0.7249 ] 
#>   eta3 =~ y33      0.7474      0.0330   22.6409    0.0000 [ 0.6872; 0.8107 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0210   18.8219    0.0000 [ 0.3653; 0.4311 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.3816    0.0000 [ 0.3533; 0.4207 ] 
#>   eta1 <~ y13      0.4542      0.0168   27.0522    0.0000 [ 0.4170; 0.4794 ] 
#>   eta2 <~ y21      0.3058      0.0280   10.9370    0.0000 [ 0.2692; 0.3717 ] 
#>   eta2 <~ y22      0.4473      0.0228   19.6213    0.0000 [ 0.4048; 0.4905 ] 
#>   eta2 <~ y23      0.4735      0.0138   34.3112    0.0000 [ 0.4459; 0.4989 ] 
#>   eta3 <~ y31      0.4400      0.0149   29.4485    0.0000 [ 0.4127; 0.4673 ] 
#>   eta3 <~ y32      0.3521      0.0172   20.5260    0.0000 [ 0.3198; 0.3898 ] 
#>   eta3 <~ y33      0.3999      0.0177   22.5380    0.0000 [ 0.3609; 0.4346 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0451   14.8804    0.0000 [ 0.5903; 0.7638 ] 
#>   eta3 ~ eta1       0.6634      0.0361   18.3775    0.0000 [ 0.6151; 0.7303 ] 
#>   eta3 ~ eta2       0.3052      0.0806    3.7874    0.0002 [ 0.1665; 0.4529 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0603    3.3999    0.0007 [ 0.1152; 0.3203 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03161510 20.973203  1.152389e-97
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04126180 15.735572  8.627419e-56
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02985020 25.505550 1.710720e-143
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05274981  9.790648  1.235021e-22
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03723791 20.285449  1.728783e-91
#> 6 eta2 =~ y23  Common factor 0.7996637 0.02716223 29.440281 1.676634e-190
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03207567 25.635550 6.127804e-145
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03588170 18.339957  3.971134e-75
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03301215 22.640878 1.715919e-113
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6200118          0.7179362
#> 2          0.5643328          0.7213159
#> 3          0.6863575          0.8026741
#> 4          0.4399604          0.6288784
#> 5          0.6959634          0.8184331
#> 6          0.7522742          0.8445202
#> 7          0.7430370          0.8536774
#> 8          0.5893581          0.7248662
#> 9          0.6871556          0.8106514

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
#>  Random seed                        = -1040743411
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
#>   eta2 ~ eta1      0.6713      0.0451   14.8804    0.0000 [ 0.5466; 0.7799 ] 
#>   eta3 ~ eta1      0.4585      0.0783    5.8569    0.0000 [ 0.2423; 0.6472 ] 
#>   eta3 ~ eta2      0.3052      0.0806    3.7874    0.0002 [ 0.0961; 0.5128 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0316   20.9732    0.0000 [ 0.5783; 0.7418 ] 
#>   eta1 =~ y12      0.6493      0.0413   15.7356    0.0000 [ 0.5429; 0.7563 ] 
#>   eta1 =~ y13      0.7613      0.0299   25.5055    0.0000 [ 0.6930; 0.8473 ] 
#>   eta2 =~ y21      0.5165      0.0527    9.7906    0.0000 [ 0.3739; 0.6467 ] 
#>   eta2 =~ y22      0.7554      0.0372   20.2854    0.0000 [ 0.6514; 0.8440 ] 
#>   eta2 =~ y23      0.7997      0.0272   29.4403    0.0000 [ 0.7240; 0.8644 ] 
#>   eta3 =~ y31      0.8223      0.0321   25.6356    0.0000 [ 0.7569; 0.9228 ] 
#>   eta3 =~ y32      0.6581      0.0359   18.3400    0.0000 [ 0.5679; 0.7535 ] 
#>   eta3 =~ y33      0.7474      0.0330   22.6409    0.0000 [ 0.6629; 0.8336 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0210   18.8219    0.0000 [ 0.3376; 0.4463 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.3816    0.0000 [ 0.3371; 0.4353 ] 
#>   eta1 <~ y13      0.4542      0.0168   27.0522    0.0000 [ 0.4141; 0.5010 ] 
#>   eta2 <~ y21      0.3058      0.0280   10.9370    0.0000 [ 0.2346; 0.3792 ] 
#>   eta2 <~ y22      0.4473      0.0228   19.6213    0.0000 [ 0.3902; 0.5081 ] 
#>   eta2 <~ y23      0.4735      0.0138   34.3112    0.0000 [ 0.4415; 0.5128 ] 
#>   eta3 <~ y31      0.4400      0.0149   29.4485    0.0000 [ 0.4046; 0.4818 ] 
#>   eta3 <~ y32      0.3521      0.0172   20.5260    0.0000 [ 0.3042; 0.3929 ] 
#>   eta3 <~ y33      0.3999      0.0177   22.5380    0.0000 [ 0.3487; 0.4404 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0451   14.8804    0.0000 [ 0.5466; 0.7799 ] 
#>   eta3 ~ eta1       0.6634      0.0361   18.3775    0.0000 [ 0.5525; 0.7392 ] 
#>   eta3 ~ eta2       0.3052      0.0806    3.7874    0.0002 [ 0.0961; 0.5128 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0603    3.3999    0.0007 [ 0.0453; 0.3569 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04511523 14.880416 4.417467e-50
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07828495  5.856896 4.715993e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08056993  3.787407 1.522276e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54661951          0.7799300          0.5746355          0.7519140
#> 2         0.24232591          0.6471715          0.2909399          0.5985574
#> 3         0.09611097          0.5127732          0.1461440          0.4627402
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5756104          0.7741675          0.5903473          0.7637629
#> 2          0.3274119          0.6117917          0.3353013          0.6104520
#> 3          0.1466512          0.4585891          0.1665028          0.4529306
```
