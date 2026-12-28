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
#>  Random seed                        = -1957974217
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
#>   eta2 ~ eta1      0.6713      0.0422   15.9149    0.0000 [ 0.5954; 0.7403 ] 
#>   eta3 ~ eta1      0.4585      0.0711    6.4446    0.0000 [ 0.3796; 0.5953 ] 
#>   eta3 ~ eta2      0.3052      0.0778    3.9198    0.0001 [ 0.1557; 0.3846 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0479   13.8549    0.0000 [ 0.5750; 0.7349 ] 
#>   eta1 =~ y12      0.6493      0.0373   17.3942    0.0000 [ 0.5862; 0.7359 ] 
#>   eta1 =~ y13      0.7613      0.0305   24.9770    0.0000 [ 0.6968; 0.7971 ] 
#>   eta2 =~ y21      0.5165      0.0580    8.9007    0.0000 [ 0.4066; 0.6204 ] 
#>   eta2 =~ y22      0.7554      0.0396   19.0538    0.0000 [ 0.6874; 0.8218 ] 
#>   eta2 =~ y23      0.7997      0.0347   23.0540    0.0000 [ 0.7326; 0.8683 ] 
#>   eta3 =~ y31      0.8223      0.0299   27.5033    0.0000 [ 0.7717; 0.8766 ] 
#>   eta3 =~ y32      0.6581      0.0337   19.5351    0.0000 [ 0.5992; 0.7179 ] 
#>   eta3 =~ y33      0.7474      0.0394   18.9607    0.0000 [ 0.6713; 0.8207 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0203   19.4980    0.0000 [ 0.3427; 0.4267 ] 
#>   eta1 <~ y12      0.3873      0.0197   19.6237    0.0000 [ 0.3644; 0.4318 ] 
#>   eta1 <~ y13      0.4542      0.0211   21.4882    0.0000 [ 0.4181; 0.4896 ] 
#>   eta2 <~ y21      0.3058      0.0276   11.0655    0.0000 [ 0.2548; 0.3516 ] 
#>   eta2 <~ y22      0.4473      0.0248   18.0585    0.0000 [ 0.4052; 0.4844 ] 
#>   eta2 <~ y23      0.4735      0.0222   21.3546    0.0000 [ 0.4237; 0.5064 ] 
#>   eta3 <~ y31      0.4400      0.0150   29.4179    0.0000 [ 0.4106; 0.4664 ] 
#>   eta3 <~ y32      0.3521      0.0169   20.8080    0.0000 [ 0.3255; 0.3788 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.6143    0.0000 [ 0.3767; 0.4391 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0422   15.9149    0.0000 [ 0.5954; 0.7403 ] 
#>   eta3 ~ eta1       0.6634      0.0353   18.8081    0.0000 [ 0.6262; 0.7331 ] 
#>   eta3 ~ eta2       0.3052      0.0778    3.9198    0.0001 [ 0.1557; 0.3846 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0506    4.0509    0.0001 [ 0.1048; 0.2748 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04785809 13.854916  1.187960e-43
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03732722 17.394223  9.125534e-68
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03048183 24.977039 1.086086e-137
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05802385  8.900733  5.547921e-19
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03964504 19.053774  6.113213e-81
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03468652 23.054016 1.340597e-117
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02989738 27.503326 1.601979e-166
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03368645 19.535120  5.521612e-85
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03941960 18.960725  3.601461e-80
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5749652          0.7348992
#> 2          0.5861860          0.7358543
#> 3          0.6968416          0.7970657
#> 4          0.4066153          0.6204001
#> 5          0.6873512          0.8217552
#> 6          0.7326210          0.8682896
#> 7          0.7717250          0.8765505
#> 8          0.5991900          0.7179327
#> 9          0.6713023          0.8207051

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
#>  Random seed                        = -1957974217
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
#>   eta2 ~ eta1      0.6713      0.0422   15.9149    0.0000 [ 0.5606; 0.7788 ] 
#>   eta3 ~ eta1      0.4585      0.0711    6.4446    0.0000 [ 0.2552; 0.6231 ] 
#>   eta3 ~ eta2      0.3052      0.0778    3.9198    0.0001 [ 0.1202; 0.5228 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0479   13.8549    0.0000 [ 0.5487; 0.7962 ] 
#>   eta1 =~ y12      0.6493      0.0373   17.3942    0.0000 [ 0.5366; 0.7296 ] 
#>   eta1 =~ y13      0.7613      0.0305   24.9770    0.0000 [ 0.6938; 0.8514 ] 
#>   eta2 =~ y21      0.5165      0.0580    8.9007    0.0000 [ 0.3655; 0.6656 ] 
#>   eta2 =~ y22      0.7554      0.0396   19.0538    0.0000 [ 0.6528; 0.8579 ] 
#>   eta2 =~ y23      0.7997      0.0347   23.0540    0.0000 [ 0.7112; 0.8906 ] 
#>   eta3 =~ y31      0.8223      0.0299   27.5033    0.0000 [ 0.7460; 0.9006 ] 
#>   eta3 =~ y32      0.6581      0.0337   19.5351    0.0000 [ 0.5722; 0.7464 ] 
#>   eta3 =~ y33      0.7474      0.0394   18.9607    0.0000 [ 0.6413; 0.8451 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0203   19.4980    0.0000 [ 0.3479; 0.4528 ] 
#>   eta1 <~ y12      0.3873      0.0197   19.6237    0.0000 [ 0.3254; 0.4275 ] 
#>   eta1 <~ y13      0.4542      0.0211   21.4882    0.0000 [ 0.4046; 0.5139 ] 
#>   eta2 <~ y21      0.3058      0.0276   11.0655    0.0000 [ 0.2346; 0.3775 ] 
#>   eta2 <~ y22      0.4473      0.0248   18.0585    0.0000 [ 0.3833; 0.5114 ] 
#>   eta2 <~ y23      0.4735      0.0222   21.3546    0.0000 [ 0.4170; 0.5317 ] 
#>   eta3 <~ y31      0.4400      0.0150   29.4179    0.0000 [ 0.4026; 0.4799 ] 
#>   eta3 <~ y32      0.3521      0.0169   20.8080    0.0000 [ 0.3096; 0.3971 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.6143    0.0000 [ 0.3506; 0.4463 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0422   15.9149    0.0000 [ 0.5606; 0.7788 ] 
#>   eta3 ~ eta1       0.6634      0.0353   18.8081    0.0000 [ 0.5644; 0.7468 ] 
#>   eta3 ~ eta2       0.3052      0.0778    3.9198    0.0001 [ 0.1202; 0.5228 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0506    4.0509    0.0001 [ 0.0856; 0.3472 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04218257 15.914948 4.990862e-57
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07114561  6.444625 1.158868e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07784953  3.919756 8.863881e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5606056          0.7787500          0.5868005          0.7525552
#> 2          0.2551957          0.6231207          0.2993763          0.5789401
#> 3          0.1201577          0.5227515          0.1685014          0.4744079
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.58564707          0.7487631          0.5953754          0.7403326
#> 2         0.35534125          0.6387952          0.3795531          0.5953494
#> 3         0.04690113          0.4313763          0.1557128          0.3845893
```
