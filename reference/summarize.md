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
#>  Random seed                        = -1519168482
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
#>   eta2 ~ eta1      0.6713      0.0396   16.9329    0.0000 [ 0.5966; 0.7320 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3860    0.0000 [ 0.2730; 0.5632 ] 
#>   eta3 ~ eta2      0.3052      0.0839    3.6362    0.0003 [ 0.1904; 0.4934 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0353   18.7808    0.0000 [ 0.5819; 0.7042 ] 
#>   eta1 =~ y12      0.6493      0.0397   16.3408    0.0000 [ 0.5581; 0.7148 ] 
#>   eta1 =~ y13      0.7613      0.0326   23.3415    0.0000 [ 0.6970; 0.8195 ] 
#>   eta2 =~ y21      0.5165      0.0443   11.6641    0.0000 [ 0.4543; 0.5937 ] 
#>   eta2 =~ y22      0.7554      0.0305   24.8019    0.0000 [ 0.6758; 0.7806 ] 
#>   eta2 =~ y23      0.7997      0.0299   26.7211    0.0000 [ 0.7480; 0.8526 ] 
#>   eta3 =~ y31      0.8223      0.0275   29.9309    0.0000 [ 0.7719; 0.8671 ] 
#>   eta3 =~ y32      0.6581      0.0443   14.8527    0.0000 [ 0.5855; 0.7593 ] 
#>   eta3 =~ y33      0.7474      0.0389   19.2051    0.0000 [ 0.6757; 0.8212 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0212   18.6904    0.0000 [ 0.3529; 0.4297 ] 
#>   eta1 <~ y12      0.3873      0.0194   19.9245    0.0000 [ 0.3539; 0.4267 ] 
#>   eta1 <~ y13      0.4542      0.0197   23.1076    0.0000 [ 0.4295; 0.4983 ] 
#>   eta2 <~ y21      0.3058      0.0237   12.9204    0.0000 [ 0.2751; 0.3483 ] 
#>   eta2 <~ y22      0.4473      0.0177   25.2308    0.0000 [ 0.4068; 0.4790 ] 
#>   eta2 <~ y23      0.4735      0.0172   27.5382    0.0000 [ 0.4512; 0.5075 ] 
#>   eta3 <~ y31      0.4400      0.0160   27.4609    0.0000 [ 0.4158; 0.4716 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.1098    0.0000 [ 0.3212; 0.3935 ] 
#>   eta3 <~ y33      0.3999      0.0191   20.9047    0.0000 [ 0.3591; 0.4332 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0396   16.9329    0.0000 [ 0.5966; 0.7320 ] 
#>   eta3 ~ eta1       0.6634      0.0420   15.7926    0.0000 [ 0.5823; 0.7239 ] 
#>   eta3 ~ eta2       0.3052      0.0839    3.6362    0.0003 [ 0.1904; 0.4934 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0538    3.8057    0.0001 [ 0.1279; 0.3298 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03530572 18.78080  1.084260e-78
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03973357 16.34079  5.059359e-60
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03261766 23.34152 1.680503e-120
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04427731 11.66410  1.944553e-31
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03045687 24.80188 8.555597e-136
#> 6 eta2 =~ y23  Common factor 0.7996637 0.02992630 26.72110 2.676520e-157
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02747250 29.93092 7.794137e-197
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04430636 14.85269  6.682720e-50
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03891800 19.20510  3.354734e-82
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5819259          0.7042225
#> 2          0.5580779          0.7148127
#> 3          0.6969517          0.8194975
#> 4          0.4542950          0.5937020
#> 5          0.6758232          0.7805669
#> 6          0.7479881          0.8525811
#> 7          0.7718523          0.8671084
#> 8          0.5854512          0.7593458
#> 9          0.6757358          0.8212146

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
#>  Random seed                        = -1519168482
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
#>   eta2 ~ eta1      0.6713      0.0396   16.9329    0.0000 [ 0.5742; 0.7793 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3860    0.0000 [ 0.2395; 0.6797 ] 
#>   eta3 ~ eta2      0.3052      0.0839    3.6362    0.0003 [ 0.0767; 0.5107 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0353   18.7808    0.0000 [ 0.5776; 0.7602 ] 
#>   eta1 =~ y12      0.6493      0.0397   16.3408    0.0000 [ 0.5495; 0.7550 ] 
#>   eta1 =~ y13      0.7613      0.0326   23.3415    0.0000 [ 0.6803; 0.8490 ] 
#>   eta2 =~ y21      0.5165      0.0443   11.6641    0.0000 [ 0.3913; 0.6203 ] 
#>   eta2 =~ y22      0.7554      0.0305   24.8019    0.0000 [ 0.6918; 0.8493 ] 
#>   eta2 =~ y23      0.7997      0.0299   26.7211    0.0000 [ 0.7246; 0.8794 ] 
#>   eta3 =~ y31      0.8223      0.0275   29.9309    0.0000 [ 0.7450; 0.8871 ] 
#>   eta3 =~ y32      0.6581      0.0443   14.8527    0.0000 [ 0.5376; 0.7667 ] 
#>   eta3 =~ y33      0.7474      0.0389   19.2051    0.0000 [ 0.6472; 0.8485 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0212   18.6904    0.0000 [ 0.3410; 0.4505 ] 
#>   eta1 <~ y12      0.3873      0.0194   19.9245    0.0000 [ 0.3359; 0.4364 ] 
#>   eta1 <~ y13      0.4542      0.0197   23.1076    0.0000 [ 0.4015; 0.5032 ] 
#>   eta2 <~ y21      0.3058      0.0237   12.9204    0.0000 [ 0.2367; 0.3591 ] 
#>   eta2 <~ y22      0.4473      0.0177   25.2308    0.0000 [ 0.4079; 0.4995 ] 
#>   eta2 <~ y23      0.4735      0.0172   27.5382    0.0000 [ 0.4277; 0.5166 ] 
#>   eta3 <~ y31      0.4400      0.0160   27.4609    0.0000 [ 0.3988; 0.4817 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.1098    0.0000 [ 0.2989; 0.4053 ] 
#>   eta3 <~ y33      0.3999      0.0191   20.9047    0.0000 [ 0.3540; 0.4530 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0396   16.9329    0.0000 [ 0.5742; 0.7793 ] 
#>   eta3 ~ eta1       0.6634      0.0420   15.7926    0.0000 [ 0.5506; 0.7678 ] 
#>   eta3 ~ eta2       0.3052      0.0839    3.6362    0.0003 [ 0.0767; 0.5107 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0538    3.8057    0.0001 [ 0.0604; 0.3388 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03964674 16.932880 2.574666e-64
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08512877  5.386038 7.202789e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08391952  3.636235 2.766518e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.57423470          0.7792652          0.5988549          0.7546451
#> 2         0.23947228          0.6797102          0.2923362          0.6268462
#> 3         0.07672828          0.5107127          0.1288413          0.4585996
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5833298          0.7548960          0.5966022          0.7319743
#> 2          0.2355706          0.5683045          0.2730086          0.5632319
#> 3          0.1837954          0.5321747          0.1904460          0.4934043
```
