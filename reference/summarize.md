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
#>  Random seed                        = 323528406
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
#>   eta2 ~ eta1      0.6713      0.0445   15.0909    0.0000 [ 0.5876; 0.7554 ] 
#>   eta3 ~ eta1      0.4585      0.0909    5.0452    0.0000 [ 0.3491; 0.6225 ] 
#>   eta3 ~ eta2      0.3052      0.0986    3.0946    0.0020 [ 0.1140; 0.4658 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0480   13.8064    0.0000 [ 0.5773; 0.7306 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2835    0.0000 [ 0.5887; 0.7320 ] 
#>   eta1 =~ y13      0.7613      0.0273   27.8383    0.0000 [ 0.6953; 0.7919 ] 
#>   eta2 =~ y21      0.5165      0.0453   11.4062    0.0000 [ 0.4376; 0.5906 ] 
#>   eta2 =~ y22      0.7554      0.0335   22.5784    0.0000 [ 0.6922; 0.8088 ] 
#>   eta2 =~ y23      0.7997      0.0368   21.7255    0.0000 [ 0.7459; 0.8740 ] 
#>   eta3 =~ y31      0.8223      0.0307   26.8169    0.0000 [ 0.7734; 0.8869 ] 
#>   eta3 =~ y32      0.6581      0.0356   18.4925    0.0000 [ 0.6066; 0.7212 ] 
#>   eta3 =~ y33      0.7474      0.0373   20.0226    0.0000 [ 0.6906; 0.8178 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0220   17.9681    0.0000 [ 0.3616; 0.4360 ] 
#>   eta1 <~ y12      0.3873      0.0215   17.9972    0.0000 [ 0.3556; 0.4301 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.5641    0.0000 [ 0.4207; 0.4862 ] 
#>   eta2 <~ y21      0.3058      0.0244   12.5380    0.0000 [ 0.2707; 0.3452 ] 
#>   eta2 <~ y22      0.4473      0.0173   25.8543    0.0000 [ 0.4239; 0.4787 ] 
#>   eta2 <~ y23      0.4735      0.0179   26.4473    0.0000 [ 0.4445; 0.5129 ] 
#>   eta3 <~ y31      0.4400      0.0171   25.6911    0.0000 [ 0.4080; 0.4687 ] 
#>   eta3 <~ y32      0.3521      0.0153   22.9822    0.0000 [ 0.3258; 0.3819 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.6460    0.0000 [ 0.3639; 0.4214 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0445   15.0909    0.0000 [ 0.5876; 0.7554 ] 
#>   eta3 ~ eta1       0.6634      0.0419   15.8395    0.0000 [ 0.5966; 0.7563 ] 
#>   eta3 ~ eta2       0.3052      0.0986    3.0946    0.0020 [ 0.1140; 0.4658 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0677    3.0256    0.0025 [ 0.0806; 0.3114 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04802617 13.80643  2.331029e-43
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03987348 16.28345  1.293594e-59
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02734891 27.83825 1.494517e-170
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04527849 11.40618  3.894438e-30
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03345614 22.57845 7.058333e-113
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03680753 21.72555 1.176773e-104
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03066268 26.81687 2.054175e-158
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03558564 18.49254  2.371185e-76
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03732905 20.02259  3.500656e-89
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5773409          0.7306173
#> 2          0.5887053          0.7319666
#> 3          0.6953393          0.7919395
#> 4          0.4375645          0.5905550
#> 5          0.6922272          0.8087863
#> 6          0.7458712          0.8740097
#> 7          0.7734023          0.8869448
#> 8          0.6065817          0.7212217
#> 9          0.6906349          0.8177880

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
#>  Random seed                        = 323528406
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
#>   eta2 ~ eta1      0.6713      0.0445   15.0909    0.0000 [ 0.5523; 0.7824 ] 
#>   eta3 ~ eta1      0.4585      0.0909    5.0452    0.0000 [ 0.2338; 0.7037 ] 
#>   eta3 ~ eta2      0.3052      0.0986    3.0946    0.0020 [ 0.0369; 0.5469 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0480   13.8064    0.0000 [ 0.5415; 0.7899 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2835    0.0000 [ 0.5455; 0.7517 ] 
#>   eta1 =~ y13      0.7613      0.0273   27.8383    0.0000 [ 0.6976; 0.8390 ] 
#>   eta2 =~ y21      0.5165      0.0453   11.4062    0.0000 [ 0.4023; 0.6365 ] 
#>   eta2 =~ y22      0.7554      0.0335   22.5784    0.0000 [ 0.6671; 0.8401 ] 
#>   eta2 =~ y23      0.7997      0.0368   21.7255    0.0000 [ 0.7055; 0.8959 ] 
#>   eta3 =~ y31      0.8223      0.0307   26.8169    0.0000 [ 0.7354; 0.8939 ] 
#>   eta3 =~ y32      0.6581      0.0356   18.4925    0.0000 [ 0.5588; 0.7428 ] 
#>   eta3 =~ y33      0.7474      0.0373   20.0226    0.0000 [ 0.6488; 0.8418 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0220   17.9681    0.0000 [ 0.3381; 0.4520 ] 
#>   eta1 <~ y12      0.3873      0.0215   17.9972    0.0000 [ 0.3290; 0.4403 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.5641    0.0000 [ 0.4033; 0.5074 ] 
#>   eta2 <~ y21      0.3058      0.0244   12.5380    0.0000 [ 0.2444; 0.3705 ] 
#>   eta2 <~ y22      0.4473      0.0173   25.8543    0.0000 [ 0.4012; 0.4906 ] 
#>   eta2 <~ y23      0.4735      0.0179   26.4473    0.0000 [ 0.4275; 0.5201 ] 
#>   eta3 <~ y31      0.4400      0.0171   25.6911    0.0000 [ 0.3968; 0.4853 ] 
#>   eta3 <~ y32      0.3521      0.0153   22.9822    0.0000 [ 0.3129; 0.3922 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.6460    0.0000 [ 0.3558; 0.4513 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0445   15.0909    0.0000 [ 0.5523; 0.7824 ] 
#>   eta3 ~ eta1       0.6634      0.0419   15.8395    0.0000 [ 0.5553; 0.7719 ] 
#>   eta3 ~ eta2       0.3052      0.0986    3.0946    0.0020 [ 0.0369; 0.5469 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0677    3.0256    0.0025 [ 0.0198; 0.3699 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04448606 15.09087 1.859715e-51
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09087998  5.04519 4.530703e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09860729  3.09461 1.970717e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55234515          0.7824019         0.57997047          0.7547766
#> 2         0.23376128          0.7037412         0.29019668          0.6473058
#> 3         0.03694959          0.5468908         0.09818356          0.4856568
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5861807          0.7747331          0.5876382          0.7554477
#> 2          0.3420389          0.6797998          0.3490804          0.6225098
#> 3          0.0355471          0.4698557          0.1139680          0.4658370
```
