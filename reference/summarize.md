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
#>  Random seed                        = 1534472668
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
#>   eta2 ~ eta1      0.6713      0.0436   15.4128    0.0000 [ 0.5803; 0.7623 ] 
#>   eta3 ~ eta1      0.4585      0.0782    5.8623    0.0000 [ 0.3484; 0.6198 ] 
#>   eta3 ~ eta2      0.3052      0.0907    3.3628    0.0008 [ 0.1127; 0.4414 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0551   12.0321    0.0000 [ 0.5566; 0.7418 ] 
#>   eta1 =~ y12      0.6493      0.0378   17.1579    0.0000 [ 0.5846; 0.7164 ] 
#>   eta1 =~ y13      0.7613      0.0297   25.6423    0.0000 [ 0.7218; 0.8165 ] 
#>   eta2 =~ y21      0.5165      0.0529    9.7557    0.0000 [ 0.4117; 0.6034 ] 
#>   eta2 =~ y22      0.7554      0.0343   22.0496    0.0000 [ 0.6946; 0.8051 ] 
#>   eta2 =~ y23      0.7997      0.0318   25.1697    0.0000 [ 0.7421; 0.8619 ] 
#>   eta3 =~ y31      0.8223      0.0324   25.4046    0.0000 [ 0.7638; 0.8811 ] 
#>   eta3 =~ y32      0.6581      0.0303   21.7318    0.0000 [ 0.5743; 0.6884 ] 
#>   eta3 =~ y33      0.7474      0.0419   17.8368    0.0000 [ 0.6920; 0.8254 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0252   15.7094    0.0000 [ 0.3496; 0.4361 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.4590    0.0000 [ 0.3549; 0.4142 ] 
#>   eta1 <~ y13      0.4542      0.0229   19.8065    0.0000 [ 0.4181; 0.4988 ] 
#>   eta2 <~ y21      0.3058      0.0269   11.3813    0.0000 [ 0.2585; 0.3454 ] 
#>   eta2 <~ y22      0.4473      0.0195   22.9680    0.0000 [ 0.4167; 0.4793 ] 
#>   eta2 <~ y23      0.4735      0.0204   23.2049    0.0000 [ 0.4465; 0.5125 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.4559    0.0000 [ 0.4185; 0.4684 ] 
#>   eta3 <~ y32      0.3521      0.0166   21.1621    0.0000 [ 0.3087; 0.3733 ] 
#>   eta3 <~ y33      0.3999      0.0175   22.8722    0.0000 [ 0.3759; 0.4468 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0436   15.4128    0.0000 [ 0.5803; 0.7623 ] 
#>   eta3 ~ eta1       0.6634      0.0335   19.8315    0.0000 [ 0.5964; 0.7084 ] 
#>   eta3 ~ eta2       0.3052      0.0907    3.3628    0.0008 [ 0.1127; 0.4414 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0597    3.4339    0.0006 [ 0.0829; 0.2944 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.05510848 12.03208  2.410005e-33
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03784134 17.15790  5.486087e-66
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02969105 25.64227 5.157168e-145
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05293883  9.75569  1.744109e-22
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03425862 22.04956 9.645011e-108
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03177092 25.16968 8.607534e-140
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03236727 25.40459 2.243642e-142
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03028141 21.73178 1.027424e-104
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04190352 17.83679  3.661511e-71
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5566381          0.7417989
#> 2          0.5846416          0.7164044
#> 3          0.7217617          0.8164596
#> 4          0.4116725          0.6033996
#> 5          0.6945601          0.8051199
#> 6          0.7420682          0.8619189
#> 7          0.7638103          0.8811486
#> 8          0.5742897          0.6884368
#> 9          0.6920297          0.8253530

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
#>  Random seed                        = 1534472668
#> 
#>  Construct details:
#>  ------------------
#>  Name  Modeled as     Order         Mode      
#> 
#>  eta1  Common factor  First order   "modeA"   
#>  eta2  Common factor  First order   "modeA"   
#>  eta3  Common factor  First order   "modeA"   
#> 
#> ----------------------------------- Estimates ----------------------------------By default, only the first confidence interval is printed.
#> All intervals are in the estimate tables of the summarize() output, e.g., `$Estimates$Path_estimates`.
#> 
#> 
#> 
#> Estimated path coefficients:
#> ============================
#>                                                              CI_standard_t   
#>   Path           Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1      0.6713      0.0436   15.4128    0.0000 [ 0.5444; 0.7696 ] 
#>   eta3 ~ eta1      0.4585      0.0782    5.8623    0.0000 [ 0.2430; 0.6475 ] 
#>   eta3 ~ eta2      0.3052      0.0907    3.3628    0.0008 [ 0.0860; 0.5553 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0551   12.0321    0.0000 [ 0.5170; 0.8020 ] 
#>   eta1 =~ y12      0.6493      0.0378   17.1579    0.0000 [ 0.5531; 0.7488 ] 
#>   eta1 =~ y13      0.7613      0.0297   25.6423    0.0000 [ 0.6772; 0.8308 ] 
#>   eta2 =~ y21      0.5165      0.0529    9.7557    0.0000 [ 0.3806; 0.6544 ] 
#>   eta2 =~ y22      0.7554      0.0343   22.0496    0.0000 [ 0.6716; 0.8487 ] 
#>   eta2 =~ y23      0.7997      0.0318   25.1697    0.0000 [ 0.7173; 0.8816 ] 
#>   eta3 =~ y31      0.8223      0.0324   25.4046    0.0000 [ 0.7353; 0.9027 ] 
#>   eta3 =~ y32      0.6581      0.0303   21.7318    0.0000 [ 0.5992; 0.7558 ] 
#>   eta3 =~ y33      0.7474      0.0419   17.8368    0.0000 [ 0.6314; 0.8481 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0252   15.7094    0.0000 [ 0.3316; 0.4618 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.4590    0.0000 [ 0.3446; 0.4379 ] 
#>   eta1 <~ y13      0.4542      0.0229   19.8065    0.0000 [ 0.3934; 0.5120 ] 
#>   eta2 <~ y21      0.3058      0.0269   11.3813    0.0000 [ 0.2364; 0.3753 ] 
#>   eta2 <~ y22      0.4473      0.0195   22.9680    0.0000 [ 0.3983; 0.4990 ] 
#>   eta2 <~ y23      0.4735      0.0204   23.2049    0.0000 [ 0.4190; 0.5245 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.4559    0.0000 [ 0.3913; 0.4807 ] 
#>   eta3 <~ y32      0.3521      0.0166   21.1621    0.0000 [ 0.3178; 0.4038 ] 
#>   eta3 <~ y33      0.3999      0.0175   22.8722    0.0000 [ 0.3489; 0.4393 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0436   15.4128    0.0000 [ 0.5444; 0.7696 ] 
#>   eta3 ~ eta1       0.6634      0.0335   19.8315    0.0000 [ 0.5712; 0.7442 ] 
#>   eta3 ~ eta2       0.3052      0.0907    3.3628    0.0008 [ 0.0860; 0.5553 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0597    3.4339    0.0006 [ 0.0582; 0.3667 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04355677 15.412839 1.341840e-53
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07821310  5.862276 4.565647e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09074327  3.362796 7.715735e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5443652          0.7696162          0.5714134          0.7425679
#> 2          0.2430247          0.6474987          0.2915941          0.5989293
#> 3          0.0860016          0.5552746          0.1423521          0.4989241
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.56666320          0.7768798          0.5802874          0.7622789
#> 2         0.34225023          0.6360631          0.3483560          0.6197829
#> 3         0.09624091          0.4580159          0.1127472          0.4413580
```
