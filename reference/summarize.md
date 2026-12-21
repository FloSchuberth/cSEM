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
#>  Random seed                        = -1382200748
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
#>   eta2 ~ eta1      0.6713      0.0492   13.6511    0.0000 [ 0.5725; 0.7450 ] 
#>   eta3 ~ eta1      0.4585      0.0871    5.2653    0.0000 [ 0.3178; 0.6433 ] 
#>   eta3 ~ eta2      0.3052      0.0942    3.2391    0.0012 [ 0.1371; 0.4586 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0360   18.3966    0.0000 [ 0.6027; 0.7485 ] 
#>   eta1 =~ y12      0.6493      0.0273   23.7439    0.0000 [ 0.5910; 0.6975 ] 
#>   eta1 =~ y13      0.7613      0.0279   27.2475    0.0000 [ 0.7079; 0.8127 ] 
#>   eta2 =~ y21      0.5165      0.0517    9.9910    0.0000 [ 0.4086; 0.5980 ] 
#>   eta2 =~ y22      0.7554      0.0336   22.4965    0.0000 [ 0.7029; 0.8030 ] 
#>   eta2 =~ y23      0.7997      0.0391   20.4551    0.0000 [ 0.7328; 0.8826 ] 
#>   eta3 =~ y31      0.8223      0.0319   25.8082    0.0000 [ 0.7515; 0.8692 ] 
#>   eta3 =~ y32      0.6581      0.0331   19.9077    0.0000 [ 0.5890; 0.7008 ] 
#>   eta3 =~ y33      0.7474      0.0349   21.4013    0.0000 [ 0.6958; 0.8119 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0170   23.2957    0.0000 [ 0.3702; 0.4273 ] 
#>   eta1 <~ y12      0.3873      0.0150   25.8960    0.0000 [ 0.3593; 0.4093 ] 
#>   eta1 <~ y13      0.4542      0.0197   23.0066    0.0000 [ 0.4191; 0.4897 ] 
#>   eta2 <~ y21      0.3058      0.0285   10.7284    0.0000 [ 0.2503; 0.3612 ] 
#>   eta2 <~ y22      0.4473      0.0181   24.6953    0.0000 [ 0.4186; 0.4878 ] 
#>   eta2 <~ y23      0.4735      0.0244   19.4003    0.0000 [ 0.4386; 0.5347 ] 
#>   eta3 <~ y31      0.4400      0.0156   28.2882    0.0000 [ 0.4158; 0.4653 ] 
#>   eta3 <~ y32      0.3521      0.0179   19.6529    0.0000 [ 0.3171; 0.3825 ] 
#>   eta3 <~ y33      0.3999      0.0165   24.2523    0.0000 [ 0.3703; 0.4308 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0492   13.6511    0.0000 [ 0.5725; 0.7450 ] 
#>   eta3 ~ eta1       0.6634      0.0439   15.1232    0.0000 [ 0.5639; 0.7162 ] 
#>   eta3 ~ eta2       0.3052      0.0942    3.2391    0.0012 [ 0.1371; 0.4586 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0611    3.3543    0.0008 [ 0.0962; 0.3104 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03604303 18.396620  1.398179e-75
#> 2 eta1 =~ y12  Common factor 0.6492779 0.02734508 23.743865 1.271385e-124
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02794183 27.247528 1.777814e-163
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05169203  9.990995  1.668974e-23
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03357794 22.496544 4.486956e-112
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03909355 20.455130  5.407815e-93
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03186115 25.808151 7.182836e-147
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03305592 19.907745  3.486564e-88
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03492421 21.401320 1.298798e-101
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6026538          0.7485136
#> 2          0.5910079          0.6975306
#> 3          0.7078776          0.8127299
#> 4          0.4086118          0.5980213
#> 5          0.7028941          0.8030276
#> 6          0.7327592          0.8826034
#> 7          0.7514896          0.8692294
#> 8          0.5889641          0.7008115
#> 9          0.6957631          0.8119466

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
#>  Random seed                        = -1382200748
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
#>   eta2 ~ eta1      0.6713      0.0492   13.6511    0.0000 [ 0.5485; 0.8028 ] 
#>   eta3 ~ eta1      0.4585      0.0871    5.2653    0.0000 [ 0.2360; 0.6863 ] 
#>   eta3 ~ eta2      0.3052      0.0942    3.2391    0.0012 [ 0.0647; 0.5519 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0360   18.3966    0.0000 [ 0.5694; 0.7558 ] 
#>   eta1 =~ y12      0.6493      0.0273   23.7439    0.0000 [ 0.5827; 0.7241 ] 
#>   eta1 =~ y13      0.7613      0.0279   27.2475    0.0000 [ 0.6905; 0.8350 ] 
#>   eta2 =~ y21      0.5165      0.0517    9.9910    0.0000 [ 0.3917; 0.6591 ] 
#>   eta2 =~ y22      0.7554      0.0336   22.4965    0.0000 [ 0.6701; 0.8437 ] 
#>   eta2 =~ y23      0.7997      0.0391   20.4551    0.0000 [ 0.6955; 0.8977 ] 
#>   eta3 =~ y31      0.8223      0.0319   25.8082    0.0000 [ 0.7414; 0.9062 ] 
#>   eta3 =~ y32      0.6581      0.0331   19.9077    0.0000 [ 0.5790; 0.7500 ] 
#>   eta3 =~ y33      0.7474      0.0349   21.4013    0.0000 [ 0.6536; 0.8342 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0170   23.2957    0.0000 [ 0.3503; 0.4381 ] 
#>   eta1 <~ y12      0.3873      0.0150   25.8960    0.0000 [ 0.3499; 0.4272 ] 
#>   eta1 <~ y13      0.4542      0.0197   23.0066    0.0000 [ 0.4023; 0.5044 ] 
#>   eta2 <~ y21      0.3058      0.0285   10.7284    0.0000 [ 0.2366; 0.3840 ] 
#>   eta2 <~ y22      0.4473      0.0181   24.6953    0.0000 [ 0.3999; 0.4935 ] 
#>   eta2 <~ y23      0.4735      0.0244   19.4003    0.0000 [ 0.4069; 0.5331 ] 
#>   eta3 <~ y31      0.4400      0.0156   28.2882    0.0000 [ 0.3995; 0.4799 ] 
#>   eta3 <~ y32      0.3521      0.0179   19.6529    0.0000 [ 0.3083; 0.4010 ] 
#>   eta3 <~ y33      0.3999      0.0165   24.2523    0.0000 [ 0.3545; 0.4397 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0492   13.6511    0.0000 [ 0.5485; 0.8028 ] 
#>   eta3 ~ eta1       0.6634      0.0439   15.1232    0.0000 [ 0.5577; 0.7846 ] 
#>   eta3 ~ eta2       0.3052      0.0942    3.2391    0.0012 [ 0.0647; 0.5519 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0611    3.3543    0.0008 [ 0.0520; 0.3679 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04917796 13.651104 1.988435e-42
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08708105  5.265287 1.399702e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09420879  3.239094 1.199100e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54848509          0.8028057          0.5790240          0.7722668
#> 2         0.23599860          0.6863326          0.2900749          0.6322563
#> 3         0.06467833          0.5518730          0.1231809          0.4933704
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.56186922          0.7581527          0.5725136          0.7450042
#> 2         0.29597994          0.6439524          0.3177690          0.6432597
#> 3         0.07977432          0.4618506          0.1371310          0.4585928
```
