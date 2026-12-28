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
#>  Random seed                        = 1893129846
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
#>   eta2 ~ eta1      0.6713      0.0484   13.8602    0.0000 [ 0.5736; 0.7408 ] 
#>   eta3 ~ eta1      0.4585      0.0905    5.0659    0.0000 [ 0.3247; 0.6612 ] 
#>   eta3 ~ eta2      0.3052      0.0924    3.3040    0.0010 [ 0.0910; 0.4588 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0359   18.4484    0.0000 [ 0.5955; 0.7321 ] 
#>   eta1 =~ y12      0.6493      0.0368   17.6213    0.0000 [ 0.5909; 0.7036 ] 
#>   eta1 =~ y13      0.7613      0.0334   22.8038    0.0000 [ 0.6998; 0.8258 ] 
#>   eta2 =~ y21      0.5165      0.0576    8.9694    0.0000 [ 0.4141; 0.6179 ] 
#>   eta2 =~ y22      0.7554      0.0393   19.2069    0.0000 [ 0.6871; 0.8141 ] 
#>   eta2 =~ y23      0.7997      0.0376   21.2736    0.0000 [ 0.7340; 0.8776 ] 
#>   eta3 =~ y31      0.8223      0.0253   32.4688    0.0000 [ 0.7769; 0.8633 ] 
#>   eta3 =~ y32      0.6581      0.0431   15.2767    0.0000 [ 0.5880; 0.7385 ] 
#>   eta3 =~ y33      0.7474      0.0360   20.7577    0.0000 [ 0.6990; 0.8140 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0194   20.3790    0.0000 [ 0.3462; 0.4304 ] 
#>   eta1 <~ y12      0.3873      0.0178   21.7772    0.0000 [ 0.3548; 0.4191 ] 
#>   eta1 <~ y13      0.4542      0.0186   24.4369    0.0000 [ 0.4164; 0.4827 ] 
#>   eta2 <~ y21      0.3058      0.0312    9.8030    0.0000 [ 0.2559; 0.3715 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.7242    0.0000 [ 0.4059; 0.4884 ] 
#>   eta2 <~ y23      0.4735      0.0195   24.2386    0.0000 [ 0.4427; 0.5048 ] 
#>   eta3 <~ y31      0.4400      0.0178   24.7815    0.0000 [ 0.4038; 0.4636 ] 
#>   eta3 <~ y32      0.3521      0.0182   19.3347    0.0000 [ 0.3166; 0.3773 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.7672    0.0000 [ 0.3686; 0.4254 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0484   13.8602    0.0000 [ 0.5736; 0.7408 ] 
#>   eta3 ~ eta1       0.6634      0.0414   16.0364    0.0000 [ 0.6009; 0.7493 ] 
#>   eta3 ~ eta2       0.3052      0.0924    3.3040    0.0010 [ 0.0910; 0.4588 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0606    3.3798    0.0007 [ 0.0627; 0.2947 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03594184 18.448411  5.370087e-76
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03684624 17.621280  1.691330e-69
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03338681 22.803793 4.204583e-115
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05757954  8.969415  2.980935e-19
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03932903 19.206871  3.242269e-82
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03758953 21.273576 1.994794e-100
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02532519 32.468752 2.945290e-231
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04307666 15.276692  1.093529e-52
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03600715 20.757661  1.045326e-95
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5954671          0.7320691
#> 2          0.5909370          0.7035886
#> 3          0.6998203          0.8257951
#> 4          0.4140719          0.6178803
#> 5          0.6871026          0.8141227
#> 6          0.7340094          0.8776209
#> 7          0.7768866          0.8632639
#> 8          0.5879769          0.7385489
#> 9          0.6990080          0.8140085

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
#>  Random seed                        = 1893129846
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
#>   eta2 ~ eta1      0.6713      0.0484   13.8602    0.0000 [ 0.5461; 0.7966 ] 
#>   eta3 ~ eta1      0.4585      0.0905    5.0659    0.0000 [ 0.2166; 0.6847 ] 
#>   eta3 ~ eta2      0.3052      0.0924    3.3040    0.0010 [ 0.0621; 0.5397 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0359   18.4484    0.0000 [ 0.5675; 0.7534 ] 
#>   eta1 =~ y12      0.6493      0.0368   17.6213    0.0000 [ 0.5544; 0.7449 ] 
#>   eta1 =~ y13      0.7613      0.0334   22.8038    0.0000 [ 0.6824; 0.8550 ] 
#>   eta2 =~ y21      0.5165      0.0576    8.9694    0.0000 [ 0.3667; 0.6644 ] 
#>   eta2 =~ y22      0.7554      0.0393   19.2069    0.0000 [ 0.6554; 0.8588 ] 
#>   eta2 =~ y23      0.7997      0.0376   21.2736    0.0000 [ 0.7021; 0.8965 ] 
#>   eta3 =~ y31      0.8223      0.0253   32.4688    0.0000 [ 0.7567; 0.8877 ] 
#>   eta3 =~ y32      0.6581      0.0431   15.2767    0.0000 [ 0.5404; 0.7632 ] 
#>   eta3 =~ y33      0.7474      0.0360   20.7577    0.0000 [ 0.6423; 0.8285 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0194   20.3790    0.0000 [ 0.3424; 0.4428 ] 
#>   eta1 <~ y12      0.3873      0.0178   21.7772    0.0000 [ 0.3403; 0.4323 ] 
#>   eta1 <~ y13      0.4542      0.0186   24.4369    0.0000 [ 0.4089; 0.5050 ] 
#>   eta2 <~ y21      0.3058      0.0312    9.8030    0.0000 [ 0.2251; 0.3864 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.7242    0.0000 [ 0.3899; 0.5071 ] 
#>   eta2 <~ y23      0.4735      0.0195   24.2386    0.0000 [ 0.4231; 0.5241 ] 
#>   eta3 <~ y31      0.4400      0.0178   24.7815    0.0000 [ 0.3994; 0.4912 ] 
#>   eta3 <~ y32      0.3521      0.0182   19.3347    0.0000 [ 0.3064; 0.4006 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.7672    0.0000 [ 0.3533; 0.4441 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0484   13.8602    0.0000 [ 0.5461; 0.7966 ] 
#>   eta3 ~ eta1       0.6634      0.0414   16.0364    0.0000 [ 0.5470; 0.7609 ] 
#>   eta3 ~ eta2       0.3052      0.0924    3.3040    0.0010 [ 0.0621; 0.5397 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0606    3.3798    0.0007 [ 0.0466; 0.3600 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04843598 13.860222 1.103320e-43
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09050851  5.065897 4.064822e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09235840  3.303989 9.531962e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54612190          0.7966054          0.5762001          0.7665273
#> 2         0.21664581          0.6847047          0.2728505          0.6285000
#> 3         0.06205807          0.5396836          0.1194116          0.4823301
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.54471905          0.7525553         0.57360294          0.7407915
#> 2         0.30930917          0.6667357         0.32474978          0.6612179
#> 3         0.07038231          0.4714729         0.09099889          0.4588027
```
