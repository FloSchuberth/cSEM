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
#>  Random seed                        = -792109425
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
#>   eta2 ~ eta1      0.6713      0.0487   13.7990    0.0000 [ 0.5848; 0.7576 ] 
#>   eta3 ~ eta1      0.4585      0.0865    5.3024    0.0000 [ 0.2697; 0.6232 ] 
#>   eta3 ~ eta2      0.3052      0.0835    3.6560    0.0003 [ 0.1364; 0.4583 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0433   15.3212    0.0000 [ 0.5763; 0.7265 ] 
#>   eta1 =~ y12      0.6493      0.0280   23.2046    0.0000 [ 0.6016; 0.6896 ] 
#>   eta1 =~ y13      0.7613      0.0322   23.6473    0.0000 [ 0.7077; 0.8111 ] 
#>   eta2 =~ y21      0.5165      0.0413   12.5099    0.0000 [ 0.4539; 0.6041 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.2849    0.0000 [ 0.6862; 0.7959 ] 
#>   eta2 =~ y23      0.7997      0.0297   26.9008    0.0000 [ 0.7505; 0.8475 ] 
#>   eta3 =~ y31      0.8223      0.0366   22.4937    0.0000 [ 0.7667; 0.9139 ] 
#>   eta3 =~ y32      0.6581      0.0379   17.3588    0.0000 [ 0.5975; 0.7166 ] 
#>   eta3 =~ y33      0.7474      0.0436   17.1562    0.0000 [ 0.6793; 0.8290 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0187   21.1909    0.0000 [ 0.3573; 0.4263 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.4086    0.0000 [ 0.3584; 0.4217 ] 
#>   eta1 <~ y13      0.4542      0.0182   24.9558    0.0000 [ 0.4264; 0.4869 ] 
#>   eta2 <~ y21      0.3058      0.0185   16.5158    0.0000 [ 0.2812; 0.3503 ] 
#>   eta2 <~ y22      0.4473      0.0187   23.8598    0.0000 [ 0.4149; 0.4810 ] 
#>   eta2 <~ y23      0.4735      0.0188   25.1836    0.0000 [ 0.4424; 0.5168 ] 
#>   eta3 <~ y31      0.4400      0.0186   23.6517    0.0000 [ 0.4074; 0.4690 ] 
#>   eta3 <~ y32      0.3521      0.0208   16.9571    0.0000 [ 0.3120; 0.3884 ] 
#>   eta3 <~ y33      0.3999      0.0184   21.7883    0.0000 [ 0.3674; 0.4394 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0487   13.7990    0.0000 [ 0.5848; 0.7576 ] 
#>   eta3 ~ eta1       0.6634      0.0468   14.1708    0.0000 [ 0.5684; 0.7280 ] 
#>   eta3 ~ eta2       0.3052      0.0835    3.6560    0.0003 [ 0.1364; 0.4583 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0602    3.4023    0.0007 [ 0.0966; 0.3175 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04327793 15.32120  5.518783e-53
#> 2 eta1 =~ y12  Common factor 0.6492779 0.02798053 23.20463 4.088712e-119
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03219594 23.64726 1.259387e-123
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04128375 12.50988  6.592215e-36
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03389689 22.28487 5.180983e-110
#> 6 eta2 =~ y23  Common factor 0.7996637 0.02972645 26.90075 2.152223e-159
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03655584 22.49374 4.780055e-112
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03790981 17.35880  1.692166e-67
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04356573 17.15624  5.645204e-66
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5763019          0.7265474
#> 2          0.6016218          0.6895885
#> 3          0.7077233          0.8110833
#> 4          0.4539011          0.6041460
#> 5          0.6862466          0.7959446
#> 6          0.7505155          0.8475446
#> 7          0.7666637          0.9138651
#> 8          0.5975187          0.7166091
#> 9          0.6792511          0.8289754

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
#>  Random seed                        = -792109425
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
#>   eta2 ~ eta1      0.6713      0.0487   13.7990    0.0000 [ 0.5464; 0.7980 ] 
#>   eta3 ~ eta1      0.4585      0.0865    5.3024    0.0000 [ 0.2429; 0.6900 ] 
#>   eta3 ~ eta2      0.3052      0.0835    3.6560    0.0003 [ 0.0831; 0.5148 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0433   15.3212    0.0000 [ 0.5634; 0.7872 ] 
#>   eta1 =~ y12      0.6493      0.0280   23.2046    0.0000 [ 0.5729; 0.7176 ] 
#>   eta1 =~ y13      0.7613      0.0322   23.6473    0.0000 [ 0.6828; 0.8493 ] 
#>   eta2 =~ y21      0.5165      0.0413   12.5099    0.0000 [ 0.3981; 0.6116 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.2849    0.0000 [ 0.6776; 0.8529 ] 
#>   eta2 =~ y23      0.7997      0.0297   26.9008    0.0000 [ 0.7256; 0.8793 ] 
#>   eta3 =~ y31      0.8223      0.0366   22.4937    0.0000 [ 0.7320; 0.9211 ] 
#>   eta3 =~ y32      0.6581      0.0379   17.3588    0.0000 [ 0.5612; 0.7572 ] 
#>   eta3 =~ y33      0.7474      0.0436   17.1562    0.0000 [ 0.6255; 0.8508 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0187   21.1909    0.0000 [ 0.3514; 0.4480 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.4086    0.0000 [ 0.3322; 0.4303 ] 
#>   eta1 <~ y13      0.4542      0.0182   24.9558    0.0000 [ 0.4058; 0.4999 ] 
#>   eta2 <~ y21      0.3058      0.0185   16.5158    0.0000 [ 0.2508; 0.3466 ] 
#>   eta2 <~ y22      0.4473      0.0187   23.8598    0.0000 [ 0.4038; 0.5008 ] 
#>   eta2 <~ y23      0.4735      0.0188   25.1836    0.0000 [ 0.4256; 0.5228 ] 
#>   eta3 <~ y31      0.4400      0.0186   23.6517    0.0000 [ 0.3955; 0.4917 ] 
#>   eta3 <~ y32      0.3521      0.0208   16.9571    0.0000 [ 0.3000; 0.4074 ] 
#>   eta3 <~ y33      0.3999      0.0184   21.7883    0.0000 [ 0.3489; 0.4439 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0487   13.7990    0.0000 [ 0.5464; 0.7980 ] 
#>   eta3 ~ eta1       0.6634      0.0468   14.1708    0.0000 [ 0.5462; 0.7882 ] 
#>   eta3 ~ eta2       0.3052      0.0835    3.6560    0.0003 [ 0.0831; 0.5148 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0602    3.4023    0.0007 [ 0.0451; 0.3564 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04865092 13.798986 2.584624e-43
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08647194  5.302376 1.143050e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08346627  3.655982 2.561998e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54639969          0.7979948          0.5766113          0.7677831
#> 2         0.24286227          0.6900463          0.2965603          0.6363483
#> 3         0.08312946          0.5147699          0.1349610          0.4629383
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5711075          0.7711192          0.5848307          0.7575639
#> 2          0.2519477          0.6232458          0.2697050          0.6231757
#> 3          0.1328868          0.4703043          0.1364001          0.4583362
```
