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
#>  Random seed                        = -1436395191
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
#>   eta2 ~ eta1      0.6713      0.0429   15.6663    0.0000 [ 0.6181; 0.7714 ] 
#>   eta3 ~ eta1      0.4585      0.0745    6.1572    0.0000 [ 0.3272; 0.5936 ] 
#>   eta3 ~ eta2      0.3052      0.0820    3.7226    0.0002 [ 0.1620; 0.4645 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0419   15.8089    0.0000 [ 0.5935; 0.7459 ] 
#>   eta1 =~ y12      0.6493      0.0477   13.6222    0.0000 [ 0.5355; 0.7271 ] 
#>   eta1 =~ y13      0.7613      0.0328   23.2415    0.0000 [ 0.6947; 0.8055 ] 
#>   eta2 =~ y21      0.5165      0.0593    8.7133    0.0000 [ 0.3946; 0.6180 ] 
#>   eta2 =~ y22      0.7554      0.0298   25.3439    0.0000 [ 0.6997; 0.8064 ] 
#>   eta2 =~ y23      0.7997      0.0335   23.8856    0.0000 [ 0.7287; 0.8379 ] 
#>   eta3 =~ y31      0.8223      0.0286   28.7840    0.0000 [ 0.7745; 0.8731 ] 
#>   eta3 =~ y32      0.6581      0.0380   17.3386    0.0000 [ 0.6029; 0.7487 ] 
#>   eta3 =~ y33      0.7474      0.0364   20.5150    0.0000 [ 0.6772; 0.8039 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0230   17.1937    0.0000 [ 0.3716; 0.4515 ] 
#>   eta1 <~ y12      0.3873      0.0229   16.9127    0.0000 [ 0.3342; 0.4242 ] 
#>   eta1 <~ y13      0.4542      0.0216   21.0689    0.0000 [ 0.4132; 0.4910 ] 
#>   eta2 <~ y21      0.3058      0.0301   10.1431    0.0000 [ 0.2451; 0.3592 ] 
#>   eta2 <~ y22      0.4473      0.0232   19.2989    0.0000 [ 0.4074; 0.4932 ] 
#>   eta2 <~ y23      0.4735      0.0173   27.3619    0.0000 [ 0.4358; 0.5084 ] 
#>   eta3 <~ y31      0.4400      0.0174   25.2520    0.0000 [ 0.4162; 0.4738 ] 
#>   eta3 <~ y32      0.3521      0.0170   20.6880    0.0000 [ 0.3316; 0.3913 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.7452    0.0000 [ 0.3597; 0.4254 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0429   15.6663    0.0000 [ 0.6181; 0.7714 ] 
#>   eta3 ~ eta1       0.6634      0.0436   15.2018    0.0000 [ 0.5910; 0.7330 ] 
#>   eta3 ~ eta2       0.3052      0.0820    3.7226    0.0002 [ 0.1620; 0.4645 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0533    3.8435    0.0001 [ 0.1029; 0.3141 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04194290 15.808870  2.702731e-56
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04766336 13.622161  2.956868e-42
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03275809 23.241456 1.735694e-119
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05927233  8.713254  2.952747e-18
#> 5 eta2 =~ y22  Common factor 0.7553877 0.02980553 25.343875 1.049825e-141
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03347895 23.885569 4.326235e-126
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02856721 28.783962 3.405671e-182
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03795400 17.338592  2.405578e-67
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03643300 20.515033  1.580617e-93
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5934590          0.7459318
#> 2          0.5355495          0.7270628
#> 3          0.6946508          0.8054740
#> 4          0.3945577          0.6180031
#> 5          0.6996580          0.8064150
#> 6          0.7286875          0.8379136
#> 7          0.7745482          0.8731026
#> 8          0.6029279          0.7486766
#> 9          0.6771991          0.8038718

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
#>  Random seed                        = -1436395191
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
#>   eta2 ~ eta1      0.6713      0.0429   15.6663    0.0000 [ 0.5476; 0.7692 ] 
#>   eta3 ~ eta1      0.4585      0.0745    6.1572    0.0000 [ 0.2634; 0.6485 ] 
#>   eta3 ~ eta2      0.3052      0.0820    3.7226    0.0002 [ 0.0984; 0.5223 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0419   15.8089    0.0000 [ 0.5369; 0.7538 ] 
#>   eta1 =~ y12      0.6493      0.0477   13.6222    0.0000 [ 0.5253; 0.7718 ] 
#>   eta1 =~ y13      0.7613      0.0328   23.2415    0.0000 [ 0.6850; 0.8544 ] 
#>   eta2 =~ y21      0.5165      0.0593    8.7133    0.0000 [ 0.3666; 0.6731 ] 
#>   eta2 =~ y22      0.7554      0.0298   25.3439    0.0000 [ 0.6765; 0.8306 ] 
#>   eta2 =~ y23      0.7997      0.0335   23.8856    0.0000 [ 0.7258; 0.8990 ] 
#>   eta3 =~ y31      0.8223      0.0286   28.7840    0.0000 [ 0.7507; 0.8984 ] 
#>   eta3 =~ y32      0.6581      0.0380   17.3386    0.0000 [ 0.5548; 0.7511 ] 
#>   eta3 =~ y33      0.7474      0.0364   20.5150    0.0000 [ 0.6587; 0.8471 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0230   17.1937    0.0000 [ 0.3286; 0.4475 ] 
#>   eta1 <~ y12      0.3873      0.0229   16.9127    0.0000 [ 0.3309; 0.4493 ] 
#>   eta1 <~ y13      0.4542      0.0216   21.0689    0.0000 [ 0.4066; 0.5181 ] 
#>   eta2 <~ y21      0.3058      0.0301   10.1431    0.0000 [ 0.2276; 0.3835 ] 
#>   eta2 <~ y22      0.4473      0.0232   19.2989    0.0000 [ 0.3818; 0.5017 ] 
#>   eta2 <~ y23      0.4735      0.0173   27.3619    0.0000 [ 0.4320; 0.5215 ] 
#>   eta3 <~ y31      0.4400      0.0174   25.2520    0.0000 [ 0.3953; 0.4854 ] 
#>   eta3 <~ y32      0.3521      0.0170   20.6880    0.0000 [ 0.3049; 0.3929 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.7452    0.0000 [ 0.3568; 0.4477 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0429   15.6663    0.0000 [ 0.5476; 0.7692 ] 
#>   eta3 ~ eta1       0.6634      0.0436   15.2018    0.0000 [ 0.5485; 0.7742 ] 
#>   eta3 ~ eta2       0.3052      0.0820    3.7226    0.0002 [ 0.0984; 0.5223 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0533    3.8435    0.0001 [ 0.0675; 0.3432 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04285216 15.666267 2.572515e-55
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07446642  6.157229 7.402900e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08197358  3.722554 1.972173e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54758666          0.7691938          0.5741974          0.7425832
#> 2         0.26343430          0.6485326          0.3096771          0.6022898
#> 3         0.09842533          0.5223464          0.1493300          0.4714418
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.6109402          0.7724600          0.6181073          0.7713573
#> 2          0.3248757          0.6200151          0.3271683          0.5936245
#> 3          0.1526761          0.4776620          0.1620029          0.4645004
```
