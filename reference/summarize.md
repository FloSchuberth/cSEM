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
#>  Random seed                        = -550058717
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
#>   eta2 ~ eta1      0.6713      0.0468   14.3383    0.0000 [ 0.5840; 0.7346 ] 
#>   eta3 ~ eta1      0.4585      0.0934    4.9100    0.0000 [ 0.2801; 0.6404 ] 
#>   eta3 ~ eta2      0.3052      0.1090    2.7995    0.0051 [ 0.1562; 0.4749 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0367   18.0548    0.0000 [ 0.5953; 0.7170 ] 
#>   eta1 =~ y12      0.6493      0.0408   15.9127    0.0000 [ 0.5698; 0.7275 ] 
#>   eta1 =~ y13      0.7613      0.0278   27.3788    0.0000 [ 0.7184; 0.8022 ] 
#>   eta2 =~ y21      0.5165      0.0502   10.2881    0.0000 [ 0.4244; 0.5896 ] 
#>   eta2 =~ y22      0.7554      0.0289   26.1401    0.0000 [ 0.7041; 0.8055 ] 
#>   eta2 =~ y23      0.7997      0.0437   18.3142    0.0000 [ 0.7218; 0.8772 ] 
#>   eta3 =~ y31      0.8223      0.0363   22.6627    0.0000 [ 0.7543; 0.8832 ] 
#>   eta3 =~ y32      0.6581      0.0381   17.2770    0.0000 [ 0.5976; 0.7224 ] 
#>   eta3 =~ y33      0.7474      0.0361   20.6783    0.0000 [ 0.6769; 0.8179 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0191   20.7121    0.0000 [ 0.3649; 0.4244 ] 
#>   eta1 <~ y12      0.3873      0.0178   21.7207    0.0000 [ 0.3476; 0.4275 ] 
#>   eta1 <~ y13      0.4542      0.0202   22.4353    0.0000 [ 0.4169; 0.5022 ] 
#>   eta2 <~ y21      0.3058      0.0261   11.7264    0.0000 [ 0.2603; 0.3446 ] 
#>   eta2 <~ y22      0.4473      0.0213   20.9638    0.0000 [ 0.4171; 0.4880 ] 
#>   eta2 <~ y23      0.4735      0.0193   24.5275    0.0000 [ 0.4489; 0.5227 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9488    0.0000 [ 0.4014; 0.4737 ] 
#>   eta3 <~ y32      0.3521      0.0168   20.9267    0.0000 [ 0.3256; 0.3845 ] 
#>   eta3 <~ y33      0.3999      0.0150   26.6185    0.0000 [ 0.3710; 0.4235 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0468   14.3383    0.0000 [ 0.5840; 0.7346 ] 
#>   eta3 ~ eta1       0.6634      0.0317   20.9300    0.0000 [ 0.6055; 0.7368 ] 
#>   eta3 ~ eta2       0.3052      0.1090    2.7995    0.0051 [ 0.1562; 0.4749 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0756    2.7096    0.0067 [ 0.1126; 0.3420 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03672540 18.05480  7.231865e-73
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04080254 15.91269  5.174551e-57
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02780788 27.37878 4.908484e-165
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05019936 10.28807  7.975488e-25
#> 5 eta2 =~ y22  Common factor 0.7553877 0.02889771 26.14005 1.278811e-150
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04366368 18.31416  6.380375e-75
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03628323 22.66274 1.044835e-113
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03808941 17.27695  7.015997e-67
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03614539 20.67827  5.435273e-95
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5953171          0.7169756
#> 2          0.5698245          0.7275204
#> 3          0.7183572          0.8021799
#> 4          0.4243737          0.5895587
#> 5          0.7041127          0.8055406
#> 6          0.7217845          0.8771891
#> 7          0.7543217          0.8832030
#> 8          0.5975814          0.7224196
#> 9          0.6769108          0.8179225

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
#>  Random seed                        = -550058717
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
#>   eta2 ~ eta1      0.6713      0.0468   14.3383    0.0000 [ 0.5565; 0.7986 ] 
#>   eta3 ~ eta1      0.4585      0.0934    4.9100    0.0000 [ 0.2269; 0.7098 ] 
#>   eta3 ~ eta2      0.3052      0.1090    2.7995    0.0051 [ 0.0103; 0.5740 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0367   18.0548    0.0000 [ 0.5688; 0.7587 ] 
#>   eta1 =~ y12      0.6493      0.0408   15.9127    0.0000 [ 0.5521; 0.7631 ] 
#>   eta1 =~ y13      0.7613      0.0278   27.3788    0.0000 [ 0.6905; 0.8343 ] 
#>   eta2 =~ y21      0.5165      0.0502   10.2881    0.0000 [ 0.3998; 0.6594 ] 
#>   eta2 =~ y22      0.7554      0.0289   26.1401    0.0000 [ 0.6817; 0.8311 ] 
#>   eta2 =~ y23      0.7997      0.0437   18.3142    0.0000 [ 0.6817; 0.9075 ] 
#>   eta3 =~ y31      0.8223      0.0363   22.6627    0.0000 [ 0.7275; 0.9152 ] 
#>   eta3 =~ y32      0.6581      0.0381   17.2770    0.0000 [ 0.5615; 0.7584 ] 
#>   eta3 =~ y33      0.7474      0.0361   20.6783    0.0000 [ 0.6508; 0.8377 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0191   20.7121    0.0000 [ 0.3440; 0.4428 ] 
#>   eta1 <~ y12      0.3873      0.0178   21.7207    0.0000 [ 0.3439; 0.4361 ] 
#>   eta1 <~ y13      0.4542      0.0202   22.4353    0.0000 [ 0.3992; 0.5038 ] 
#>   eta2 <~ y21      0.3058      0.0261   11.7264    0.0000 [ 0.2451; 0.3800 ] 
#>   eta2 <~ y22      0.4473      0.0213   20.9638    0.0000 [ 0.3905; 0.5008 ] 
#>   eta2 <~ y23      0.4735      0.0193   24.5275    0.0000 [ 0.4188; 0.5186 ] 
#>   eta3 <~ y31      0.4400      0.0210   20.9488    0.0000 [ 0.3859; 0.4945 ] 
#>   eta3 <~ y32      0.3521      0.0168   20.9267    0.0000 [ 0.3104; 0.3974 ] 
#>   eta3 <~ y33      0.3999      0.0150   26.6185    0.0000 [ 0.3602; 0.4379 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0468   14.3383    0.0000 [ 0.5565; 0.7986 ] 
#>   eta3 ~ eta1       0.6634      0.0317   20.9300    0.0000 [ 0.5847; 0.7486 ] 
#>   eta3 ~ eta2       0.3052      0.1090    2.7995    0.0051 [ 0.0103; 0.5740 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0756    2.7096    0.0067 [ 0.0028; 0.3937 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04682093 14.338319 1.260717e-46
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09338170  4.910028 9.106344e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.10900107  2.799524 5.117800e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55649203          0.7986234         0.58556728          0.7695482
#> 2         0.22692592          0.7098434         0.28491486          0.6518544
#> 3         0.01031749          0.5740095         0.07800588          0.5063211
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.57339005          0.7593909          0.5839784          0.7345553
#> 2         0.26253464          0.7532001          0.2801455          0.6403824
#> 3        -0.04411744          0.5091245          0.1562200          0.4749193
```
