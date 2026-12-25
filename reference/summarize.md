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
#>  Random seed                        = 183622280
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
#>   eta2 ~ eta1      0.6713      0.0430   15.6022    0.0000 [ 0.5830; 0.7419 ] 
#>   eta3 ~ eta1      0.4585      0.0948    4.8376    0.0000 [ 0.2809; 0.6392 ] 
#>   eta3 ~ eta2      0.3052      0.1063    2.8716    0.0041 [ 0.1398; 0.4723 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0414   16.0087    0.0000 [ 0.5929; 0.7436 ] 
#>   eta1 =~ y12      0.6493      0.0415   15.6505    0.0000 [ 0.5787; 0.7185 ] 
#>   eta1 =~ y13      0.7613      0.0286   26.6618    0.0000 [ 0.7066; 0.8127 ] 
#>   eta2 =~ y21      0.5165      0.0485   10.6439    0.0000 [ 0.4137; 0.5902 ] 
#>   eta2 =~ y22      0.7554      0.0354   21.3486    0.0000 [ 0.6776; 0.7904 ] 
#>   eta2 =~ y23      0.7997      0.0381   20.9885    0.0000 [ 0.7408; 0.8709 ] 
#>   eta3 =~ y31      0.8223      0.0312   26.3475    0.0000 [ 0.7584; 0.8690 ] 
#>   eta3 =~ y32      0.6581      0.0334   19.6736    0.0000 [ 0.6002; 0.7255 ] 
#>   eta3 =~ y33      0.7474      0.0379   19.7255    0.0000 [ 0.6799; 0.8093 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0175   22.6657    0.0000 [ 0.3691; 0.4317 ] 
#>   eta1 <~ y12      0.3873      0.0195   19.9005    0.0000 [ 0.3445; 0.4103 ] 
#>   eta1 <~ y13      0.4542      0.0229   19.8722    0.0000 [ 0.4205; 0.5091 ] 
#>   eta2 <~ y21      0.3058      0.0288   10.6289    0.0000 [ 0.2546; 0.3624 ] 
#>   eta2 <~ y22      0.4473      0.0172   25.9439    0.0000 [ 0.4161; 0.4777 ] 
#>   eta2 <~ y23      0.4735      0.0190   24.8648    0.0000 [ 0.4409; 0.5050 ] 
#>   eta3 <~ y31      0.4400      0.0152   28.9581    0.0000 [ 0.4001; 0.4620 ] 
#>   eta3 <~ y32      0.3521      0.0181   19.4407    0.0000 [ 0.3290; 0.3893 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.6697    0.0000 [ 0.3704; 0.4358 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0430   15.6022    0.0000 [ 0.5830; 0.7419 ] 
#>   eta3 ~ eta1       0.6634      0.0398   16.6650    0.0000 [ 0.5954; 0.7332 ] 
#>   eta3 ~ eta2       0.3052      0.1063    2.8716    0.0041 [ 0.1398; 0.4723 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0740    2.7677    0.0056 [ 0.0938; 0.3500 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04141934 16.00870  1.111019e-57
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04148619 15.65046  3.298376e-55
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02855571 26.66177 1.307178e-156
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04852112 10.64392  1.861361e-26
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03538340 21.34864 4.014210e-101
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03810001 20.98854  8.346715e-98
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03120895 26.34749 5.484337e-153
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03344933 19.67360  3.630318e-86
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03789125 19.72551  1.302388e-86
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5928936          0.7436380
#> 2          0.5786666          0.7185389
#> 3          0.7065571          0.8126517
#> 4          0.4136723          0.5902311
#> 5          0.6776349          0.7904169
#> 6          0.7407777          0.8709284
#> 7          0.7584177          0.8690209
#> 8          0.6002254          0.7254670
#> 9          0.6798940          0.8092575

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
#>  Random seed                        = 183622280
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
#>   eta2 ~ eta1      0.6713      0.0430   15.6022    0.0000 [ 0.5608; 0.7833 ] 
#>   eta3 ~ eta1      0.4585      0.0948    4.8376    0.0000 [ 0.2121; 0.7023 ] 
#>   eta3 ~ eta2      0.3052      0.1063    2.8716    0.0041 [ 0.0271; 0.5766 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0414   16.0087    0.0000 [ 0.5424; 0.7566 ] 
#>   eta1 =~ y12      0.6493      0.0415   15.6505    0.0000 [ 0.5441; 0.7586 ] 
#>   eta1 =~ y13      0.7613      0.0286   26.6618    0.0000 [ 0.6839; 0.8315 ] 
#>   eta2 =~ y21      0.5165      0.0485   10.6439    0.0000 [ 0.3946; 0.6456 ] 
#>   eta2 =~ y22      0.7554      0.0354   21.3486    0.0000 [ 0.6713; 0.8543 ] 
#>   eta2 =~ y23      0.7997      0.0381   20.9885    0.0000 [ 0.7068; 0.9039 ] 
#>   eta3 =~ y31      0.8223      0.0312   26.3475    0.0000 [ 0.7483; 0.9097 ] 
#>   eta3 =~ y32      0.6581      0.0334   19.6736    0.0000 [ 0.5699; 0.7429 ] 
#>   eta3 =~ y33      0.7474      0.0379   19.7255    0.0000 [ 0.6487; 0.8447 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0175   22.6657    0.0000 [ 0.3471; 0.4374 ] 
#>   eta1 <~ y12      0.3873      0.0195   19.9005    0.0000 [ 0.3427; 0.4434 ] 
#>   eta1 <~ y13      0.4542      0.0229   19.8722    0.0000 [ 0.3977; 0.5159 ] 
#>   eta2 <~ y21      0.3058      0.0288   10.6289    0.0000 [ 0.2301; 0.3789 ] 
#>   eta2 <~ y22      0.4473      0.0172   25.9439    0.0000 [ 0.4022; 0.4913 ] 
#>   eta2 <~ y23      0.4735      0.0190   24.8648    0.0000 [ 0.4224; 0.5208 ] 
#>   eta3 <~ y31      0.4400      0.0152   28.9581    0.0000 [ 0.4031; 0.4816 ] 
#>   eta3 <~ y32      0.3521      0.0181   19.4407    0.0000 [ 0.3034; 0.3970 ] 
#>   eta3 <~ y33      0.3999      0.0176   22.6697    0.0000 [ 0.3529; 0.4441 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0430   15.6022    0.0000 [ 0.5608; 0.7833 ] 
#>   eta3 ~ eta1       0.6634      0.0398   16.6650    0.0000 [ 0.5569; 0.7628 ] 
#>   eta3 ~ eta2       0.3052      0.1063    2.8716    0.0041 [ 0.0271; 0.5766 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0740    2.7677    0.0056 [ 0.0113; 0.3940 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04302818 15.602182 7.034841e-55
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09478039  4.837570 1.314361e-06
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.10626513  2.871602 4.083973e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.56080693          0.7833244         0.58752692          0.7566044
#> 2         0.21211686          0.7022675         0.27097437          0.6434100
#> 3         0.02707011          0.5766134         0.09305951          0.5106240
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5808375          0.7465817          0.5829739          0.7419337
#> 2          0.2703942          0.6619070          0.2808528          0.6391995
#> 3          0.1385096          0.4900162          0.1397513          0.4723420
```
