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
#>  Random seed                        = -163428589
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
#>   eta2 ~ eta1      0.6713      0.0368   18.2320    0.0000 [ 0.6159; 0.7352 ] 
#>   eta3 ~ eta1      0.4585      0.0798    5.7422    0.0000 [ 0.3102; 0.5957 ] 
#>   eta3 ~ eta2      0.3052      0.0904    3.3747    0.0007 [ 0.1135; 0.4400 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0339   19.5512    0.0000 [ 0.6058; 0.7262 ] 
#>   eta1 =~ y12      0.6493      0.0314   20.6839    0.0000 [ 0.5813; 0.6874 ] 
#>   eta1 =~ y13      0.7613      0.0379   20.1138    0.0000 [ 0.6869; 0.8203 ] 
#>   eta2 =~ y21      0.5165      0.0480   10.7491    0.0000 [ 0.4311; 0.5997 ] 
#>   eta2 =~ y22      0.7554      0.0345   21.9147    0.0000 [ 0.6718; 0.8090 ] 
#>   eta2 =~ y23      0.7997      0.0377   21.1952    0.0000 [ 0.7222; 0.8607 ] 
#>   eta3 =~ y31      0.8223      0.0303   27.1190    0.0000 [ 0.7608; 0.8696 ] 
#>   eta3 =~ y32      0.6581      0.0419   15.6963    0.0000 [ 0.5833; 0.7312 ] 
#>   eta3 =~ y33      0.7474      0.0424   17.6342    0.0000 [ 0.6678; 0.8258 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0190   20.8072    0.0000 [ 0.3726; 0.4366 ] 
#>   eta1 <~ y12      0.3873      0.0175   22.0769    0.0000 [ 0.3497; 0.4166 ] 
#>   eta1 <~ y13      0.4542      0.0198   22.9112    0.0000 [ 0.4228; 0.4892 ] 
#>   eta2 <~ y21      0.3058      0.0257   11.8774    0.0000 [ 0.2643; 0.3535 ] 
#>   eta2 <~ y22      0.4473      0.0180   24.8310    0.0000 [ 0.4126; 0.4797 ] 
#>   eta2 <~ y23      0.4735      0.0207   22.9037    0.0000 [ 0.4367; 0.5130 ] 
#>   eta3 <~ y31      0.4400      0.0200   21.9587    0.0000 [ 0.4038; 0.4714 ] 
#>   eta3 <~ y32      0.3521      0.0188   18.7178    0.0000 [ 0.3179; 0.3836 ] 
#>   eta3 <~ y33      0.3999      0.0197   20.2811    0.0000 [ 0.3657; 0.4297 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0368   18.2320    0.0000 [ 0.6159; 0.7352 ] 
#>   eta3 ~ eta1       0.6634      0.0376   17.6247    0.0000 [ 0.5856; 0.7183 ] 
#>   eta3 ~ eta2       0.3052      0.0904    3.3747    0.0007 [ 0.1135; 0.4400 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0579    3.5391    0.0004 [ 0.0785; 0.2913 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03391447 19.55124  4.026366e-85
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03139055 20.68387  4.840093e-95
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03785186 20.11383  5.584331e-90
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04804636 10.74909  5.984752e-27
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03446947 21.91469 1.881772e-106
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03772854 21.19519  1.057649e-99
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03032112 27.11896 5.884319e-162
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04192497 15.69635  1.602056e-55
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04238497 17.63418  1.346395e-69
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6057931          0.7262019
#> 2          0.5813402          0.6874016
#> 3          0.6868758          0.8203079
#> 4          0.4310577          0.5997384
#> 5          0.6718466          0.8090465
#> 6          0.7222166          0.8606823
#> 7          0.7608254          0.8696074
#> 8          0.5833199          0.7312266
#> 9          0.6678107          0.8257526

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
#>  Random seed                        = -163428589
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
#>   eta2 ~ eta1      0.6713      0.0368   18.2320    0.0000 [ 0.5767; 0.7671 ] 
#>   eta3 ~ eta1      0.4585      0.0798    5.7422    0.0000 [ 0.2636; 0.6765 ] 
#>   eta3 ~ eta2      0.3052      0.0904    3.3747    0.0007 [ 0.0617; 0.5293 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0339   19.5512    0.0000 [ 0.5725; 0.7479 ] 
#>   eta1 =~ y12      0.6493      0.0314   20.6839    0.0000 [ 0.5775; 0.7398 ] 
#>   eta1 =~ y13      0.7613      0.0379   20.1138    0.0000 [ 0.6656; 0.8613 ] 
#>   eta2 =~ y21      0.5165      0.0480   10.7491    0.0000 [ 0.3868; 0.6353 ] 
#>   eta2 =~ y22      0.7554      0.0345   21.9147    0.0000 [ 0.6713; 0.8496 ] 
#>   eta2 =~ y23      0.7997      0.0377   21.1952    0.0000 [ 0.7082; 0.9033 ] 
#>   eta3 =~ y31      0.8223      0.0303   27.1190    0.0000 [ 0.7442; 0.9010 ] 
#>   eta3 =~ y32      0.6581      0.0419   15.6963    0.0000 [ 0.5459; 0.7627 ] 
#>   eta3 =~ y33      0.7474      0.0424   17.6342    0.0000 [ 0.6357; 0.8549 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0190   20.8072    0.0000 [ 0.3424; 0.4407 ] 
#>   eta1 <~ y12      0.3873      0.0175   22.0769    0.0000 [ 0.3454; 0.4361 ] 
#>   eta1 <~ y13      0.4542      0.0198   22.9112    0.0000 [ 0.4016; 0.5041 ] 
#>   eta2 <~ y21      0.3058      0.0257   11.8774    0.0000 [ 0.2349; 0.3680 ] 
#>   eta2 <~ y22      0.4473      0.0180   24.8310    0.0000 [ 0.4018; 0.4950 ] 
#>   eta2 <~ y23      0.4735      0.0207   22.9037    0.0000 [ 0.4216; 0.5285 ] 
#>   eta3 <~ y31      0.4400      0.0200   21.9587    0.0000 [ 0.3900; 0.4936 ] 
#>   eta3 <~ y32      0.3521      0.0188   18.7178    0.0000 [ 0.3031; 0.4004 ] 
#>   eta3 <~ y33      0.3999      0.0197   20.2811    0.0000 [ 0.3496; 0.4516 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0368   18.2320    0.0000 [ 0.5767; 0.7671 ] 
#>   eta3 ~ eta1       0.6634      0.0376   17.6247    0.0000 [ 0.5724; 0.7671 ] 
#>   eta3 ~ eta2       0.3052      0.0904    3.3747    0.0007 [ 0.0617; 0.5293 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0579    3.5391    0.0004 [ 0.0500; 0.3494 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03682173 18.231990 2.876589e-74
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07984869  5.742195 9.345695e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09042351  3.374688 7.389948e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.57667005          0.7670913          0.5995359          0.7442254
#> 2         0.26357602          0.6765084          0.3131611          0.6269233
#> 3         0.06169095          0.5293103          0.1178429          0.4731584
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.57423375          0.7472971          0.6158931          0.7351639
#> 2         0.30947080          0.6233474          0.3102306          0.5957196
#> 3         0.07725542          0.4460207          0.1135129          0.4400268
```
