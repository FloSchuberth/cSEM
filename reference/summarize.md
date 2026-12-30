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
#>  Random seed                        = -1709806935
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
#>   eta2 ~ eta1      0.6713      0.0491   13.6680    0.0000 [ 0.5529; 0.7634 ] 
#>   eta3 ~ eta1      0.4585      0.0939    4.8805    0.0000 [ 0.2477; 0.5932 ] 
#>   eta3 ~ eta2      0.3052      0.0959    3.1831    0.0015 [ 0.1250; 0.5029 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0336   19.7345    0.0000 [ 0.6059; 0.7291 ] 
#>   eta1 =~ y12      0.6493      0.0396   16.3804    0.0000 [ 0.5664; 0.7085 ] 
#>   eta1 =~ y13      0.7613      0.0231   33.0240    0.0000 [ 0.7180; 0.7967 ] 
#>   eta2 =~ y21      0.5165      0.0405   12.7510    0.0000 [ 0.4303; 0.5671 ] 
#>   eta2 =~ y22      0.7554      0.0309   24.4413    0.0000 [ 0.7089; 0.8091 ] 
#>   eta2 =~ y23      0.7997      0.0335   23.8368    0.0000 [ 0.7276; 0.8481 ] 
#>   eta3 =~ y31      0.8223      0.0313   26.2387    0.0000 [ 0.7658; 0.8801 ] 
#>   eta3 =~ y32      0.6581      0.0424   15.5059    0.0000 [ 0.5768; 0.7240 ] 
#>   eta3 =~ y33      0.7474      0.0391   19.1253    0.0000 [ 0.6752; 0.8103 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0158   24.9632    0.0000 [ 0.3732; 0.4282 ] 
#>   eta1 <~ y12      0.3873      0.0169   22.9686    0.0000 [ 0.3579; 0.4156 ] 
#>   eta1 <~ y13      0.4542      0.0198   22.9456    0.0000 [ 0.4108; 0.4896 ] 
#>   eta2 <~ y21      0.3058      0.0205   14.9031    0.0000 [ 0.2592; 0.3360 ] 
#>   eta2 <~ y22      0.4473      0.0164   27.2471    0.0000 [ 0.4295; 0.4932 ] 
#>   eta2 <~ y23      0.4735      0.0184   25.7079    0.0000 [ 0.4404; 0.4991 ] 
#>   eta3 <~ y31      0.4400      0.0157   28.1054    0.0000 [ 0.4050; 0.4613 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5081    0.0000 [ 0.3160; 0.3812 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6933    0.0000 [ 0.3656; 0.4374 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0491   13.6680    0.0000 [ 0.5529; 0.7634 ] 
#>   eta3 ~ eta1       0.6634      0.0407   16.2931    0.0000 [ 0.5745; 0.7219 ] 
#>   eta3 ~ eta2       0.3052      0.0959    3.1831    0.0015 [ 0.1250; 0.5029 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0668    3.0666    0.0022 [ 0.0879; 0.3262 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03359952 19.73450  1.090167e-86
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03963742 16.38043  2.638688e-60
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02305431 33.02401 3.674437e-239
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04050315 12.75098  3.078503e-37
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03090623 24.44128 6.230485e-132
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03354738 23.83684 1.386578e-125
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03133829 26.23874 9.608795e-152
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04244003 15.50585  3.166867e-54
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03908046 19.12527  1.555778e-81
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6059128          0.7291251
#> 2          0.5663685          0.7084984
#> 3          0.7179765          0.7966591
#> 4          0.4302721          0.5671363
#> 5          0.7089437          0.8091229
#> 6          0.7276106          0.8481377
#> 7          0.7658472          0.8800529
#> 8          0.5767790          0.7239564
#> 9          0.6752140          0.8103482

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
#>  Random seed                        = -1709806935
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
#>   eta2 ~ eta1      0.6713      0.0491   13.6680    0.0000 [ 0.5449; 0.7989 ] 
#>   eta3 ~ eta1      0.4585      0.0939    4.8805    0.0000 [ 0.2204; 0.7063 ] 
#>   eta3 ~ eta2      0.3052      0.0959    3.1831    0.0015 [ 0.0495; 0.5453 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0336   19.7345    0.0000 [ 0.5733; 0.7470 ] 
#>   eta1 =~ y12      0.6493      0.0396   16.3804    0.0000 [ 0.5536; 0.7586 ] 
#>   eta1 =~ y13      0.7613      0.0231   33.0240    0.0000 [ 0.7044; 0.8236 ] 
#>   eta2 =~ y21      0.5165      0.0405   12.7510    0.0000 [ 0.4258; 0.6352 ] 
#>   eta2 =~ y22      0.7554      0.0309   24.4413    0.0000 [ 0.6676; 0.8275 ] 
#>   eta2 =~ y23      0.7997      0.0335   23.8368    0.0000 [ 0.7179; 0.8914 ] 
#>   eta3 =~ y31      0.8223      0.0313   26.2387    0.0000 [ 0.7396; 0.9016 ] 
#>   eta3 =~ y32      0.6581      0.0424   15.5059    0.0000 [ 0.5471; 0.7666 ] 
#>   eta3 =~ y33      0.7474      0.0391   19.1253    0.0000 [ 0.6464; 0.8485 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0158   24.9632    0.0000 [ 0.3512; 0.4332 ] 
#>   eta1 <~ y12      0.3873      0.0169   22.9686    0.0000 [ 0.3464; 0.4336 ] 
#>   eta1 <~ y13      0.4542      0.0198   22.9456    0.0000 [ 0.4023; 0.5047 ] 
#>   eta2 <~ y21      0.3058      0.0205   14.9031    0.0000 [ 0.2594; 0.3656 ] 
#>   eta2 <~ y22      0.4473      0.0164   27.2471    0.0000 [ 0.3974; 0.4823 ] 
#>   eta2 <~ y23      0.4735      0.0184   25.7079    0.0000 [ 0.4259; 0.5212 ] 
#>   eta3 <~ y31      0.4400      0.0157   28.1054    0.0000 [ 0.3996; 0.4806 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5081    0.0000 [ 0.3032; 0.4016 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6933    0.0000 [ 0.3483; 0.4534 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0491   13.6680    0.0000 [ 0.5449; 0.7989 ] 
#>   eta3 ~ eta1       0.6634      0.0407   16.2931    0.0000 [ 0.5583; 0.7689 ] 
#>   eta3 ~ eta2       0.3052      0.0959    3.1831    0.0015 [ 0.0495; 0.5453 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0668    3.0666    0.0022 [ 0.0275; 0.3730 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04911718 13.667996 1.576791e-42
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09394751  4.880457 1.058404e-06
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09586738  3.183055 1.457300e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54493218          0.7989385          0.5754334          0.7684373
#> 2         0.22043512          0.7062786          0.2787754          0.6479383
#> 3         0.04950562          0.5452776          0.1090381          0.4857450
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5475666          0.7776240          0.5528945          0.7634272
#> 2          0.2002955          0.6028454          0.2476846          0.5932409
#> 3          0.1185547          0.5053345          0.1249546          0.5028867
```
