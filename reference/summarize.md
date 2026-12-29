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
#>  Random seed                        = 862787561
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
#>   eta2 ~ eta1      0.6713      0.0488   13.7577    0.0000 [ 0.5742; 0.7470 ] 
#>   eta3 ~ eta1      0.4585      0.0769    5.9650    0.0000 [ 0.3454; 0.5801 ] 
#>   eta3 ~ eta2      0.3052      0.0831    3.6734    0.0002 [ 0.1653; 0.4454 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0359   18.4719    0.0000 [ 0.6016; 0.7329 ] 
#>   eta1 =~ y12      0.6493      0.0505   12.8646    0.0000 [ 0.5551; 0.7182 ] 
#>   eta1 =~ y13      0.7613      0.0298   25.5554    0.0000 [ 0.7139; 0.8247 ] 
#>   eta2 =~ y21      0.5165      0.0541    9.5404    0.0000 [ 0.4092; 0.5934 ] 
#>   eta2 =~ y22      0.7554      0.0441   17.1218    0.0000 [ 0.6699; 0.8223 ] 
#>   eta2 =~ y23      0.7997      0.0356   22.4464    0.0000 [ 0.7374; 0.8570 ] 
#>   eta3 =~ y31      0.8223      0.0349   23.5575    0.0000 [ 0.7527; 0.8788 ] 
#>   eta3 =~ y32      0.6581      0.0461   14.2596    0.0000 [ 0.5560; 0.7476 ] 
#>   eta3 =~ y33      0.7474      0.0361   20.6921    0.0000 [ 0.6782; 0.8123 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0236   16.7868    0.0000 [ 0.3604; 0.4406 ] 
#>   eta1 <~ y12      0.3873      0.0223   17.3406    0.0000 [ 0.3443; 0.4240 ] 
#>   eta1 <~ y13      0.4542      0.0190   23.8777    0.0000 [ 0.4246; 0.4939 ] 
#>   eta2 <~ y21      0.3058      0.0269   11.3562    0.0000 [ 0.2406; 0.3394 ] 
#>   eta2 <~ y22      0.4473      0.0258   17.3582    0.0000 [ 0.4000; 0.5025 ] 
#>   eta2 <~ y23      0.4735      0.0220   21.5316    0.0000 [ 0.4375; 0.5062 ] 
#>   eta3 <~ y31      0.4400      0.0167   26.3077    0.0000 [ 0.4089; 0.4629 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.0850    0.0000 [ 0.3149; 0.3843 ] 
#>   eta3 <~ y33      0.3999      0.0216   18.5578    0.0000 [ 0.3627; 0.4516 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0488   13.7577    0.0000 [ 0.5742; 0.7470 ] 
#>   eta3 ~ eta1       0.6634      0.0383   17.3400    0.0000 [ 0.5791; 0.7336 ] 
#>   eta3 ~ eta2       0.3052      0.0831    3.6734    0.0002 [ 0.1653; 0.4454 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0542    3.7809    0.0002 [ 0.1144; 0.2988 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03589620 18.471867  3.478449e-76
#> 2 eta1 =~ y12  Common factor 0.6492779 0.05047006 12.864616  7.119458e-38
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02979192 25.555447 4.776194e-144
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05413359  9.540376  1.423158e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.04411858 17.121760  1.021409e-65
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03562548 22.446395 1.387800e-111
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03490518 23.557459 1.052770e-122
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04614923 14.259587  3.907595e-46
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03612119 20.692121  4.078704e-95
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6016396          0.7329438
#> 2          0.5550522          0.7181694
#> 3          0.7138836          0.8246765
#> 4          0.4091896          0.5934318
#> 5          0.6699184          0.8223094
#> 6          0.7374098          0.8569741
#> 7          0.7526828          0.8788460
#> 8          0.5559648          0.7476021
#> 9          0.6782223          0.8122793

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
#>  Random seed                        = 862787561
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
#>   eta2 ~ eta1      0.6713      0.0488   13.7577    0.0000 [ 0.5500; 0.8024 ] 
#>   eta3 ~ eta1      0.4585      0.0769    5.9650    0.0000 [ 0.2628; 0.6603 ] 
#>   eta3 ~ eta2      0.3052      0.0831    3.6734    0.0002 [ 0.0857; 0.5153 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0359   18.4719    0.0000 [ 0.5628; 0.7484 ] 
#>   eta1 =~ y12      0.6493      0.0505   12.8646    0.0000 [ 0.5163; 0.7773 ] 
#>   eta1 =~ y13      0.7613      0.0298   25.5554    0.0000 [ 0.6765; 0.8306 ] 
#>   eta2 =~ y21      0.5165      0.0541    9.5404    0.0000 [ 0.3789; 0.6589 ] 
#>   eta2 =~ y22      0.7554      0.0441   17.1218    0.0000 [ 0.6439; 0.8721 ] 
#>   eta2 =~ y23      0.7997      0.0356   22.4464    0.0000 [ 0.7025; 0.8868 ] 
#>   eta3 =~ y31      0.8223      0.0349   23.5575    0.0000 [ 0.7350; 0.9155 ] 
#>   eta3 =~ y32      0.6581      0.0461   14.2596    0.0000 [ 0.5439; 0.7825 ] 
#>   eta3 =~ y33      0.7474      0.0361   20.6921    0.0000 [ 0.6462; 0.8330 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0236   16.7868    0.0000 [ 0.3353; 0.4571 ] 
#>   eta1 <~ y12      0.3873      0.0223   17.3406    0.0000 [ 0.3337; 0.4492 ] 
#>   eta1 <~ y13      0.4542      0.0190   23.8777    0.0000 [ 0.4063; 0.5047 ] 
#>   eta2 <~ y21      0.3058      0.0269   11.3562    0.0000 [ 0.2384; 0.3777 ] 
#>   eta2 <~ y22      0.4473      0.0258   17.3582    0.0000 [ 0.3827; 0.5160 ] 
#>   eta2 <~ y23      0.4735      0.0220   21.5316    0.0000 [ 0.4141; 0.5279 ] 
#>   eta3 <~ y31      0.4400      0.0167   26.3077    0.0000 [ 0.3985; 0.4850 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.0850    0.0000 [ 0.3019; 0.4085 ] 
#>   eta3 <~ y33      0.3999      0.0216   18.5578    0.0000 [ 0.3400; 0.4515 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0488   13.7577    0.0000 [ 0.5500; 0.8024 ] 
#>   eta3 ~ eta1       0.6634      0.0383   17.3400    0.0000 [ 0.5670; 0.7649 ] 
#>   eta3 ~ eta2       0.3052      0.0831    3.6734    0.0002 [ 0.0857; 0.5153 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0542    3.7809    0.0002 [ 0.0643; 0.3445 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04879707 13.757657 4.581319e-43
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07686657  5.964970 2.446793e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08307150  3.673355 2.393865e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55003932          0.8023902          0.5803417          0.7720878
#> 2         0.26283658          0.6603471          0.3105698          0.6126138
#> 3         0.08571682          0.5153157          0.1373033          0.4637293
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5507701          0.7594682          0.5742330          0.7469598
#> 2          0.2604240          0.6153354          0.3454334          0.5801171
#> 3          0.1572290          0.4892991          0.1652856          0.4454344
```
