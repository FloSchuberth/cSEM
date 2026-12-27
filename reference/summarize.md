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
#>  Random seed                        = -1361336907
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
#>   eta2 ~ eta1      0.6713      0.0432   15.5519    0.0000 [ 0.6049; 0.7426 ] 
#>   eta3 ~ eta1      0.4585      0.0843    5.4389    0.0000 [ 0.2949; 0.5521 ] 
#>   eta3 ~ eta2      0.3052      0.0839    3.6353    0.0003 [ 0.2002; 0.4697 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0395   16.7841    0.0000 [ 0.5691; 0.7195 ] 
#>   eta1 =~ y12      0.6493      0.0382   17.0009    0.0000 [ 0.5807; 0.7082 ] 
#>   eta1 =~ y13      0.7613      0.0281   27.0547    0.0000 [ 0.7098; 0.8002 ] 
#>   eta2 =~ y21      0.5165      0.0472   10.9376    0.0000 [ 0.4407; 0.5813 ] 
#>   eta2 =~ y22      0.7554      0.0310   24.3872    0.0000 [ 0.7009; 0.8240 ] 
#>   eta2 =~ y23      0.7997      0.0399   20.0369    0.0000 [ 0.7316; 0.8647 ] 
#>   eta3 =~ y31      0.8223      0.0375   21.9029    0.0000 [ 0.7626; 0.8914 ] 
#>   eta3 =~ y32      0.6581      0.0422   15.5996    0.0000 [ 0.5859; 0.7174 ] 
#>   eta3 =~ y33      0.7474      0.0400   18.6884    0.0000 [ 0.6696; 0.8090 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0216   18.3157    0.0000 [ 0.3493; 0.4251 ] 
#>   eta1 <~ y12      0.3873      0.0170   22.8111    0.0000 [ 0.3641; 0.4253 ] 
#>   eta1 <~ y13      0.4542      0.0181   25.1470    0.0000 [ 0.4247; 0.4853 ] 
#>   eta2 <~ y21      0.3058      0.0235   13.0058    0.0000 [ 0.2639; 0.3401 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9022    0.0000 [ 0.4113; 0.4741 ] 
#>   eta2 <~ y23      0.4735      0.0233   20.2862    0.0000 [ 0.4302; 0.5119 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.5600    0.0000 [ 0.4112; 0.4841 ] 
#>   eta3 <~ y32      0.3521      0.0199   17.7012    0.0000 [ 0.3171; 0.3942 ] 
#>   eta3 <~ y33      0.3999      0.0221   18.1287    0.0000 [ 0.3638; 0.4395 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0432   15.5519    0.0000 [ 0.6049; 0.7426 ] 
#>   eta3 ~ eta1       0.6634      0.0394   16.8397    0.0000 [ 0.5967; 0.7267 ] 
#>   eta3 ~ eta2       0.3052      0.0839    3.6353    0.0003 [ 0.2002; 0.4697 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0619    3.3104    0.0009 [ 0.1277; 0.3499 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03950581 16.78411  3.189744e-63
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03819083 17.00089  8.088836e-65
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02814098 27.05470 3.362551e-161
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04721830 10.93760  7.619052e-28
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03097474 24.38721 2.337353e-131
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03990949 20.03693  2.624602e-89
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03754191 21.90292 2.436684e-106
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04218488 15.59964  7.320732e-55
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03999394 18.68843  6.149348e-78
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5690890          0.7195321
#> 2          0.5806792          0.7082195
#> 3          0.7098219          0.8002091
#> 4          0.4407172          0.5813195
#> 5          0.7008755          0.8239606
#> 6          0.7316228          0.8647218
#> 7          0.7626025          0.8914039
#> 8          0.5859134          0.7173831
#> 9          0.6696000          0.8089694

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
#>  Random seed                        = -1361336907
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
#>   eta2 ~ eta1      0.6713      0.0432   15.5519    0.0000 [ 0.5573; 0.7805 ] 
#>   eta3 ~ eta1      0.4585      0.0843    5.4389    0.0000 [ 0.2634; 0.6993 ] 
#>   eta3 ~ eta2      0.3052      0.0839    3.6353    0.0003 [ 0.0618; 0.4959 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0395   16.7841    0.0000 [ 0.5750; 0.7793 ] 
#>   eta1 =~ y12      0.6493      0.0382   17.0009    0.0000 [ 0.5453; 0.7428 ] 
#>   eta1 =~ y13      0.7613      0.0281   27.0547    0.0000 [ 0.6897; 0.8352 ] 
#>   eta2 =~ y21      0.5165      0.0472   10.9376    0.0000 [ 0.3938; 0.6380 ] 
#>   eta2 =~ y22      0.7554      0.0310   24.3872    0.0000 [ 0.6725; 0.8327 ] 
#>   eta2 =~ y23      0.7997      0.0399   20.0369    0.0000 [ 0.6961; 0.9024 ] 
#>   eta3 =~ y31      0.8223      0.0375   21.9029    0.0000 [ 0.7250; 0.9191 ] 
#>   eta3 =~ y32      0.6581      0.0422   15.5996    0.0000 [ 0.5548; 0.7730 ] 
#>   eta3 =~ y33      0.7474      0.0400   18.6884    0.0000 [ 0.6514; 0.8582 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0216   18.3157    0.0000 [ 0.3455; 0.4572 ] 
#>   eta1 <~ y12      0.3873      0.0170   22.8111    0.0000 [ 0.3379; 0.4257 ] 
#>   eta1 <~ y13      0.4542      0.0181   25.1470    0.0000 [ 0.4050; 0.4984 ] 
#>   eta2 <~ y21      0.3058      0.0235   13.0058    0.0000 [ 0.2461; 0.3677 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9022    0.0000 [ 0.3943; 0.4999 ] 
#>   eta2 <~ y23      0.4735      0.0233   20.2862    0.0000 [ 0.4145; 0.5352 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.5600    0.0000 [ 0.3879; 0.4845 ] 
#>   eta3 <~ y32      0.3521      0.0199   17.7012    0.0000 [ 0.3010; 0.4039 ] 
#>   eta3 <~ y33      0.3999      0.0221   18.1287    0.0000 [ 0.3435; 0.4576 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0432   15.5519    0.0000 [ 0.5573; 0.7805 ] 
#>   eta3 ~ eta1       0.6634      0.0394   16.8397    0.0000 [ 0.5653; 0.7690 ] 
#>   eta3 ~ eta2       0.3052      0.0839    3.6353    0.0003 [ 0.0618; 0.4959 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0619    3.3104    0.0009 [ 0.0258; 0.3458 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04316731 15.551895 1.544666e-54
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08430082  5.438936 5.359976e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08394212  3.635256 2.777044e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55730726          0.7805442          0.5841136          0.7537378
#> 2         0.26336550          0.6993218          0.3157153          0.6469719
#> 3         0.06183022          0.4959315          0.1139573          0.4438044
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5801462          0.7444947          0.6048665          0.7426436
#> 2          0.2365277          0.5944067          0.2948510          0.5521062
#> 3          0.1939919          0.5231330          0.2001826          0.4697452
```
