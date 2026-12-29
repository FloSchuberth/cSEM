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
#>  Random seed                        = 638564463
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
#>   eta2 ~ eta1      0.6713      0.0483   13.9003    0.0000 [ 0.5769; 0.7543 ] 
#>   eta3 ~ eta1      0.4585      0.0833    5.5033    0.0000 [ 0.3730; 0.6438 ] 
#>   eta3 ~ eta2      0.3052      0.0848    3.6001    0.0003 [ 0.0828; 0.3957 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0442   15.0116    0.0000 [ 0.5679; 0.7053 ] 
#>   eta1 =~ y12      0.6493      0.0392   16.5430    0.0000 [ 0.5897; 0.7497 ] 
#>   eta1 =~ y13      0.7613      0.0268   28.3813    0.0000 [ 0.7203; 0.8020 ] 
#>   eta2 =~ y21      0.5165      0.0451   11.4427    0.0000 [ 0.4115; 0.5524 ] 
#>   eta2 =~ y22      0.7554      0.0355   21.2735    0.0000 [ 0.6920; 0.8205 ] 
#>   eta2 =~ y23      0.7997      0.0369   21.6704    0.0000 [ 0.7305; 0.8588 ] 
#>   eta3 =~ y31      0.8223      0.0358   22.9563    0.0000 [ 0.7598; 0.8872 ] 
#>   eta3 =~ y32      0.6581      0.0306   21.4937    0.0000 [ 0.5977; 0.7083 ] 
#>   eta3 =~ y33      0.7474      0.0409   18.2705    0.0000 [ 0.6825; 0.8155 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0246   16.1004    0.0000 [ 0.3440; 0.4268 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.5217    0.0000 [ 0.3588; 0.4323 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.5426    0.0000 [ 0.4236; 0.4961 ] 
#>   eta2 <~ y21      0.3058      0.0243   12.5769    0.0000 [ 0.2451; 0.3282 ] 
#>   eta2 <~ y22      0.4473      0.0219   20.3873    0.0000 [ 0.4232; 0.4860 ] 
#>   eta2 <~ y23      0.4735      0.0185   25.6297    0.0000 [ 0.4450; 0.5071 ] 
#>   eta3 <~ y31      0.4400      0.0213   20.6129    0.0000 [ 0.4127; 0.4897 ] 
#>   eta3 <~ y32      0.3521      0.0150   23.4506    0.0000 [ 0.3255; 0.3743 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.5942    0.0000 [ 0.3726; 0.4415 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0483   13.9003    0.0000 [ 0.5769; 0.7543 ] 
#>   eta3 ~ eta1       0.6634      0.0412   16.1071    0.0000 [ 0.5944; 0.7521 ] 
#>   eta3 ~ eta2       0.3052      0.0848    3.6001    0.0003 [ 0.0828; 0.3957 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0586    3.4970    0.0005 [ 0.0592; 0.2727 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04417063 15.01156  6.168430e-51
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03924783 16.54303  1.797515e-61
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02682560 28.38132 3.439100e-177
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04513393 11.44272  2.557442e-30
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03550836 21.27352 1.997281e-100
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03690128 21.67035 3.907713e-104
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03581919 22.95633 1.273730e-116
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03061684 21.49369 1.783429e-102
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04090885 18.27047  1.422089e-74
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5678992          0.7052547
#> 2          0.5897108          0.7497279
#> 3          0.7203208          0.8020199
#> 4          0.4115372          0.5524290
#> 5          0.6919665          0.8204634
#> 6          0.7304847          0.8587885
#> 7          0.7598380          0.8871711
#> 8          0.5977114          0.7082501
#> 9          0.6825279          0.8154635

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
#>  Random seed                        = 638564463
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
#>   eta2 ~ eta1      0.6713      0.0483   13.9003    0.0000 [ 0.5406; 0.7904 ] 
#>   eta3 ~ eta1      0.4585      0.0833    5.5033    0.0000 [ 0.2041; 0.6349 ] 
#>   eta3 ~ eta2      0.3052      0.0848    3.6001    0.0003 [ 0.1286; 0.5670 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0442   15.0116    0.0000 [ 0.5639; 0.7923 ] 
#>   eta1 =~ y12      0.6493      0.0392   16.5430    0.0000 [ 0.5452; 0.7481 ] 
#>   eta1 =~ y13      0.7613      0.0268   28.3813    0.0000 [ 0.6968; 0.8355 ] 
#>   eta2 =~ y21      0.5165      0.0451   11.4427    0.0000 [ 0.4205; 0.6539 ] 
#>   eta2 =~ y22      0.7554      0.0355   21.2735    0.0000 [ 0.6586; 0.8422 ] 
#>   eta2 =~ y23      0.7997      0.0369   21.6704    0.0000 [ 0.7058; 0.8966 ] 
#>   eta3 =~ y31      0.8223      0.0358   22.9563    0.0000 [ 0.7296; 0.9148 ] 
#>   eta3 =~ y32      0.6581      0.0306   21.4937    0.0000 [ 0.5841; 0.7424 ] 
#>   eta3 =~ y33      0.7474      0.0409   18.2705    0.0000 [ 0.6458; 0.8573 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0246   16.1004    0.0000 [ 0.3365; 0.4636 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.5217    0.0000 [ 0.3326; 0.4302 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.5426    0.0000 [ 0.3994; 0.5036 ] 
#>   eta2 <~ y21      0.3058      0.0243   12.5769    0.0000 [ 0.2526; 0.3783 ] 
#>   eta2 <~ y22      0.4473      0.0219   20.3873    0.0000 [ 0.3832; 0.4967 ] 
#>   eta2 <~ y23      0.4735      0.0185   25.6297    0.0000 [ 0.4222; 0.5178 ] 
#>   eta3 <~ y31      0.4400      0.0213   20.6129    0.0000 [ 0.3820; 0.4924 ] 
#>   eta3 <~ y32      0.3521      0.0150   23.4506    0.0000 [ 0.3140; 0.3917 ] 
#>   eta3 <~ y33      0.3999      0.0185   21.5942    0.0000 [ 0.3521; 0.4478 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0483   13.9003    0.0000 [ 0.5406; 0.7904 ] 
#>   eta3 ~ eta1       0.6634      0.0412   16.1071    0.0000 [ 0.5452; 0.7582 ] 
#>   eta3 ~ eta2       0.3052      0.0848    3.6001    0.0003 [ 0.1286; 0.5670 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0586    3.4970    0.0005 [ 0.0807; 0.3837 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04829619 13.900339 6.304173e-44
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08331494  5.503296 3.727554e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08476161  3.600110 3.180826e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5405991          0.7903597          0.5705904          0.7603683
#> 2          0.2040570          0.6349148          0.2557946          0.5831772
#> 3          0.1286483          0.5669875          0.1812842          0.5143515
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.55874436          0.7554149         0.57688899          0.7542759
#> 2         0.35657753          0.6562698         0.37301296          0.6437635
#> 3         0.06238497          0.4074143         0.08277008          0.3957457
```
