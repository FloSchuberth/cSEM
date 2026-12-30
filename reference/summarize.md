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
#>  Random seed                        = 1299033122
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
#>   eta2 ~ eta1      0.6713      0.0375   17.9123    0.0000 [ 0.5978; 0.7366 ] 
#>   eta3 ~ eta1      0.4585      0.0710    6.4602    0.0000 [ 0.3618; 0.5991 ] 
#>   eta3 ~ eta2      0.3052      0.0710    4.2972    0.0000 [ 0.1537; 0.4166 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0425   15.5848    0.0000 [ 0.5680; 0.7424 ] 
#>   eta1 =~ y12      0.6493      0.0409   15.8795    0.0000 [ 0.5655; 0.7121 ] 
#>   eta1 =~ y13      0.7613      0.0318   23.9750    0.0000 [ 0.7061; 0.8073 ] 
#>   eta2 =~ y21      0.5165      0.0522    9.9000    0.0000 [ 0.4185; 0.6050 ] 
#>   eta2 =~ y22      0.7554      0.0379   19.9542    0.0000 [ 0.6919; 0.8263 ] 
#>   eta2 =~ y23      0.7997      0.0472   16.9391    0.0000 [ 0.6740; 0.8511 ] 
#>   eta3 =~ y31      0.8223      0.0348   23.6311    0.0000 [ 0.7542; 0.8888 ] 
#>   eta3 =~ y32      0.6581      0.0352   18.6876    0.0000 [ 0.5837; 0.7077 ] 
#>   eta3 =~ y33      0.7474      0.0350   21.3784    0.0000 [ 0.6869; 0.8040 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0233   16.9468    0.0000 [ 0.3500; 0.4437 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.4148    0.0000 [ 0.3548; 0.4249 ] 
#>   eta1 <~ y13      0.4542      0.0180   25.2980    0.0000 [ 0.4283; 0.5011 ] 
#>   eta2 <~ y21      0.3058      0.0303   10.0928    0.0000 [ 0.2587; 0.3629 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4319    0.0000 [ 0.4174; 0.4973 ] 
#>   eta2 <~ y23      0.4735      0.0233   20.3141    0.0000 [ 0.4326; 0.5054 ] 
#>   eta3 <~ y31      0.4400      0.0177   24.9015    0.0000 [ 0.4071; 0.4683 ] 
#>   eta3 <~ y32      0.3521      0.0152   23.1773    0.0000 [ 0.3242; 0.3737 ] 
#>   eta3 <~ y33      0.3999      0.0190   21.0446    0.0000 [ 0.3650; 0.4332 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0375   17.9123    0.0000 [ 0.5978; 0.7366 ] 
#>   eta3 ~ eta1       0.6634      0.0412   16.1076    0.0000 [ 0.5863; 0.7292 ] 
#>   eta3 ~ eta2       0.3052      0.0710    4.2972    0.0000 [ 0.1537; 0.4166 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0456    4.4879    0.0000 [ 0.1007; 0.2790 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04254589 15.584815  9.233042e-55
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04088770 15.879541  8.781918e-57
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03175582 23.975002 5.070407e-127
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05216708  9.900014  4.162171e-23
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03785599 19.954244  1.376888e-88
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04720822 16.939076  2.317341e-64
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03479640 23.631101 1.846613e-123
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03521415 18.687627  6.242862e-78
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03496168 21.378381 2.123690e-101
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5680050          0.7424024
#> 2          0.5654574          0.7121381
#> 3          0.7061054          0.8072682
#> 4          0.4185045          0.6049608
#> 5          0.6918997          0.8263334
#> 6          0.6740078          0.8510717
#> 7          0.7541834          0.8887983
#> 8          0.5836709          0.7076877
#> 9          0.6868695          0.8040040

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
#>  Random seed                        = 1299033122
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
#>   eta2 ~ eta1      0.6713      0.0375   17.9123    0.0000 [ 0.5723; 0.7662 ] 
#>   eta3 ~ eta1      0.4585      0.0710    6.4602    0.0000 [ 0.2635; 0.6306 ] 
#>   eta3 ~ eta2      0.3052      0.0710    4.2972    0.0000 [ 0.1333; 0.5005 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0425   15.5848    0.0000 [ 0.5587; 0.7788 ] 
#>   eta1 =~ y12      0.6493      0.0409   15.8795    0.0000 [ 0.5472; 0.7586 ] 
#>   eta1 =~ y13      0.7613      0.0318   23.9750    0.0000 [ 0.6783; 0.8425 ] 
#>   eta2 =~ y21      0.5165      0.0522    9.9000    0.0000 [ 0.3892; 0.6590 ] 
#>   eta2 =~ y22      0.7554      0.0379   19.9542    0.0000 [ 0.6580; 0.8538 ] 
#>   eta2 =~ y23      0.7997      0.0472   16.9391    0.0000 [ 0.6928; 0.9369 ] 
#>   eta3 =~ y31      0.8223      0.0348   23.6311    0.0000 [ 0.7280; 0.9080 ] 
#>   eta3 =~ y32      0.6581      0.0352   18.6876    0.0000 [ 0.5704; 0.7525 ] 
#>   eta3 =~ y33      0.7474      0.0350   21.3784    0.0000 [ 0.6561; 0.8369 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0233   16.9468    0.0000 [ 0.3364; 0.4571 ] 
#>   eta1 <~ y12      0.3873      0.0190   20.4148    0.0000 [ 0.3385; 0.4366 ] 
#>   eta1 <~ y13      0.4542      0.0180   25.2980    0.0000 [ 0.4046; 0.4975 ] 
#>   eta2 <~ y21      0.3058      0.0303   10.0928    0.0000 [ 0.2273; 0.3840 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4319    0.0000 [ 0.3810; 0.5000 ] 
#>   eta2 <~ y23      0.4735      0.0233   20.3141    0.0000 [ 0.4151; 0.5357 ] 
#>   eta3 <~ y31      0.4400      0.0177   24.9015    0.0000 [ 0.3928; 0.4841 ] 
#>   eta3 <~ y32      0.3521      0.0152   23.1773    0.0000 [ 0.3154; 0.3939 ] 
#>   eta3 <~ y33      0.3999      0.0190   21.0446    0.0000 [ 0.3509; 0.4492 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0375   17.9123    0.0000 [ 0.5723; 0.7662 ] 
#>   eta3 ~ eta1       0.6634      0.0412   16.1076    0.0000 [ 0.5536; 0.7666 ] 
#>   eta3 ~ eta2       0.3052      0.0710    4.2972    0.0000 [ 0.1333; 0.5005 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0456    4.4879    0.0000 [ 0.0950; 0.3311 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03747884 17.912331 9.449378e-72
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07097380  6.460226 1.045468e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07101180  4.297189 1.729778e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5723373          0.7661567          0.5956112          0.7428828
#> 2          0.2635281          0.6305646          0.3076020          0.5864907
#> 3          0.1333059          0.5005388          0.1774034          0.4564413
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5913475          0.7371368          0.5978034          0.7365986
#> 2          0.3465613          0.6260606          0.3617923          0.5990900
#> 3          0.1347652          0.4379894          0.1536997          0.4166437
```
