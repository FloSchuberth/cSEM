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
#>  Random seed                        = -373103622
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
#>   eta2 ~ eta1      0.6713      0.0447   15.0343    0.0000 [ 0.5946; 0.7340 ] 
#>   eta3 ~ eta1      0.4585      0.0788    5.8154    0.0000 [ 0.3138; 0.5955 ] 
#>   eta3 ~ eta2      0.3052      0.0857    3.5602    0.0004 [ 0.1584; 0.4713 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0382   17.3444    0.0000 [ 0.5950; 0.7233 ] 
#>   eta1 =~ y12      0.6493      0.0388   16.7468    0.0000 [ 0.5624; 0.6970 ] 
#>   eta1 =~ y13      0.7613      0.0286   26.6466    0.0000 [ 0.7017; 0.8130 ] 
#>   eta2 =~ y21      0.5165      0.0463   11.1427    0.0000 [ 0.4265; 0.6108 ] 
#>   eta2 =~ y22      0.7554      0.0260   29.0872    0.0000 [ 0.7109; 0.7923 ] 
#>   eta2 =~ y23      0.7997      0.0346   23.0829    0.0000 [ 0.7245; 0.8529 ] 
#>   eta3 =~ y31      0.8223      0.0305   26.9457    0.0000 [ 0.7725; 0.8744 ] 
#>   eta3 =~ y32      0.6581      0.0382   17.2406    0.0000 [ 0.5968; 0.7319 ] 
#>   eta3 =~ y33      0.7474      0.0456   16.3794    0.0000 [ 0.6426; 0.8173 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0204   19.3533    0.0000 [ 0.3587; 0.4307 ] 
#>   eta1 <~ y12      0.3873      0.0173   22.3710    0.0000 [ 0.3419; 0.4069 ] 
#>   eta1 <~ y13      0.4542      0.0194   23.3972    0.0000 [ 0.4251; 0.4968 ] 
#>   eta2 <~ y21      0.3058      0.0251   12.1903    0.0000 [ 0.2633; 0.3529 ] 
#>   eta2 <~ y22      0.4473      0.0191   23.4552    0.0000 [ 0.4110; 0.4822 ] 
#>   eta2 <~ y23      0.4735      0.0155   30.5748    0.0000 [ 0.4423; 0.5008 ] 
#>   eta3 <~ y31      0.4400      0.0213   20.6273    0.0000 [ 0.3951; 0.4701 ] 
#>   eta3 <~ y32      0.3521      0.0167   21.0939    0.0000 [ 0.3273; 0.3857 ] 
#>   eta3 <~ y33      0.3999      0.0211   18.9469    0.0000 [ 0.3475; 0.4403 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0447   15.0343    0.0000 [ 0.5946; 0.7340 ] 
#>   eta3 ~ eta1       0.6634      0.0350   18.9403    0.0000 [ 0.5991; 0.7173 ] 
#>   eta3 ~ eta2       0.3052      0.0857    3.5602    0.0004 [ 0.1584; 0.4713 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0561    3.6517    0.0003 [ 0.1150; 0.3100 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03822956 17.34443  2.173350e-67
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03877037 16.74676  5.979882e-63
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02857192 26.64664 1.957411e-156
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04634907 11.14272  7.770741e-29
#> 5 eta2 =~ y22  Common factor 0.7553877 0.02596974 29.08722 5.208280e-186
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03464314 23.08289 6.878579e-118
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03051604 26.94574 6.398899e-160
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03816968 17.24062  1.316226e-66
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04563207 16.37936  2.685566e-60
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5950498          0.7233260
#> 2          0.5624155          0.6970104
#> 3          0.7017368          0.8129786
#> 4          0.4264928          0.6108218
#> 5          0.7109272          0.7923452
#> 6          0.7244744          0.8528555
#> 7          0.7724780          0.8743742
#> 8          0.5968338          0.7318963
#> 9          0.6426188          0.8172856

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
#>  Random seed                        = -373103622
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
#>   eta2 ~ eta1      0.6713      0.0447   15.0343    0.0000 [ 0.5560; 0.7869 ] 
#>   eta3 ~ eta1      0.4585      0.0788    5.8154    0.0000 [ 0.2623; 0.6700 ] 
#>   eta3 ~ eta2      0.3052      0.0857    3.5602    0.0004 [ 0.0810; 0.5242 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0382   17.3444    0.0000 [ 0.5656; 0.7633 ] 
#>   eta1 =~ y12      0.6493      0.0388   16.7468    0.0000 [ 0.5568; 0.7573 ] 
#>   eta1 =~ y13      0.7613      0.0286   26.6466    0.0000 [ 0.6831; 0.8309 ] 
#>   eta2 =~ y21      0.5165      0.0463   11.1427    0.0000 [ 0.3835; 0.6232 ] 
#>   eta2 =~ y22      0.7554      0.0260   29.0872    0.0000 [ 0.6927; 0.8270 ] 
#>   eta2 =~ y23      0.7997      0.0346   23.0829    0.0000 [ 0.7223; 0.9015 ] 
#>   eta3 =~ y31      0.8223      0.0305   26.9457    0.0000 [ 0.7429; 0.9007 ] 
#>   eta3 =~ y32      0.6581      0.0382   17.2406    0.0000 [ 0.5542; 0.7516 ] 
#>   eta3 =~ y33      0.7474      0.0456   16.3794    0.0000 [ 0.6279; 0.8639 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0204   19.3533    0.0000 [ 0.3425; 0.4482 ] 
#>   eta1 <~ y12      0.3873      0.0173   22.3710    0.0000 [ 0.3463; 0.4359 ] 
#>   eta1 <~ y13      0.4542      0.0194   23.3972    0.0000 [ 0.3999; 0.5003 ] 
#>   eta2 <~ y21      0.3058      0.0251   12.1903    0.0000 [ 0.2322; 0.3620 ] 
#>   eta2 <~ y22      0.4473      0.0191   23.4552    0.0000 [ 0.3988; 0.4975 ] 
#>   eta2 <~ y23      0.4735      0.0155   30.5748    0.0000 [ 0.4392; 0.5193 ] 
#>   eta3 <~ y31      0.4400      0.0213   20.6273    0.0000 [ 0.3866; 0.4969 ] 
#>   eta3 <~ y32      0.3521      0.0167   21.0939    0.0000 [ 0.3082; 0.3945 ] 
#>   eta3 <~ y33      0.3999      0.0211   18.9469    0.0000 [ 0.3468; 0.4560 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0447   15.0343    0.0000 [ 0.5560; 0.7869 ] 
#>   eta3 ~ eta1       0.6634      0.0350   18.9403    0.0000 [ 0.5797; 0.7608 ] 
#>   eta3 ~ eta2       0.3052      0.0857    3.5602    0.0004 [ 0.0810; 0.5242 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0561    3.6517    0.0003 [ 0.0591; 0.3492 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04465351 15.034281 4.377741e-51
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07884407  5.815361 6.050301e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08571279  3.560158 3.706312e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55602099          0.7869437          0.5837503          0.7592144
#> 2         0.26226784          0.6700049          0.3112291          0.6210436
#> 3         0.08098564          0.5242438          0.1342123          0.4710172
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5473078          0.7544578          0.5946268          0.7340231
#> 2          0.3121456          0.6191232          0.3138328          0.5954970
#> 3          0.1386360          0.4905425          0.1584301          0.4713245
```
