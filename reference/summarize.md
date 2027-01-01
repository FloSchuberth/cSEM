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
#>  Random seed                        = 615599742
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
#>   eta2 ~ eta1      0.6713      0.0562   11.9553    0.0000 [ 0.5604; 0.7457 ] 
#>   eta3 ~ eta1      0.4585      0.0786    5.8363    0.0000 [ 0.3377; 0.5879 ] 
#>   eta3 ~ eta2      0.3052      0.0960    3.1793    0.0015 [ 0.1594; 0.4606 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0375   17.6687    0.0000 [ 0.5800; 0.7234 ] 
#>   eta1 =~ y12      0.6493      0.0436   14.8947    0.0000 [ 0.5491; 0.7145 ] 
#>   eta1 =~ y13      0.7613      0.0329   23.1067    0.0000 [ 0.7017; 0.8163 ] 
#>   eta2 =~ y21      0.5165      0.0490   10.5479    0.0000 [ 0.4327; 0.5928 ] 
#>   eta2 =~ y22      0.7554      0.0353   21.4267    0.0000 [ 0.7020; 0.8198 ] 
#>   eta2 =~ y23      0.7997      0.0347   23.0460    0.0000 [ 0.7184; 0.8404 ] 
#>   eta3 =~ y31      0.8223      0.0296   27.8090    0.0000 [ 0.7822; 0.8785 ] 
#>   eta3 =~ y32      0.6581      0.0425   15.4875    0.0000 [ 0.5568; 0.7221 ] 
#>   eta3 =~ y33      0.7474      0.0412   18.1482    0.0000 [ 0.6925; 0.8108 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0206   19.2454    0.0000 [ 0.3528; 0.4243 ] 
#>   eta1 <~ y12      0.3873      0.0201   19.3123    0.0000 [ 0.3491; 0.4236 ] 
#>   eta1 <~ y13      0.4542      0.0217   20.9420    0.0000 [ 0.4236; 0.5036 ] 
#>   eta2 <~ y21      0.3058      0.0273   11.2181    0.0000 [ 0.2561; 0.3558 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.6852    0.0000 [ 0.4101; 0.4863 ] 
#>   eta2 <~ y23      0.4735      0.0173   27.3583    0.0000 [ 0.4445; 0.4987 ] 
#>   eta3 <~ y31      0.4400      0.0208   21.1121    0.0000 [ 0.4109; 0.4785 ] 
#>   eta3 <~ y32      0.3521      0.0197   17.8903    0.0000 [ 0.3050; 0.3830 ] 
#>   eta3 <~ y33      0.3999      0.0183   21.8651    0.0000 [ 0.3728; 0.4352 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0562   11.9553    0.0000 [ 0.5604; 0.7457 ] 
#>   eta3 ~ eta1       0.6634      0.0400   16.5883    0.0000 [ 0.5814; 0.7386 ] 
#>   eta3 ~ eta2       0.3052      0.0960    3.1793    0.0015 [ 0.1594; 0.4606 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0680    3.0135    0.0026 [ 0.1187; 0.3224 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03752791 17.66871  7.304198e-70
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04359120 14.89470  3.567628e-50
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03294918 23.10667 3.967816e-118
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04896298 10.54786  5.196524e-26
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03525453 21.42669 7.535814e-102
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03469865 23.04596 1.614598e-117
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02956871 27.80904 3.372883e-170
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04249038 15.48748  4.214915e-54
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04118441 18.14823  1.326078e-73
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5800136          0.7234005
#> 2          0.5491132          0.7145467
#> 3          0.7017394          0.8162848
#> 4          0.4327202          0.5927655
#> 5          0.7019842          0.8198299
#> 6          0.7183858          0.8403887
#> 7          0.7821869          0.8784976
#> 8          0.5568068          0.7220880
#> 9          0.6925155          0.8107739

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
#>  Random seed                        = 615599742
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
#>   eta2 ~ eta1      0.6713      0.0562   11.9553    0.0000 [ 0.5278; 0.8182 ] 
#>   eta3 ~ eta1      0.4585      0.0786    5.8363    0.0000 [ 0.2531; 0.6594 ] 
#>   eta3 ~ eta2      0.3052      0.0960    3.1793    0.0015 [ 0.0569; 0.5533 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0375   17.6687    0.0000 [ 0.5791; 0.7732 ] 
#>   eta1 =~ y12      0.6493      0.0436   14.8947    0.0000 [ 0.5352; 0.7606 ] 
#>   eta1 =~ y13      0.7613      0.0329   23.1067    0.0000 [ 0.6716; 0.8420 ] 
#>   eta2 =~ y21      0.5165      0.0490   10.5479    0.0000 [ 0.4008; 0.6540 ] 
#>   eta2 =~ y22      0.7554      0.0353   21.4267    0.0000 [ 0.6586; 0.8409 ] 
#>   eta2 =~ y23      0.7997      0.0347   23.0460    0.0000 [ 0.7144; 0.8938 ] 
#>   eta3 =~ y31      0.8223      0.0296   27.8090    0.0000 [ 0.7391; 0.8920 ] 
#>   eta3 =~ y32      0.6581      0.0425   15.4875    0.0000 [ 0.5509; 0.7707 ] 
#>   eta3 =~ y33      0.7474      0.0412   18.1482    0.0000 [ 0.6444; 0.8574 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0206   19.2454    0.0000 [ 0.3485; 0.4548 ] 
#>   eta1 <~ y12      0.3873      0.0201   19.3123    0.0000 [ 0.3332; 0.4369 ] 
#>   eta1 <~ y13      0.4542      0.0217   20.9420    0.0000 [ 0.3932; 0.5053 ] 
#>   eta2 <~ y21      0.3058      0.0273   11.2181    0.0000 [ 0.2405; 0.3814 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.6852    0.0000 [ 0.3829; 0.5004 ] 
#>   eta2 <~ y23      0.4735      0.0173   27.3583    0.0000 [ 0.4292; 0.5187 ] 
#>   eta3 <~ y31      0.4400      0.0208   21.1121    0.0000 [ 0.3827; 0.4905 ] 
#>   eta3 <~ y32      0.3521      0.0197   17.8903    0.0000 [ 0.3032; 0.4050 ] 
#>   eta3 <~ y33      0.3999      0.0183   21.8651    0.0000 [ 0.3551; 0.4496 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0562   11.9553    0.0000 [ 0.5278; 0.8182 ] 
#>   eta3 ~ eta1       0.6634      0.0400   16.5883    0.0000 [ 0.5584; 0.7652 ] 
#>   eta3 ~ eta2       0.3052      0.0960    3.1793    0.0015 [ 0.0569; 0.5533 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0680    3.0135    0.0026 [ 0.0297; 0.3813 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.05615360 11.955305 6.090962e-33
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07856101  5.836315 5.336797e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09598022  3.179313 1.476248e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.52781385          0.8182086          0.5626846          0.7833378
#> 2         0.25314216          0.6594153          0.3019276          0.6106299
#> 3         0.05690951          0.5532650          0.1165121          0.4936624
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.4964605          0.7605343          0.5604310          0.7456533
#> 2          0.3267413          0.6010990          0.3377211          0.5878620
#> 3          0.1045934          0.4983543          0.1594385          0.4606242
```
