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
#>  Random seed                        = 47344879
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
#>   eta2 ~ eta1      0.6713      0.0407   16.4889    0.0000 [ 0.6214; 0.7491 ] 
#>   eta3 ~ eta1      0.4585      0.0828    5.5351    0.0000 [ 0.3373; 0.5944 ] 
#>   eta3 ~ eta2      0.3052      0.0883    3.4551    0.0006 [ 0.1558; 0.4490 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0420   15.7788    0.0000 [ 0.5809; 0.7461 ] 
#>   eta1 =~ y12      0.6493      0.0374   17.3403    0.0000 [ 0.5896; 0.7200 ] 
#>   eta1 =~ y13      0.7613      0.0325   23.4406    0.0000 [ 0.6910; 0.8140 ] 
#>   eta2 =~ y21      0.5165      0.0488   10.5876    0.0000 [ 0.4434; 0.6170 ] 
#>   eta2 =~ y22      0.7554      0.0382   19.7867    0.0000 [ 0.6657; 0.8349 ] 
#>   eta2 =~ y23      0.7997      0.0324   24.7178    0.0000 [ 0.7480; 0.8592 ] 
#>   eta3 =~ y31      0.8223      0.0309   26.5761    0.0000 [ 0.7645; 0.8706 ] 
#>   eta3 =~ y32      0.6581      0.0384   17.1431    0.0000 [ 0.5971; 0.7387 ] 
#>   eta3 =~ y33      0.7474      0.0363   20.5637    0.0000 [ 0.6788; 0.8026 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0232   17.0136    0.0000 [ 0.3515; 0.4302 ] 
#>   eta1 <~ y12      0.3873      0.0211   18.3658    0.0000 [ 0.3593; 0.4283 ] 
#>   eta1 <~ y13      0.4542      0.0177   25.6417    0.0000 [ 0.4158; 0.4795 ] 
#>   eta2 <~ y21      0.3058      0.0242   12.6155    0.0000 [ 0.2721; 0.3505 ] 
#>   eta2 <~ y22      0.4473      0.0209   21.3684    0.0000 [ 0.3989; 0.4759 ] 
#>   eta2 <~ y23      0.4735      0.0198   23.9599    0.0000 [ 0.4380; 0.5114 ] 
#>   eta3 <~ y31      0.4400      0.0190   23.1790    0.0000 [ 0.4076; 0.4769 ] 
#>   eta3 <~ y32      0.3521      0.0176   19.9810    0.0000 [ 0.3183; 0.3832 ] 
#>   eta3 <~ y33      0.3999      0.0165   24.2867    0.0000 [ 0.3658; 0.4279 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0407   16.4889    0.0000 [ 0.6214; 0.7491 ] 
#>   eta3 ~ eta1       0.6634      0.0334   19.8599    0.0000 [ 0.6141; 0.7272 ] 
#>   eta3 ~ eta2       0.3052      0.0883    3.4551    0.0006 [ 0.1558; 0.4490 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0586    3.4936    0.0005 [ 0.1158; 0.3052 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04202290 15.77877  4.355726e-56
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03744336 17.34027  2.336402e-67
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03247981 23.44058 1.649090e-121
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04877927 10.58759  3.402456e-26
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03817652 19.78671  3.875491e-87
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03235172 24.71781 6.882407e-135
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03094048 26.57610 1.282501e-155
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03838671 17.14314  7.072176e-66
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03634682 20.56367  5.806626e-94
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5808640          0.7461318
#> 2          0.5896473          0.7200114
#> 3          0.6910009          0.8139626
#> 4          0.4434074          0.6170341
#> 5          0.6657366          0.8349304
#> 6          0.7479580          0.8591507
#> 7          0.7645361          0.8706238
#> 8          0.5970848          0.7387176
#> 9          0.6787944          0.8026260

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
#>  Random seed                        = 47344879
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
#>   eta2 ~ eta1      0.6713      0.0407   16.4889    0.0000 [ 0.5673; 0.7778 ] 
#>   eta3 ~ eta1      0.4585      0.0828    5.5351    0.0000 [ 0.2470; 0.6753 ] 
#>   eta3 ~ eta2      0.3052      0.0883    3.4551    0.0006 [ 0.0598; 0.5165 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0420   15.7788    0.0000 [ 0.5504; 0.7677 ] 
#>   eta1 =~ y12      0.6493      0.0374   17.3403    0.0000 [ 0.5523; 0.7459 ] 
#>   eta1 =~ y13      0.7613      0.0325   23.4406    0.0000 [ 0.6783; 0.8462 ] 
#>   eta2 =~ y21      0.5165      0.0488   10.5876    0.0000 [ 0.3820; 0.6343 ] 
#>   eta2 =~ y22      0.7554      0.0382   19.7867    0.0000 [ 0.6597; 0.8571 ] 
#>   eta2 =~ y23      0.7997      0.0324   24.7178    0.0000 [ 0.7168; 0.8841 ] 
#>   eta3 =~ y31      0.8223      0.0309   26.5761    0.0000 [ 0.7428; 0.9028 ] 
#>   eta3 =~ y32      0.6581      0.0384   17.1431    0.0000 [ 0.5567; 0.7552 ] 
#>   eta3 =~ y33      0.7474      0.0363   20.5637    0.0000 [ 0.6656; 0.8535 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0232   17.0136    0.0000 [ 0.3342; 0.4545 ] 
#>   eta1 <~ y12      0.3873      0.0211   18.3658    0.0000 [ 0.3338; 0.4429 ] 
#>   eta1 <~ y13      0.4542      0.0177   25.6417    0.0000 [ 0.4102; 0.5018 ] 
#>   eta2 <~ y21      0.3058      0.0242   12.6155    0.0000 [ 0.2395; 0.3649 ] 
#>   eta2 <~ y22      0.4473      0.0209   21.3684    0.0000 [ 0.3963; 0.5045 ] 
#>   eta2 <~ y23      0.4735      0.0198   23.9599    0.0000 [ 0.4241; 0.5263 ] 
#>   eta3 <~ y31      0.4400      0.0190   23.1790    0.0000 [ 0.3880; 0.4861 ] 
#>   eta3 <~ y32      0.3521      0.0176   19.9810    0.0000 [ 0.3031; 0.3942 ] 
#>   eta3 <~ y33      0.3999      0.0165   24.2867    0.0000 [ 0.3612; 0.4463 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0407   16.4889    0.0000 [ 0.5673; 0.7778 ] 
#>   eta3 ~ eta1       0.6634      0.0334   19.8599    0.0000 [ 0.5698; 0.7425 ] 
#>   eta3 ~ eta2       0.3052      0.0883    3.4551    0.0006 [ 0.0598; 0.5165 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0586    3.4936    0.0005 [ 0.0434; 0.3466 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04071419 16.488932 4.406728e-61
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08283658  5.535076 3.110932e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08831821  3.455133 5.500224e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.56726507          0.7778159          0.5925481          0.7525328
#> 2         0.24695307          0.6753371          0.2983936          0.6238965
#> 3         0.05981582          0.5165477          0.1146604          0.4617032
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.6122443          0.7715964          0.6213602          0.7490604
#> 2          0.2566285          0.6114123          0.3373383          0.5943626
#> 3          0.1290196          0.4955809          0.1558354          0.4490068
```
