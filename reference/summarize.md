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
#>  Random seed                        = 1307099410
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
#>   eta2 ~ eta1      0.6713      0.0479   14.0034    0.0000 [ 0.5872; 0.7608 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3891    0.0000 [ 0.3116; 0.6213 ] 
#>   eta3 ~ eta2      0.3052      0.0775    3.9379    0.0001 [ 0.1591; 0.4225 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0436   15.2090    0.0000 [ 0.5794; 0.7254 ] 
#>   eta1 =~ y12      0.6493      0.0381   17.0551    0.0000 [ 0.5546; 0.7006 ] 
#>   eta1 =~ y13      0.7613      0.0236   32.3209    0.0000 [ 0.7152; 0.8003 ] 
#>   eta2 =~ y21      0.5165      0.0543    9.5132    0.0000 [ 0.3906; 0.5889 ] 
#>   eta2 =~ y22      0.7554      0.0352   21.4444    0.0000 [ 0.6833; 0.8202 ] 
#>   eta2 =~ y23      0.7997      0.0359   22.2951    0.0000 [ 0.7343; 0.8553 ] 
#>   eta3 =~ y31      0.8223      0.0341   24.0893    0.0000 [ 0.7756; 0.8945 ] 
#>   eta3 =~ y32      0.6581      0.0347   18.9881    0.0000 [ 0.5758; 0.6993 ] 
#>   eta3 =~ y33      0.7474      0.0374   19.9629    0.0000 [ 0.6757; 0.8082 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0217   18.2189    0.0000 [ 0.3622; 0.4451 ] 
#>   eta1 <~ y12      0.3873      0.0206   18.8305    0.0000 [ 0.3427; 0.4188 ] 
#>   eta1 <~ y13      0.4542      0.0179   25.3787    0.0000 [ 0.4225; 0.4866 ] 
#>   eta2 <~ y21      0.3058      0.0275   11.1181    0.0000 [ 0.2341; 0.3410 ] 
#>   eta2 <~ y22      0.4473      0.0212   21.0799    0.0000 [ 0.4169; 0.4857 ] 
#>   eta2 <~ y23      0.4735      0.0236   20.0921    0.0000 [ 0.4337; 0.5140 ] 
#>   eta3 <~ y31      0.4400      0.0191   23.0065    0.0000 [ 0.4097; 0.4836 ] 
#>   eta3 <~ y32      0.3521      0.0177   19.8571    0.0000 [ 0.3120; 0.3709 ] 
#>   eta3 <~ y33      0.3999      0.0154   25.9079    0.0000 [ 0.3793; 0.4338 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0479   14.0034    0.0000 [ 0.5872; 0.7608 ] 
#>   eta3 ~ eta1       0.6634      0.0440   15.0819    0.0000 [ 0.5890; 0.7359 ] 
#>   eta3 ~ eta2       0.3052      0.0775    3.9379    0.0001 [ 0.1591; 0.4225 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0513    3.9938    0.0001 [ 0.1029; 0.2916 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04359715 15.209019  3.081258e-52
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03806943 17.055101  3.203176e-65
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02355582 32.320915 3.556441e-229
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05428845  9.513162  1.849539e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03522536 21.444427 5.147631e-102
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03586725 22.295091 4.123313e-110
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03413456 24.089294 3.236744e-128
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03465685 18.988131  2.138035e-80
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03744066 19.962899  1.157950e-88
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5794214          0.7254197
#> 2          0.5546310          0.7005772
#> 3          0.7152392          0.8003459
#> 4          0.3905611          0.5888714
#> 5          0.6832889          0.8202189
#> 6          0.7342783          0.8552985
#> 7          0.7756044          0.8944775
#> 8          0.5757596          0.6992522
#> 9          0.6757224          0.8082131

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
#>  Random seed                        = 1307099410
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
#>   eta2 ~ eta1      0.6713      0.0479   14.0034    0.0000 [ 0.5459; 0.7938 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3891    0.0000 [ 0.2128; 0.6528 ] 
#>   eta3 ~ eta2      0.3052      0.0775    3.9379    0.0001 [ 0.1277; 0.5284 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0436   15.2090    0.0000 [ 0.5541; 0.7796 ] 
#>   eta1 =~ y12      0.6493      0.0381   17.0551    0.0000 [ 0.5587; 0.7556 ] 
#>   eta1 =~ y13      0.7613      0.0236   32.3209    0.0000 [ 0.7030; 0.8248 ] 
#>   eta2 =~ y21      0.5165      0.0543    9.5132    0.0000 [ 0.3772; 0.6579 ] 
#>   eta2 =~ y22      0.7554      0.0352   21.4444    0.0000 [ 0.6622; 0.8444 ] 
#>   eta2 =~ y23      0.7997      0.0359   22.2951    0.0000 [ 0.7041; 0.8896 ] 
#>   eta3 =~ y31      0.8223      0.0341   24.0893    0.0000 [ 0.7250; 0.9015 ] 
#>   eta3 =~ y32      0.6581      0.0347   18.9881    0.0000 [ 0.5861; 0.7654 ] 
#>   eta3 =~ y33      0.7474      0.0374   19.9629    0.0000 [ 0.6566; 0.8502 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0217   18.2189    0.0000 [ 0.3381; 0.4504 ] 
#>   eta1 <~ y12      0.3873      0.0206   18.8305    0.0000 [ 0.3352; 0.4416 ] 
#>   eta1 <~ y13      0.4542      0.0179   25.3787    0.0000 [ 0.4049; 0.4974 ] 
#>   eta2 <~ y21      0.3058      0.0275   11.1181    0.0000 [ 0.2370; 0.3792 ] 
#>   eta2 <~ y22      0.4473      0.0212   21.0799    0.0000 [ 0.3929; 0.5027 ] 
#>   eta2 <~ y23      0.4735      0.0236   20.0921    0.0000 [ 0.4126; 0.5345 ] 
#>   eta3 <~ y31      0.4400      0.0191   23.0065    0.0000 [ 0.3816; 0.4805 ] 
#>   eta3 <~ y32      0.3521      0.0177   19.8571    0.0000 [ 0.3126; 0.4043 ] 
#>   eta3 <~ y33      0.3999      0.0154   25.9079    0.0000 [ 0.3598; 0.4396 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0479   14.0034    0.0000 [ 0.5459; 0.7938 ] 
#>   eta3 ~ eta1       0.6634      0.0440   15.0819    0.0000 [ 0.5398; 0.7673 ] 
#>   eta3 ~ eta2       0.3052      0.0775    3.9379    0.0001 [ 0.1277; 0.5284 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0513    3.9938    0.0001 [ 0.0881; 0.3534 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04794071 14.003411 1.485659e-44
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08508026  5.389109 7.080792e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07749075  3.937904 8.219654e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5458912          0.7938135          0.5756618          0.7640429
#> 2          0.2128264          0.6528134          0.2656602          0.5999796
#> 3          0.1276977          0.5284361          0.1758186          0.4803153
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5865119          0.7818281          0.5871684          0.7607864
#> 2          0.3007460          0.6521334          0.3116284          0.6213089
#> 3          0.1132006          0.4354964          0.1590903          0.4225121
```
