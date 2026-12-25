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
#>  Random seed                        = 932725885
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
#>   eta2 ~ eta1      0.6713      0.0445   15.0993    0.0000 [ 0.5771; 0.7520 ] 
#>   eta3 ~ eta1      0.4585      0.0802    5.7202    0.0000 [ 0.3094; 0.5742 ] 
#>   eta3 ~ eta2      0.3052      0.0791    3.8575    0.0001 [ 0.1925; 0.4965 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0403   16.4571    0.0000 [ 0.5842; 0.7279 ] 
#>   eta1 =~ y12      0.6493      0.0381   17.0485    0.0000 [ 0.5745; 0.7114 ] 
#>   eta1 =~ y13      0.7613      0.0234   32.5111    0.0000 [ 0.7304; 0.8051 ] 
#>   eta2 =~ y21      0.5165      0.0511   10.0994    0.0000 [ 0.4076; 0.5829 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0336    0.0000 [ 0.6946; 0.8499 ] 
#>   eta2 =~ y23      0.7997      0.0413   19.3842    0.0000 [ 0.7155; 0.8689 ] 
#>   eta3 =~ y31      0.8223      0.0337   24.3904    0.0000 [ 0.7778; 0.8935 ] 
#>   eta3 =~ y32      0.6581      0.0342   19.2430    0.0000 [ 0.5901; 0.7290 ] 
#>   eta3 =~ y33      0.7474      0.0406   18.4319    0.0000 [ 0.6832; 0.8241 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0198   19.9487    0.0000 [ 0.3682; 0.4265 ] 
#>   eta1 <~ y12      0.3873      0.0171   22.6757    0.0000 [ 0.3513; 0.4160 ] 
#>   eta1 <~ y13      0.4542      0.0186   24.4154    0.0000 [ 0.4225; 0.4908 ] 
#>   eta2 <~ y21      0.3058      0.0276   11.0693    0.0000 [ 0.2389; 0.3462 ] 
#>   eta2 <~ y22      0.4473      0.0197   22.6724    0.0000 [ 0.4223; 0.4898 ] 
#>   eta2 <~ y23      0.4735      0.0247   19.1914    0.0000 [ 0.4205; 0.5288 ] 
#>   eta3 <~ y31      0.4400      0.0158   27.8244    0.0000 [ 0.4155; 0.4666 ] 
#>   eta3 <~ y32      0.3521      0.0153   23.0851    0.0000 [ 0.3232; 0.3777 ] 
#>   eta3 <~ y33      0.3999      0.0209   19.1045    0.0000 [ 0.3547; 0.4305 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0445   15.0993    0.0000 [ 0.5771; 0.7520 ] 
#>   eta3 ~ eta1       0.6634      0.0413   16.0646    0.0000 [ 0.5998; 0.7275 ] 
#>   eta3 ~ eta2       0.3052      0.0791    3.8575    0.0001 [ 0.1925; 0.4965 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0540    3.7964    0.0001 [ 0.1349; 0.3099 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04029078 16.45711  7.457545e-61
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03808413 17.04852  3.585227e-65
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02341805 32.51106 7.439921e-232
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05113727 10.09938  5.559106e-24
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03770601 20.03361  2.805395e-89
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04125346 19.38416  1.050059e-83
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03371318 24.39038 2.163400e-131
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03419777 19.24303  1.614734e-82
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04055063 18.43188  7.290948e-76
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5842118          0.7279208
#> 2          0.5745373          0.7113825
#> 3          0.7304002          0.8051122
#> 4          0.4076180          0.5828763
#> 5          0.6946074          0.8499204
#> 6          0.7154595          0.8689016
#> 7          0.7777720          0.8934982
#> 8          0.5901362          0.7289722
#> 9          0.6831657          0.8240956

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
#>  Random seed                        = 932725885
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
#>   eta2 ~ eta1      0.6713      0.0445   15.0993    0.0000 [ 0.5607; 0.7907 ] 
#>   eta3 ~ eta1      0.4585      0.0802    5.7202    0.0000 [ 0.2401; 0.6546 ] 
#>   eta3 ~ eta2      0.3052      0.0791    3.8575    0.0001 [ 0.1077; 0.5168 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0403   16.4571    0.0000 [ 0.5646; 0.7730 ] 
#>   eta1 =~ y12      0.6493      0.0381   17.0485    0.0000 [ 0.5496; 0.7466 ] 
#>   eta1 =~ y13      0.7613      0.0234   32.5111    0.0000 [ 0.6955; 0.8166 ] 
#>   eta2 =~ y21      0.5165      0.0511   10.0994    0.0000 [ 0.3948; 0.6593 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0336    0.0000 [ 0.6494; 0.8444 ] 
#>   eta2 =~ y23      0.7997      0.0413   19.3842    0.0000 [ 0.7008; 0.9141 ] 
#>   eta3 =~ y31      0.8223      0.0337   24.3904    0.0000 [ 0.7342; 0.9085 ] 
#>   eta3 =~ y32      0.6581      0.0342   19.2430    0.0000 [ 0.5693; 0.7462 ] 
#>   eta3 =~ y33      0.7474      0.0406   18.4319    0.0000 [ 0.6472; 0.8569 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0198   19.9487    0.0000 [ 0.3483; 0.4508 ] 
#>   eta1 <~ y12      0.3873      0.0171   22.6757    0.0000 [ 0.3431; 0.4314 ] 
#>   eta1 <~ y13      0.4542      0.0186   24.4154    0.0000 [ 0.4032; 0.4994 ] 
#>   eta2 <~ y21      0.3058      0.0276   11.0693    0.0000 [ 0.2393; 0.3822 ] 
#>   eta2 <~ y22      0.4473      0.0197   22.6724    0.0000 [ 0.3890; 0.4910 ] 
#>   eta2 <~ y23      0.4735      0.0247   19.1914    0.0000 [ 0.4118; 0.5394 ] 
#>   eta3 <~ y31      0.4400      0.0158   27.8244    0.0000 [ 0.3977; 0.4795 ] 
#>   eta3 <~ y32      0.3521      0.0153   23.0851    0.0000 [ 0.3119; 0.3908 ] 
#>   eta3 <~ y33      0.3999      0.0209   19.1045    0.0000 [ 0.3474; 0.4557 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0445   15.0993    0.0000 [ 0.5607; 0.7907 ] 
#>   eta3 ~ eta1       0.6634      0.0413   16.0646    0.0000 [ 0.5518; 0.7654 ] 
#>   eta3 ~ eta2       0.3052      0.0791    3.8575    0.0001 [ 0.1077; 0.5168 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0540    3.7964    0.0001 [ 0.0717; 0.3508 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04446112 15.099337 1.635702e-51
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08015631  5.720158 1.064250e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07910581  3.857506 1.145499e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5607254          0.7906532          0.5883352          0.7630434
#> 2          0.2401126          0.6546358          0.2898887          0.6048596
#> 3          0.1076780          0.5167686          0.1568018          0.4676448
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5670795          0.7600531          0.5770827          0.7519768
#> 2          0.2523672          0.6550931          0.3093612          0.5742472
#> 3          0.1535815          0.5049890          0.1925297          0.4965392
```
