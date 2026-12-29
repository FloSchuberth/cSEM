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
#>  Random seed                        = 1359978717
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
#>   eta2 ~ eta1      0.6713      0.0492   13.6582    0.0000 [ 0.5805; 0.7430 ] 
#>   eta3 ~ eta1      0.4585      0.0574    7.9946    0.0000 [ 0.3774; 0.5709 ] 
#>   eta3 ~ eta2      0.3052      0.0613    4.9784    0.0000 [ 0.2038; 0.4202 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0407   16.2956    0.0000 [ 0.5992; 0.7294 ] 
#>   eta1 =~ y12      0.6493      0.0465   13.9717    0.0000 [ 0.5722; 0.7165 ] 
#>   eta1 =~ y13      0.7613      0.0309   24.6212    0.0000 [ 0.6953; 0.8063 ] 
#>   eta2 =~ y21      0.5165      0.0475   10.8722    0.0000 [ 0.4428; 0.6145 ] 
#>   eta2 =~ y22      0.7554      0.0370   20.4122    0.0000 [ 0.7030; 0.8129 ] 
#>   eta2 =~ y23      0.7997      0.0392   20.3961    0.0000 [ 0.7219; 0.8558 ] 
#>   eta3 =~ y31      0.8223      0.0280   29.3775    0.0000 [ 0.7801; 0.8699 ] 
#>   eta3 =~ y32      0.6581      0.0481   13.6688    0.0000 [ 0.5619; 0.7190 ] 
#>   eta3 =~ y33      0.7474      0.0416   17.9568    0.0000 [ 0.6673; 0.8086 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0239   16.5797    0.0000 [ 0.3581; 0.4364 ] 
#>   eta1 <~ y12      0.3873      0.0199   19.4908    0.0000 [ 0.3623; 0.4274 ] 
#>   eta1 <~ y13      0.4542      0.0219   20.7145    0.0000 [ 0.4196; 0.4912 ] 
#>   eta2 <~ y21      0.3058      0.0243   12.6029    0.0000 [ 0.2735; 0.3580 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9172    0.0000 [ 0.4083; 0.4795 ] 
#>   eta2 <~ y23      0.4735      0.0246   19.2342    0.0000 [ 0.4285; 0.5089 ] 
#>   eta3 <~ y31      0.4400      0.0178   24.6604    0.0000 [ 0.4144; 0.4819 ] 
#>   eta3 <~ y32      0.3521      0.0224   15.7243    0.0000 [ 0.3099; 0.3854 ] 
#>   eta3 <~ y33      0.3999      0.0200   20.0137    0.0000 [ 0.3639; 0.4305 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0492   13.6582    0.0000 [ 0.5805; 0.7430 ] 
#>   eta3 ~ eta1       0.6634      0.0305   21.7851    0.0000 [ 0.6119; 0.7229 ] 
#>   eta3 ~ eta2       0.3052      0.0613    4.9784    0.0000 [ 0.2038; 0.4202 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0470    4.3598    0.0000 [ 0.1298; 0.2976 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04069020 16.29557  1.061146e-59
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04647093 13.97170  2.320151e-44
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03092240 24.62118 7.494545e-134
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04750252 10.87216  1.564608e-27
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03700668 20.41220  1.302889e-92
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03920665 20.39612  1.810129e-92
#> 7 eta3 =~ y31  Common factor 0.8222773 0.02799004 29.37749 1.064861e-189
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04814378 13.66883  1.558908e-42
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04162340 17.95682  4.244064e-72
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5991875          0.7294254
#> 2          0.5722331          0.7165068
#> 3          0.6953304          0.8062575
#> 4          0.4428150          0.6145163
#> 5          0.7029845          0.8129269
#> 6          0.7218850          0.8558496
#> 7          0.7801066          0.8698730
#> 8          0.5619074          0.7190465
#> 9          0.6673409          0.8086482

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
#>  Random seed                        = 1359978717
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
#>   eta2 ~ eta1      0.6713      0.0492   13.6582    0.0000 [ 0.5433; 0.7975 ] 
#>   eta3 ~ eta1      0.4585      0.0574    7.9946    0.0000 [ 0.3129; 0.6095 ] 
#>   eta3 ~ eta2      0.3052      0.0613    4.9784    0.0000 [ 0.1380; 0.4549 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0407   16.2956    0.0000 [ 0.5731; 0.7835 ] 
#>   eta1 =~ y12      0.6493      0.0465   13.9717    0.0000 [ 0.5240; 0.7644 ] 
#>   eta1 =~ y13      0.7613      0.0309   24.6212    0.0000 [ 0.6874; 0.8473 ] 
#>   eta2 =~ y21      0.5165      0.0475   10.8722    0.0000 [ 0.3844; 0.6301 ] 
#>   eta2 =~ y22      0.7554      0.0370   20.4122    0.0000 [ 0.6565; 0.8479 ] 
#>   eta2 =~ y23      0.7997      0.0392   20.3961    0.0000 [ 0.7064; 0.9092 ] 
#>   eta3 =~ y31      0.8223      0.0280   29.3775    0.0000 [ 0.7450; 0.8897 ] 
#>   eta3 =~ y32      0.6581      0.0481   13.6688    0.0000 [ 0.5404; 0.7893 ] 
#>   eta3 =~ y33      0.7474      0.0416   17.9568    0.0000 [ 0.6420; 0.8573 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0239   16.5797    0.0000 [ 0.3386; 0.4620 ] 
#>   eta1 <~ y12      0.3873      0.0199   19.4908    0.0000 [ 0.3290; 0.4317 ] 
#>   eta1 <~ y13      0.4542      0.0219   20.7145    0.0000 [ 0.3958; 0.5092 ] 
#>   eta2 <~ y21      0.3058      0.0243   12.6029    0.0000 [ 0.2387; 0.3642 ] 
#>   eta2 <~ y22      0.4473      0.0204   21.9172    0.0000 [ 0.3939; 0.4994 ] 
#>   eta2 <~ y23      0.4735      0.0246   19.2342    0.0000 [ 0.4158; 0.5431 ] 
#>   eta3 <~ y31      0.4400      0.0178   24.6604    0.0000 [ 0.3902; 0.4824 ] 
#>   eta3 <~ y32      0.3521      0.0224   15.7243    0.0000 [ 0.2974; 0.4132 ] 
#>   eta3 <~ y33      0.3999      0.0200   20.0137    0.0000 [ 0.3487; 0.4521 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0492   13.6582    0.0000 [ 0.5433; 0.7975 ] 
#>   eta3 ~ eta1       0.6634      0.0305   21.7851    0.0000 [ 0.5807; 0.7382 ] 
#>   eta3 ~ eta2       0.3052      0.0613    4.9784    0.0000 [ 0.1380; 0.4549 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0470    4.3598    0.0000 [ 0.0768; 0.3198 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04915237 13.658212 1.803578e-42
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.05735214  7.994589 1.300069e-15
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.06129503  4.978399 6.411238e-07
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5433438          0.7975320          0.5738668          0.7670090
#> 2          0.3128991          0.6094920          0.3485141          0.5738770
#> 3          0.1379509          0.4549342          0.1760144          0.4168707
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5768701          0.7630775          0.5805234          0.7430334
#> 2          0.3694594          0.5797027          0.3773546          0.5708757
#> 3          0.1907504          0.4305712          0.2038453          0.4201777
```
