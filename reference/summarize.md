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
#>  Random seed                        = -1161485497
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
#>   eta2 ~ eta1      0.6713      0.0461   14.5582    0.0000 [ 0.6017; 0.7606 ] 
#>   eta3 ~ eta1      0.4585      0.0863    5.3143    0.0000 [ 0.3334; 0.6591 ] 
#>   eta3 ~ eta2      0.3052      0.0879    3.4716    0.0005 [ 0.1449; 0.4464 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0430   15.4380    0.0000 [ 0.5835; 0.7271 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2714    0.0000 [ 0.5557; 0.6954 ] 
#>   eta1 =~ y13      0.7613      0.0344   22.1530    0.0000 [ 0.6966; 0.8246 ] 
#>   eta2 =~ y21      0.5165      0.0601    8.5931    0.0000 [ 0.3959; 0.5884 ] 
#>   eta2 =~ y22      0.7554      0.0401   18.8213    0.0000 [ 0.6747; 0.8349 ] 
#>   eta2 =~ y23      0.7997      0.0356   22.4600    0.0000 [ 0.7438; 0.8738 ] 
#>   eta3 =~ y31      0.8223      0.0386   21.2881    0.0000 [ 0.7499; 0.8884 ] 
#>   eta3 =~ y32      0.6581      0.0350   18.8155    0.0000 [ 0.5894; 0.7098 ] 
#>   eta3 =~ y33      0.7474      0.0358   20.9051    0.0000 [ 0.6783; 0.7985 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0222   17.7783    0.0000 [ 0.3610; 0.4377 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7459    0.0000 [ 0.3574; 0.4192 ] 
#>   eta1 <~ y13      0.4542      0.0233   19.4615    0.0000 [ 0.4178; 0.4977 ] 
#>   eta2 <~ y21      0.3058      0.0318    9.6304    0.0000 [ 0.2344; 0.3472 ] 
#>   eta2 <~ y22      0.4473      0.0218   20.5330    0.0000 [ 0.4066; 0.4998 ] 
#>   eta2 <~ y23      0.4735      0.0243   19.4937    0.0000 [ 0.4259; 0.5240 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.5723    0.0000 [ 0.4118; 0.4707 ] 
#>   eta3 <~ y32      0.3521      0.0172   20.4481    0.0000 [ 0.3246; 0.3929 ] 
#>   eta3 <~ y33      0.3999      0.0191   20.9504    0.0000 [ 0.3575; 0.4311 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0461   14.5582    0.0000 [ 0.6017; 0.7606 ] 
#>   eta3 ~ eta1       0.6634      0.0414   16.0271    0.0000 [ 0.6054; 0.7619 ] 
#>   eta3 ~ eta2       0.3052      0.0879    3.4716    0.0005 [ 0.1449; 0.4464 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0580    3.5332    0.0004 [ 0.0922; 0.2963 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04295044 15.43802  9.084439e-54
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03990299 16.27141  1.574857e-59
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03436755 22.15304 9.750738e-109
#> 4 eta2 =~ y21  Common factor 0.5164548 0.06010076  8.59315  8.461720e-18
#> 5 eta2 =~ y22  Common factor 0.7553877 0.04013463 18.82134  5.048767e-79
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03560398 22.45995 1.023005e-111
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03862613 21.28811 1.463057e-100
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03497476 18.81554  5.633623e-79
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03575313 20.90514  4.807988e-97
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5835159          0.7271457
#> 2          0.5556954          0.6953749
#> 3          0.6966211          0.8246150
#> 4          0.3959142          0.5884307
#> 5          0.6747441          0.8349093
#> 6          0.7437625          0.8737977
#> 7          0.7498919          0.8883738
#> 8          0.5893975          0.7097565
#> 9          0.6782505          0.7985245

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
#>  Random seed                        = -1161485497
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
#>   eta2 ~ eta1      0.6713      0.0461   14.5582    0.0000 [ 0.5564; 0.7949 ] 
#>   eta3 ~ eta1      0.4585      0.0863    5.3143    0.0000 [ 0.2250; 0.6711 ] 
#>   eta3 ~ eta2      0.3052      0.0879    3.4716    0.0005 [ 0.0843; 0.5389 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0430   15.4380    0.0000 [ 0.5536; 0.7757 ] 
#>   eta1 =~ y12      0.6493      0.0399   16.2714    0.0000 [ 0.5530; 0.7593 ] 
#>   eta1 =~ y13      0.7613      0.0344   22.1530    0.0000 [ 0.6804; 0.8581 ] 
#>   eta2 =~ y21      0.5165      0.0601    8.5931    0.0000 [ 0.3653; 0.6761 ] 
#>   eta2 =~ y22      0.7554      0.0401   18.8213    0.0000 [ 0.6508; 0.8584 ] 
#>   eta2 =~ y23      0.7997      0.0356   22.4600    0.0000 [ 0.7111; 0.8952 ] 
#>   eta3 =~ y31      0.8223      0.0386   21.2881    0.0000 [ 0.7254; 0.9252 ] 
#>   eta3 =~ y32      0.6581      0.0350   18.8155    0.0000 [ 0.5708; 0.7517 ] 
#>   eta3 =~ y33      0.7474      0.0358   20.9051    0.0000 [ 0.6655; 0.8504 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0222   17.7783    0.0000 [ 0.3346; 0.4497 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7459    0.0000 [ 0.3390; 0.4355 ] 
#>   eta1 <~ y13      0.4542      0.0233   19.4615    0.0000 [ 0.3932; 0.5139 ] 
#>   eta2 <~ y21      0.3058      0.0318    9.6304    0.0000 [ 0.2256; 0.3899 ] 
#>   eta2 <~ y22      0.4473      0.0218   20.5330    0.0000 [ 0.3890; 0.5017 ] 
#>   eta2 <~ y23      0.4735      0.0243   19.4937    0.0000 [ 0.4109; 0.5366 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.5723    0.0000 [ 0.3885; 0.4850 ] 
#>   eta3 <~ y32      0.3521      0.0172   20.4481    0.0000 [ 0.3054; 0.3945 ] 
#>   eta3 <~ y33      0.3999      0.0191   20.9504    0.0000 [ 0.3517; 0.4505 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0461   14.5582    0.0000 [ 0.5564; 0.7949 ] 
#>   eta3 ~ eta1       0.6634      0.0414   16.0271    0.0000 [ 0.5523; 0.7664 ] 
#>   eta3 ~ eta2       0.3052      0.0879    3.4716    0.0005 [ 0.0843; 0.5389 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0580    3.5332    0.0004 [ 0.0614; 0.3612 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04611365 14.558237 5.177564e-48
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08627816  5.314285 1.070768e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08790046  3.471553 5.174567e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55639854          0.7948723          0.5850346          0.7662363
#> 2         0.22496486          0.6711468          0.2785426          0.6175691
#> 3         0.08429025          0.5388618          0.1388754          0.4842766
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5624909          0.7621407          0.6017188          0.7605650
#> 2          0.2922506          0.6669378          0.3333606          0.6590593
#> 3          0.1047538          0.4663231          0.1448561          0.4464059
```
