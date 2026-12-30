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
#>  Random seed                        = -488424732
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
#>   eta2 ~ eta1      0.6713      0.0462   14.5301    0.0000 [ 0.5964; 0.7717 ] 
#>   eta3 ~ eta1      0.4585      0.0840    5.4601    0.0000 [ 0.3223; 0.5764 ] 
#>   eta3 ~ eta2      0.3052      0.0828    3.6845    0.0002 [ 0.1814; 0.4481 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0409   16.2092    0.0000 [ 0.5790; 0.7244 ] 
#>   eta1 =~ y12      0.6493      0.0432   15.0229    0.0000 [ 0.5760; 0.7290 ] 
#>   eta1 =~ y13      0.7613      0.0307   24.8332    0.0000 [ 0.7145; 0.8250 ] 
#>   eta2 =~ y21      0.5165      0.0544    9.4970    0.0000 [ 0.4416; 0.6221 ] 
#>   eta2 =~ y22      0.7554      0.0411   18.3976    0.0000 [ 0.6720; 0.8074 ] 
#>   eta2 =~ y23      0.7997      0.0383   20.8594    0.0000 [ 0.7354; 0.8751 ] 
#>   eta3 =~ y31      0.8223      0.0414   19.8607    0.0000 [ 0.7360; 0.8911 ] 
#>   eta3 =~ y32      0.6581      0.0406   16.2018    0.0000 [ 0.5926; 0.7418 ] 
#>   eta3 =~ y33      0.7474      0.0384   19.4695    0.0000 [ 0.6859; 0.8270 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0223   17.7110    0.0000 [ 0.3517; 0.4346 ] 
#>   eta1 <~ y12      0.3873      0.0198   19.5811    0.0000 [ 0.3622; 0.4286 ] 
#>   eta1 <~ y13      0.4542      0.0196   23.1899    0.0000 [ 0.4264; 0.4897 ] 
#>   eta2 <~ y21      0.3058      0.0311    9.8472    0.0000 [ 0.2611; 0.3684 ] 
#>   eta2 <~ y22      0.4473      0.0217   20.6387    0.0000 [ 0.4087; 0.4763 ] 
#>   eta2 <~ y23      0.4735      0.0206   22.9879    0.0000 [ 0.4394; 0.5149 ] 
#>   eta3 <~ y31      0.4400      0.0216   20.3997    0.0000 [ 0.3874; 0.4710 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5191    0.0000 [ 0.3232; 0.3845 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6779    0.0000 [ 0.3661; 0.4348 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0462   14.5301    0.0000 [ 0.5964; 0.7717 ] 
#>   eta3 ~ eta1       0.6634      0.0363   18.2797    0.0000 [ 0.6143; 0.7306 ] 
#>   eta3 ~ eta2       0.3052      0.0828    3.6845    0.0002 [ 0.1814; 0.4481 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0581    3.5234    0.0004 [ 0.1270; 0.3448 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04090697 16.209217  4.340658e-59
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04321933 15.022860  5.201454e-51
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03065845 24.833151 3.932573e-136
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05438070  9.497024  2.159741e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.04105907 18.397584  1.373538e-75
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03833595 20.859366  1.253208e-96
#> 7 eta3 =~ y31  Common factor 0.8222773 0.04140231 19.860662  8.912848e-88
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04061708 16.201777  4.899068e-59
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03838959 19.469450  1.994003e-84
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5790127          0.7243523
#> 2          0.5760192          0.7290089
#> 3          0.7144552          0.8249761
#> 4          0.4415686          0.6221017
#> 5          0.6720010          0.8074487
#> 6          0.7353947          0.8751224
#> 7          0.7360063          0.8910937
#> 8          0.5925652          0.7417832
#> 9          0.6859283          0.8269581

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
#>  Random seed                        = -488424732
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
#>   eta2 ~ eta1      0.6713      0.0462   14.5301    0.0000 [ 0.5425; 0.7814 ] 
#>   eta3 ~ eta1      0.4585      0.0840    5.4601    0.0000 [ 0.2607; 0.6950 ] 
#>   eta3 ~ eta2      0.3052      0.0828    3.6845    0.0002 [ 0.0662; 0.4945 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0409   16.2092    0.0000 [ 0.5593; 0.7708 ] 
#>   eta1 =~ y12      0.6493      0.0432   15.0229    0.0000 [ 0.5312; 0.7547 ] 
#>   eta1 =~ y13      0.7613      0.0307   24.8332    0.0000 [ 0.6792; 0.8377 ] 
#>   eta2 =~ y21      0.5165      0.0544    9.4970    0.0000 [ 0.3679; 0.6491 ] 
#>   eta2 =~ y22      0.7554      0.0411   18.3976    0.0000 [ 0.6575; 0.8698 ] 
#>   eta2 =~ y23      0.7997      0.0383   20.8594    0.0000 [ 0.6984; 0.8966 ] 
#>   eta3 =~ y31      0.8223      0.0414   19.8607    0.0000 [ 0.7220; 0.9361 ] 
#>   eta3 =~ y32      0.6581      0.0406   16.2018    0.0000 [ 0.5377; 0.7478 ] 
#>   eta3 =~ y33      0.7474      0.0384   19.4695    0.0000 [ 0.6460; 0.8445 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0223   17.7110    0.0000 [ 0.3412; 0.4567 ] 
#>   eta1 <~ y12      0.3873      0.0198   19.5811    0.0000 [ 0.3348; 0.4371 ] 
#>   eta1 <~ y13      0.4542      0.0196   23.1899    0.0000 [ 0.4042; 0.5055 ] 
#>   eta2 <~ y21      0.3058      0.0311    9.8472    0.0000 [ 0.2214; 0.3820 ] 
#>   eta2 <~ y22      0.4473      0.0217   20.6387    0.0000 [ 0.3968; 0.5089 ] 
#>   eta2 <~ y23      0.4735      0.0206   22.9879    0.0000 [ 0.4197; 0.5262 ] 
#>   eta3 <~ y31      0.4400      0.0216   20.3997    0.0000 [ 0.3910; 0.5025 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5191    0.0000 [ 0.2975; 0.3958 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6779    0.0000 [ 0.3491; 0.4542 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0462   14.5301    0.0000 [ 0.5425; 0.7814 ] 
#>   eta3 ~ eta1       0.6634      0.0363   18.2797    0.0000 [ 0.5697; 0.7574 ] 
#>   eta3 ~ eta2       0.3052      0.0828    3.6845    0.0002 [ 0.0662; 0.4945 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0581    3.5234    0.0004 [ 0.0354; 0.3361 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04620286 14.530127 7.807557e-48
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08397449  5.460072 4.759405e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08281969  3.684524 2.291305e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54249912          0.7814342          0.5711906          0.7527428
#> 2         0.26070174          0.6949704          0.3128489          0.6428232
#> 3         0.06622728          0.4945240          0.1176573          0.4430939
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5854667          0.7863980          0.5963610          0.7716995
#> 2          0.2703561          0.5786877          0.3222635          0.5763888
#> 3          0.1738975          0.4748052          0.1814074          0.4481244
```
