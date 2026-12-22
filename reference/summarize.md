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
#>  Random seed                        = -122886921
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
#>   eta2 ~ eta1      0.6713      0.0374   17.9621    0.0000 [ 0.5719; 0.7184 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3865    0.0000 [ 0.2910; 0.5895 ] 
#>   eta3 ~ eta2      0.3052      0.0873    3.4946    0.0005 [ 0.1617; 0.4408 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0456   14.5443    0.0000 [ 0.5719; 0.7269 ] 
#>   eta1 =~ y12      0.6493      0.0402   16.1534    0.0000 [ 0.5528; 0.7014 ] 
#>   eta1 =~ y13      0.7613      0.0398   19.1233    0.0000 [ 0.6941; 0.8407 ] 
#>   eta2 =~ y21      0.5165      0.0555    9.2990    0.0000 [ 0.4285; 0.5988 ] 
#>   eta2 =~ y22      0.7554      0.0460   16.4152    0.0000 [ 0.6644; 0.8334 ] 
#>   eta2 =~ y23      0.7997      0.0433   18.4480    0.0000 [ 0.7219; 0.8643 ] 
#>   eta3 =~ y31      0.8223      0.0325   25.3208    0.0000 [ 0.7617; 0.8730 ] 
#>   eta3 =~ y32      0.6581      0.0450   14.6172    0.0000 [ 0.6058; 0.7531 ] 
#>   eta3 =~ y33      0.7474      0.0455   16.4389    0.0000 [ 0.6528; 0.8413 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0257   15.3859    0.0000 [ 0.3521; 0.4309 ] 
#>   eta1 <~ y12      0.3873      0.0194   19.9186    0.0000 [ 0.3539; 0.4309 ] 
#>   eta1 <~ y13      0.4542      0.0238   19.1050    0.0000 [ 0.4194; 0.4982 ] 
#>   eta2 <~ y21      0.3058      0.0312    9.7884    0.0000 [ 0.2457; 0.3704 ] 
#>   eta2 <~ y22      0.4473      0.0251   17.8414    0.0000 [ 0.4119; 0.5044 ] 
#>   eta2 <~ y23      0.4735      0.0228   20.7272    0.0000 [ 0.4384; 0.5182 ] 
#>   eta3 <~ y31      0.4400      0.0226   19.4554    0.0000 [ 0.4013; 0.4865 ] 
#>   eta3 <~ y32      0.3521      0.0202   17.4188    0.0000 [ 0.3178; 0.3888 ] 
#>   eta3 <~ y33      0.3999      0.0193   20.6865    0.0000 [ 0.3634; 0.4258 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0374   17.9621    0.0000 [ 0.5719; 0.7184 ] 
#>   eta3 ~ eta1       0.6634      0.0455   14.5712    0.0000 [ 0.5863; 0.7400 ] 
#>   eta3 ~ eta2       0.3052      0.0873    3.4946    0.0005 [ 0.1617; 0.4408 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0605    3.3842    0.0007 [ 0.1016; 0.3015 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04558953 14.544345  6.343510e-48
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04019443 16.153432  1.074162e-58
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03981256 19.123257  1.616877e-81
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05553866  9.299015  1.417528e-20
#> 5 eta2 =~ y22  Common factor 0.7553877 0.04601757 16.415202  1.488857e-60
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04334701 18.447957  5.415406e-76
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03247438 25.320803 1.885149e-141
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04502016 14.617206  2.181703e-48
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04546669 16.438939  1.006655e-60
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5718576          0.7269002
#> 2          0.5527591          0.7013972
#> 3          0.6941206          0.8406799
#> 4          0.4284769          0.5988108
#> 5          0.6644018          0.8334462
#> 6          0.7218759          0.8643031
#> 7          0.7616710          0.8730142
#> 8          0.6058120          0.7531467
#> 9          0.6528289          0.8413068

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
#>  Random seed                        = -122886921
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
#>   eta2 ~ eta1      0.6713      0.0374   17.9621    0.0000 [ 0.5853; 0.7786 ] 
#>   eta3 ~ eta1      0.4585      0.0851    5.3865    0.0000 [ 0.2351; 0.6753 ] 
#>   eta3 ~ eta2      0.3052      0.0873    3.4946    0.0005 [ 0.0811; 0.5327 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0456   14.5443    0.0000 [ 0.5479; 0.7836 ] 
#>   eta1 =~ y12      0.6493      0.0402   16.1534    0.0000 [ 0.5412; 0.7491 ] 
#>   eta1 =~ y13      0.7613      0.0398   19.1233    0.0000 [ 0.6602; 0.8661 ] 
#>   eta2 =~ y21      0.5165      0.0555    9.2990    0.0000 [ 0.3794; 0.6667 ] 
#>   eta2 =~ y22      0.7554      0.0460   16.4152    0.0000 [ 0.6377; 0.8757 ] 
#>   eta2 =~ y23      0.7997      0.0433   18.4480    0.0000 [ 0.6829; 0.9071 ] 
#>   eta3 =~ y31      0.8223      0.0325   25.3208    0.0000 [ 0.7402; 0.9082 ] 
#>   eta3 =~ y32      0.6581      0.0450   14.6172    0.0000 [ 0.5322; 0.7650 ] 
#>   eta3 =~ y33      0.7474      0.0455   16.4389    0.0000 [ 0.6368; 0.8719 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0257   15.3859    0.0000 [ 0.3308; 0.4638 ] 
#>   eta1 <~ y12      0.3873      0.0194   19.9186    0.0000 [ 0.3349; 0.4354 ] 
#>   eta1 <~ y13      0.4542      0.0238   19.1050    0.0000 [ 0.3938; 0.5167 ] 
#>   eta2 <~ y21      0.3058      0.0312    9.7884    0.0000 [ 0.2289; 0.3904 ] 
#>   eta2 <~ y22      0.4473      0.0251   17.8414    0.0000 [ 0.3831; 0.5127 ] 
#>   eta2 <~ y23      0.4735      0.0228   20.7272    0.0000 [ 0.4115; 0.5296 ] 
#>   eta3 <~ y31      0.4400      0.0226   19.4554    0.0000 [ 0.3825; 0.4994 ] 
#>   eta3 <~ y32      0.3521      0.0202   17.4188    0.0000 [ 0.2951; 0.3997 ] 
#>   eta3 <~ y33      0.3999      0.0193   20.6865    0.0000 [ 0.3541; 0.4541 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0374   17.9621    0.0000 [ 0.5853; 0.7786 ] 
#>   eta3 ~ eta1       0.6634      0.0455   14.5712    0.0000 [ 0.5466; 0.7820 ] 
#>   eta3 ~ eta2       0.3052      0.0873    3.4946    0.0005 [ 0.0811; 0.5327 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0605    3.3842    0.0007 [ 0.0526; 0.3657 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03737495 17.962123 3.857670e-72
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08512200  5.386466 7.185637e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08732191  3.494554 4.748545e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.58530894          0.7785911          0.6085183          0.7553817
#> 2         0.23505122          0.6752541          0.2879110          0.6223944
#> 3         0.08113902          0.5327186          0.1353649          0.4784927
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5548174          0.7232267          0.5718696          0.7184408
#> 2          0.2822492          0.6282938          0.2909595          0.5895464
#> 3          0.1508602          0.4966362          0.1616661          0.4408088
```
