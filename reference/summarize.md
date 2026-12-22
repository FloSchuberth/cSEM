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
#>  Random seed                        = -2100877752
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
#>   eta2 ~ eta1      0.6713      0.0496   13.5474    0.0000 [ 0.5854; 0.7529 ] 
#>   eta3 ~ eta1      0.4585      0.0689    6.6551    0.0000 [ 0.3439; 0.5756 ] 
#>   eta3 ~ eta2      0.3052      0.0747    4.0826    0.0000 [ 0.1513; 0.4627 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0373   17.7756    0.0000 [ 0.5834; 0.7136 ] 
#>   eta1 =~ y12      0.6493      0.0454   14.3168    0.0000 [ 0.5763; 0.7276 ] 
#>   eta1 =~ y13      0.7613      0.0296   25.6839    0.0000 [ 0.7044; 0.8154 ] 
#>   eta2 =~ y21      0.5165      0.0570    9.0601    0.0000 [ 0.3977; 0.6374 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.3092    0.0000 [ 0.6847; 0.8055 ] 
#>   eta2 =~ y23      0.7997      0.0311   25.7303    0.0000 [ 0.7371; 0.8511 ] 
#>   eta3 =~ y31      0.8223      0.0302   27.2007    0.0000 [ 0.7661; 0.8902 ] 
#>   eta3 =~ y32      0.6581      0.0379   17.3503    0.0000 [ 0.5789; 0.7262 ] 
#>   eta3 =~ y33      0.7474      0.0408   18.3081    0.0000 [ 0.6459; 0.7953 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0212   18.6865    0.0000 [ 0.3528; 0.4303 ] 
#>   eta1 <~ y12      0.3873      0.0228   17.0202    0.0000 [ 0.3437; 0.4263 ] 
#>   eta1 <~ y13      0.4542      0.0202   22.4480    0.0000 [ 0.4249; 0.5038 ] 
#>   eta2 <~ y21      0.3058      0.0280   10.9109    0.0000 [ 0.2480; 0.3619 ] 
#>   eta2 <~ y22      0.4473      0.0235   19.0220    0.0000 [ 0.4004; 0.4896 ] 
#>   eta2 <~ y23      0.4735      0.0202   23.4618    0.0000 [ 0.4425; 0.5156 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.5016    0.0000 [ 0.4190; 0.4797 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.8866    0.0000 [ 0.3250; 0.3830 ] 
#>   eta3 <~ y33      0.3999      0.0183   21.8226    0.0000 [ 0.3584; 0.4367 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0496   13.5474    0.0000 [ 0.5854; 0.7529 ] 
#>   eta3 ~ eta1       0.6634      0.0370   17.9221    0.0000 [ 0.6139; 0.7532 ] 
#>   eta3 ~ eta2       0.3052      0.0747    4.0826    0.0000 [ 0.1513; 0.4627 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0536    3.8243    0.0001 [ 0.1031; 0.3081 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03730223 17.775610  1.092027e-70
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04535084 14.316778  1.719094e-46
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02964291 25.683910 1.768355e-145
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05700330  9.060087  1.303471e-19
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03385990 22.309214 3.007335e-110
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03107872 25.730264 5.361422e-146
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03023000 27.200705 6.371410e-163
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03792834 17.350320  1.961476e-67
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04082473 18.308121  7.128716e-75
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5834316          0.7135699
#> 2          0.5762726          0.7275658
#> 3          0.7044356          0.8154205
#> 4          0.3977065          0.6373681
#> 5          0.6846945          0.8055273
#> 6          0.7370781          0.8510627
#> 7          0.7660954          0.8901570
#> 8          0.5789348          0.7262315
#> 9          0.6458898          0.7952852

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
#>  Random seed                        = -2100877752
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
#>   eta2 ~ eta1      0.6713      0.0496   13.5474    0.0000 [ 0.5342; 0.7905 ] 
#>   eta3 ~ eta1      0.4585      0.0689    6.6551    0.0000 [ 0.2636; 0.6199 ] 
#>   eta3 ~ eta2      0.3052      0.0747    4.0826    0.0000 [ 0.1241; 0.5106 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0373   17.7756    0.0000 [ 0.5752; 0.7681 ] 
#>   eta1 =~ y12      0.6493      0.0454   14.3168    0.0000 [ 0.5279; 0.7624 ] 
#>   eta1 =~ y13      0.7613      0.0296   25.6839    0.0000 [ 0.6777; 0.8310 ] 
#>   eta2 =~ y21      0.5165      0.0570    9.0601    0.0000 [ 0.3670; 0.6618 ] 
#>   eta2 =~ y22      0.7554      0.0339   22.3092    0.0000 [ 0.6728; 0.8479 ] 
#>   eta2 =~ y23      0.7997      0.0311   25.7303    0.0000 [ 0.7188; 0.8795 ] 
#>   eta3 =~ y31      0.8223      0.0302   27.2007    0.0000 [ 0.7353; 0.8916 ] 
#>   eta3 =~ y32      0.6581      0.0379   17.3503    0.0000 [ 0.5568; 0.7529 ] 
#>   eta3 =~ y33      0.7474      0.0408   18.3081    0.0000 [ 0.6534; 0.8645 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0212   18.6865    0.0000 [ 0.3469; 0.4564 ] 
#>   eta1 <~ y12      0.3873      0.0228   17.0202    0.0000 [ 0.3273; 0.4450 ] 
#>   eta1 <~ y13      0.4542      0.0202   22.4480    0.0000 [ 0.3987; 0.5034 ] 
#>   eta2 <~ y21      0.3058      0.0280   10.9109    0.0000 [ 0.2324; 0.3773 ] 
#>   eta2 <~ y22      0.4473      0.0235   19.0220    0.0000 [ 0.3888; 0.5104 ] 
#>   eta2 <~ y23      0.4735      0.0202   23.4618    0.0000 [ 0.4204; 0.5248 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.5016    0.0000 [ 0.3909; 0.4801 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.8866    0.0000 [ 0.3025; 0.3989 ] 
#>   eta3 <~ y33      0.3999      0.0183   21.8226    0.0000 [ 0.3591; 0.4539 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0496   13.5474    0.0000 [ 0.5342; 0.7905 ] 
#>   eta3 ~ eta1       0.6634      0.0370   17.9221    0.0000 [ 0.5566; 0.7480 ] 
#>   eta3 ~ eta2       0.3052      0.0747    4.0826    0.0000 [ 0.1241; 0.5106 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0536    3.8243    0.0001 [ 0.0721; 0.3491 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04955450 13.547375 8.211470e-42
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.06889566  6.655089 2.831279e-11
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07474496  4.082564 4.454147e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5342188          0.7904867          0.5649916          0.7597140
#> 2          0.2636093          0.6198987          0.3063927          0.5771153
#> 3          0.1240943          0.5106331          0.1705101          0.4642173
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5620005          0.7732646          0.5854002          0.7528533
#> 2          0.3165236          0.5970543          0.3438657          0.5755668
#> 3          0.1380848          0.4647096          0.1513320          0.4626813
```
