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
#>  Random seed                        = 1269261117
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
#>   eta2 ~ eta1      0.6713      0.0391   17.1707    0.0000 [ 0.6072; 0.7343 ] 
#>   eta3 ~ eta1      0.4585      0.0874    5.2483    0.0000 [ 0.2978; 0.6061 ] 
#>   eta3 ~ eta2      0.3052      0.0862    3.5399    0.0004 [ 0.1676; 0.4428 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0403   16.4678    0.0000 [ 0.5937; 0.7278 ] 
#>   eta1 =~ y12      0.6493      0.0476   13.6274    0.0000 [ 0.5406; 0.7241 ] 
#>   eta1 =~ y13      0.7613      0.0298   25.5376    0.0000 [ 0.7100; 0.8075 ] 
#>   eta2 =~ y21      0.5165      0.0578    8.9291    0.0000 [ 0.4126; 0.5942 ] 
#>   eta2 =~ y22      0.7554      0.0399   18.9464    0.0000 [ 0.6562; 0.8016 ] 
#>   eta2 =~ y23      0.7997      0.0390   20.4919    0.0000 [ 0.7406; 0.8734 ] 
#>   eta3 =~ y31      0.8223      0.0318   25.8329    0.0000 [ 0.7622; 0.8818 ] 
#>   eta3 =~ y32      0.6581      0.0457   14.4006    0.0000 [ 0.5557; 0.7288 ] 
#>   eta3 =~ y33      0.7474      0.0374   19.9946    0.0000 [ 0.6908; 0.8251 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0249   15.8714    0.0000 [ 0.3551; 0.4287 ] 
#>   eta1 <~ y12      0.3873      0.0219   17.7180    0.0000 [ 0.3338; 0.4186 ] 
#>   eta1 <~ y13      0.4542      0.0194   23.4203    0.0000 [ 0.4246; 0.4935 ] 
#>   eta2 <~ y21      0.3058      0.0279   10.9721    0.0000 [ 0.2483; 0.3538 ] 
#>   eta2 <~ y22      0.4473      0.0231   19.4052    0.0000 [ 0.4082; 0.4930 ] 
#>   eta2 <~ y23      0.4735      0.0230   20.6211    0.0000 [ 0.4429; 0.5481 ] 
#>   eta3 <~ y31      0.4400      0.0201   21.8701    0.0000 [ 0.4022; 0.4759 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5621    0.0000 [ 0.3111; 0.3800 ] 
#>   eta3 <~ y33      0.3999      0.0204   19.5976    0.0000 [ 0.3681; 0.4459 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0391   17.1707    0.0000 [ 0.6072; 0.7343 ] 
#>   eta3 ~ eta1       0.6634      0.0402   16.5000    0.0000 [ 0.5965; 0.7344 ] 
#>   eta3 ~ eta2       0.3052      0.0862    3.5399    0.0004 [ 0.1676; 0.4428 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0598    3.4260    0.0006 [ 0.1151; 0.3141 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04026464 16.467797  6.250569e-61
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04764519 13.627355  2.753827e-42
#> 3 eta1 =~ y13  Common factor 0.7613458 0.02981269 25.537644 7.532018e-144
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05783947  8.929106  4.294638e-19
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03986976 18.946382  4.730091e-80
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03902341 20.491898  2.542819e-93
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03183062 25.832908 3.786752e-147
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04569722 14.400634  5.127138e-47
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03738122 19.994641  6.131859e-89
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5936793          0.7277565
#> 2          0.5405842          0.7241071
#> 3          0.7099704          0.8075209
#> 4          0.4125629          0.5942152
#> 5          0.6562321          0.8016144
#> 6          0.7405851          0.8733752
#> 7          0.7622062          0.8817861
#> 8          0.5557292          0.7287875
#> 9          0.6907735          0.8250755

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
#>  Random seed                        = 1269261117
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
#>   eta2 ~ eta1      0.6713      0.0391   17.1707    0.0000 [ 0.5630; 0.7651 ] 
#>   eta3 ~ eta1      0.4585      0.0874    5.2483    0.0000 [ 0.2349; 0.6867 ] 
#>   eta3 ~ eta2      0.3052      0.0862    3.5399    0.0004 [ 0.0770; 0.5228 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0403   16.4678    0.0000 [ 0.5569; 0.7651 ] 
#>   eta1 =~ y12      0.6493      0.0476   13.6274    0.0000 [ 0.5332; 0.7796 ] 
#>   eta1 =~ y13      0.7613      0.0298   25.5376    0.0000 [ 0.6829; 0.8371 ] 
#>   eta2 =~ y21      0.5165      0.0578    8.9291    0.0000 [ 0.3693; 0.6684 ] 
#>   eta2 =~ y22      0.7554      0.0399   18.9464    0.0000 [ 0.6649; 0.8711 ] 
#>   eta2 =~ y23      0.7997      0.0390   20.4919    0.0000 [ 0.6982; 0.9000 ] 
#>   eta3 =~ y31      0.8223      0.0318   25.8329    0.0000 [ 0.7358; 0.9004 ] 
#>   eta3 =~ y32      0.6581      0.0457   14.4006    0.0000 [ 0.5440; 0.7803 ] 
#>   eta3 =~ y33      0.7474      0.0374   19.9946    0.0000 [ 0.6401; 0.8335 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0249   15.8714    0.0000 [ 0.3290; 0.4579 ] 
#>   eta1 <~ y12      0.3873      0.0219   17.7180    0.0000 [ 0.3347; 0.4477 ] 
#>   eta1 <~ y13      0.4542      0.0194   23.4203    0.0000 [ 0.4022; 0.5025 ] 
#>   eta2 <~ y21      0.3058      0.0279   10.9721    0.0000 [ 0.2328; 0.3769 ] 
#>   eta2 <~ y22      0.4473      0.0231   19.4052    0.0000 [ 0.3908; 0.5100 ] 
#>   eta2 <~ y23      0.4735      0.0230   20.6211    0.0000 [ 0.4091; 0.5278 ] 
#>   eta3 <~ y31      0.4400      0.0201   21.8701    0.0000 [ 0.3891; 0.4932 ] 
#>   eta3 <~ y32      0.3521      0.0190   18.5621    0.0000 [ 0.3084; 0.4065 ] 
#>   eta3 <~ y33      0.3999      0.0204   19.5976    0.0000 [ 0.3447; 0.4502 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0391   17.1707    0.0000 [ 0.5630; 0.7651 ] 
#>   eta3 ~ eta1       0.6634      0.0402   16.5000    0.0000 [ 0.5565; 0.7644 ] 
#>   eta3 ~ eta2       0.3052      0.0862    3.5399    0.0004 [ 0.0770; 0.5228 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0598    3.4260    0.0006 [ 0.0450; 0.3542 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03909765 17.170686 4.401878e-66
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08736237  5.248333 1.534820e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08620217  3.539947 4.002074e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.56295291          0.7651439          0.5872321          0.7408647
#> 2         0.23488907          0.6866779          0.2891401          0.6324269
#> 3         0.07696783          0.5227568          0.1304984          0.4692263
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.6003602          0.7478911          0.6071781          0.7342500
#> 2          0.2957634          0.6905108          0.2978406          0.6060691
#> 3          0.0621313          0.4850034          0.1675782          0.4428116
```
