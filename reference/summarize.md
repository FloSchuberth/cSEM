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
#>  Random seed                        = -1685452341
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
#>   eta2 ~ eta1      0.6713      0.0486   13.8061    0.0000 [ 0.5779; 0.7743 ] 
#>   eta3 ~ eta1      0.4585      0.0719    6.3807    0.0000 [ 0.3412; 0.6357 ] 
#>   eta3 ~ eta2      0.3052      0.0830    3.6778    0.0002 [ 0.1323; 0.4176 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0449   14.7693    0.0000 [ 0.5554; 0.7318 ] 
#>   eta1 =~ y12      0.6493      0.0374   17.3499    0.0000 [ 0.5748; 0.7182 ] 
#>   eta1 =~ y13      0.7613      0.0351   21.6681    0.0000 [ 0.6995; 0.8278 ] 
#>   eta2 =~ y21      0.5165      0.0456   11.3199    0.0000 [ 0.4269; 0.5922 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0394    0.0000 [ 0.6850; 0.8170 ] 
#>   eta2 =~ y23      0.7997      0.0322   24.8603    0.0000 [ 0.7469; 0.8575 ] 
#>   eta3 =~ y31      0.8223      0.0367   22.4338    0.0000 [ 0.7608; 0.9024 ] 
#>   eta3 =~ y32      0.6581      0.0403   16.3327    0.0000 [ 0.5846; 0.7189 ] 
#>   eta3 =~ y33      0.7474      0.0367   20.3612    0.0000 [ 0.6732; 0.7989 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0210   18.8468    0.0000 [ 0.3480; 0.4202 ] 
#>   eta1 <~ y12      0.3873      0.0221   17.5309    0.0000 [ 0.3601; 0.4365 ] 
#>   eta1 <~ y13      0.4542      0.0209   21.7234    0.0000 [ 0.4287; 0.4935 ] 
#>   eta2 <~ y21      0.3058      0.0240   12.7451    0.0000 [ 0.2667; 0.3480 ] 
#>   eta2 <~ y22      0.4473      0.0229   19.5039    0.0000 [ 0.4035; 0.4800 ] 
#>   eta2 <~ y23      0.4735      0.0187   25.2722    0.0000 [ 0.4452; 0.5135 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.3603    0.0000 [ 0.4152; 0.4731 ] 
#>   eta3 <~ y32      0.3521      0.0203   17.3724    0.0000 [ 0.3176; 0.3866 ] 
#>   eta3 <~ y33      0.3999      0.0199   20.0872    0.0000 [ 0.3664; 0.4393 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0486   13.8061    0.0000 [ 0.5779; 0.7743 ] 
#>   eta3 ~ eta1       0.6634      0.0366   18.1108    0.0000 [ 0.5896; 0.7148 ] 
#>   eta3 ~ eta2       0.3052      0.0830    3.6778    0.0002 [ 0.1323; 0.4176 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0553    3.7035    0.0002 [ 0.0943; 0.2952 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04489513 14.76931  2.310827e-49
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03742260 17.34989  1.976291e-67
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03513673 21.66809 4.104410e-104
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04562366 11.31989  1.046017e-29
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03769517 20.03937  2.498889e-89
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03216625 24.86033 1.999498e-136
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03665357 22.43376 1.843726e-111
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04029147 16.33271  5.775861e-60
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03670830 20.36118  3.695995e-92
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5553992          0.7317994
#> 2          0.5747809          0.7181838
#> 3          0.6994606          0.8277787
#> 4          0.4269181          0.5922314
#> 5          0.6850436          0.8170097
#> 6          0.7469130          0.8575017
#> 7          0.7608198          0.9024266
#> 8          0.5845753          0.7188558
#> 9          0.6732264          0.7989497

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
#>  Random seed                        = -1685452341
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
#>   eta2 ~ eta1      0.6713      0.0486   13.8061    0.0000 [ 0.5416; 0.7931 ] 
#>   eta3 ~ eta1      0.4585      0.0719    6.3807    0.0000 [ 0.2769; 0.6485 ] 
#>   eta3 ~ eta2      0.3052      0.0830    3.6778    0.0002 [ 0.0900; 0.5191 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0449   14.7693    0.0000 [ 0.5583; 0.7905 ] 
#>   eta1 =~ y12      0.6493      0.0374   17.3499    0.0000 [ 0.5531; 0.7467 ] 
#>   eta1 =~ y13      0.7613      0.0351   21.6681    0.0000 [ 0.6676; 0.8493 ] 
#>   eta2 =~ y21      0.5165      0.0456   11.3199    0.0000 [ 0.3966; 0.6325 ] 
#>   eta2 =~ y22      0.7554      0.0377   20.0394    0.0000 [ 0.6568; 0.8518 ] 
#>   eta2 =~ y23      0.7997      0.0322   24.8603    0.0000 [ 0.7117; 0.8780 ] 
#>   eta3 =~ y31      0.8223      0.0367   22.4338    0.0000 [ 0.7195; 0.9090 ] 
#>   eta3 =~ y32      0.6581      0.0403   16.3327    0.0000 [ 0.5552; 0.7636 ] 
#>   eta3 =~ y33      0.7474      0.0367   20.3612    0.0000 [ 0.6548; 0.8446 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0210   18.8468    0.0000 [ 0.3461; 0.4546 ] 
#>   eta1 <~ y12      0.3873      0.0221   17.5309    0.0000 [ 0.3283; 0.4425 ] 
#>   eta1 <~ y13      0.4542      0.0209   21.7234    0.0000 [ 0.3956; 0.5037 ] 
#>   eta2 <~ y21      0.3058      0.0240   12.7451    0.0000 [ 0.2448; 0.3689 ] 
#>   eta2 <~ y22      0.4473      0.0229   19.5039    0.0000 [ 0.3901; 0.5087 ] 
#>   eta2 <~ y23      0.4735      0.0187   25.2722    0.0000 [ 0.4252; 0.5221 ] 
#>   eta3 <~ y31      0.4400      0.0173   25.3603    0.0000 [ 0.3925; 0.4822 ] 
#>   eta3 <~ y32      0.3521      0.0203   17.3724    0.0000 [ 0.3017; 0.4066 ] 
#>   eta3 <~ y33      0.3999      0.0199   20.0872    0.0000 [ 0.3511; 0.4541 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0486   13.8061    0.0000 [ 0.5416; 0.7931 ] 
#>   eta3 ~ eta1       0.6634      0.0366   18.1108    0.0000 [ 0.5724; 0.7619 ] 
#>   eta3 ~ eta2       0.3052      0.0830    3.6778    0.0002 [ 0.0900; 0.5191 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0553    3.7035    0.0002 [ 0.0614; 0.3475 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04862577 13.806125 2.340894e-43
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07185866  6.380676 1.763085e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08297068  3.677819 2.352368e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54163568          0.7931007          0.5718317          0.7629047
#> 2         0.27689801          0.6485104          0.3215214          0.6038870
#> 3         0.09004042          0.5191179          0.1415642          0.4675941
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.56948571          0.7914046          0.5779457          0.7742814
#> 2         0.33389834          0.6424679          0.3411653          0.6357274
#> 3         0.07578741          0.4268777          0.1322764          0.4176481
```
