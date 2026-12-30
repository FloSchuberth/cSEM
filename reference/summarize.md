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
#>  Random seed                        = 1495571859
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
#>   eta2 ~ eta1      0.6713      0.0398   16.8707    0.0000 [ 0.5824; 0.7216 ] 
#>   eta3 ~ eta1      0.4585      0.0787    5.8253    0.0000 [ 0.3024; 0.5804 ] 
#>   eta3 ~ eta2      0.3052      0.0787    3.8754    0.0001 [ 0.1872; 0.4888 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0421   15.7658    0.0000 [ 0.5791; 0.7248 ] 
#>   eta1 =~ y12      0.6493      0.0383   16.9404    0.0000 [ 0.5903; 0.7293 ] 
#>   eta1 =~ y13      0.7613      0.0379   20.0631    0.0000 [ 0.6950; 0.8231 ] 
#>   eta2 =~ y21      0.5165      0.0541    9.5414    0.0000 [ 0.3971; 0.6037 ] 
#>   eta2 =~ y22      0.7554      0.0303   24.9691    0.0000 [ 0.7039; 0.8036 ] 
#>   eta2 =~ y23      0.7997      0.0427   18.7193    0.0000 [ 0.7258; 0.8829 ] 
#>   eta3 =~ y31      0.8223      0.0334   24.6081    0.0000 [ 0.7563; 0.8684 ] 
#>   eta3 =~ y32      0.6581      0.0433   15.1942    0.0000 [ 0.5736; 0.7220 ] 
#>   eta3 =~ y33      0.7474      0.0477   15.6540    0.0000 [ 0.6602; 0.8370 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0208   18.9793    0.0000 [ 0.3499; 0.4159 ] 
#>   eta1 <~ y12      0.3873      0.0232   16.7090    0.0000 [ 0.3559; 0.4390 ] 
#>   eta1 <~ y13      0.4542      0.0207   21.8951    0.0000 [ 0.4246; 0.4856 ] 
#>   eta2 <~ y21      0.3058      0.0274   11.1602    0.0000 [ 0.2429; 0.3427 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4891    0.0000 [ 0.4107; 0.4904 ] 
#>   eta2 <~ y23      0.4735      0.0190   24.9154    0.0000 [ 0.4454; 0.5189 ] 
#>   eta3 <~ y31      0.4400      0.0169   26.0045    0.0000 [ 0.4098; 0.4782 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.0763    0.0000 [ 0.3131; 0.3866 ] 
#>   eta3 <~ y33      0.3999      0.0242   16.5411    0.0000 [ 0.3551; 0.4487 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0398   16.8707    0.0000 [ 0.5824; 0.7216 ] 
#>   eta3 ~ eta1       0.6634      0.0379   17.5240    0.0000 [ 0.5766; 0.7097 ] 
#>   eta3 ~ eta2       0.3052      0.0787    3.8754    0.0001 [ 0.1872; 0.4888 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0488    4.1969    0.0000 [ 0.1152; 0.3000 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04205761 15.765752  5.353168e-56
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03832708 16.940448  2.263949e-64
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03794750 20.063136  1.549928e-89
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05412788  9.541383  1.409397e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03025287 24.969124 1.323848e-137
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04271868 18.719300  3.446485e-78
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03341484 24.608146 1.033438e-133
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04331066 15.194154  3.866201e-52
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04774662 15.653969  3.121306e-55
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5790926          0.7247638
#> 2          0.5903295          0.7293398
#> 3          0.6950332          0.8231187
#> 4          0.3971272          0.6036756
#> 5          0.7039461          0.8035890
#> 6          0.7258497          0.8829376
#> 7          0.7562553          0.8683724
#> 8          0.5735701          0.7220452
#> 9          0.6602348          0.8370078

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
#>  Random seed                        = 1495571859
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
#>   eta2 ~ eta1      0.6713      0.0398   16.8707    0.0000 [ 0.5845; 0.7903 ] 
#>   eta3 ~ eta1      0.4585      0.0787    5.8253    0.0000 [ 0.2667; 0.6737 ] 
#>   eta3 ~ eta2      0.3052      0.0787    3.8754    0.0001 [ 0.0845; 0.4917 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0421   15.7658    0.0000 [ 0.5625; 0.7800 ] 
#>   eta1 =~ y12      0.6493      0.0383   16.9404    0.0000 [ 0.5413; 0.7396 ] 
#>   eta1 =~ y13      0.7613      0.0379   20.0631    0.0000 [ 0.6587; 0.8549 ] 
#>   eta2 =~ y21      0.5165      0.0541    9.5414    0.0000 [ 0.3873; 0.6672 ] 
#>   eta2 =~ y22      0.7554      0.0303   24.9691    0.0000 [ 0.6726; 0.8291 ] 
#>   eta2 =~ y23      0.7997      0.0427   18.7193    0.0000 [ 0.6884; 0.9093 ] 
#>   eta3 =~ y31      0.8223      0.0334   24.6081    0.0000 [ 0.7333; 0.9061 ] 
#>   eta3 =~ y32      0.6581      0.0433   15.1942    0.0000 [ 0.5480; 0.7719 ] 
#>   eta3 =~ y33      0.7474      0.0477   15.6540    0.0000 [ 0.6265; 0.8734 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0208   18.9793    0.0000 [ 0.3484; 0.4562 ] 
#>   eta1 <~ y12      0.3873      0.0232   16.7090    0.0000 [ 0.3237; 0.4436 ] 
#>   eta1 <~ y13      0.4542      0.0207   21.8951    0.0000 [ 0.3998; 0.5071 ] 
#>   eta2 <~ y21      0.3058      0.0274   11.1602    0.0000 [ 0.2412; 0.3829 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4891    0.0000 [ 0.3841; 0.5028 ] 
#>   eta2 <~ y23      0.4735      0.0190   24.9154    0.0000 [ 0.4232; 0.5215 ] 
#>   eta3 <~ y31      0.4400      0.0169   26.0045    0.0000 [ 0.3945; 0.4820 ] 
#>   eta3 <~ y32      0.3521      0.0206   17.0763    0.0000 [ 0.2997; 0.4063 ] 
#>   eta3 <~ y33      0.3999      0.0242   16.5411    0.0000 [ 0.3385; 0.4636 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0398   16.8707    0.0000 [ 0.5845; 0.7903 ] 
#>   eta3 ~ eta1       0.6634      0.0379   17.5240    0.0000 [ 0.5718; 0.7675 ] 
#>   eta3 ~ eta2       0.3052      0.0787    3.8754    0.0001 [ 0.0845; 0.4917 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0488    4.1969    0.0000 [ 0.0732; 0.3256 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03979288 16.870694 7.392272e-64
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07871001  5.825266 5.702169e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07874119  3.875368 1.064635e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.58454011          0.7903264          0.6092510          0.7656155
#> 2         0.26668507          0.6737288          0.3155631          0.6248508
#> 3         0.08451674          0.4917217          0.1334141          0.4428244
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5751742          0.7220830          0.5824334          0.7215927
#> 2          0.2803922          0.5809492          0.3023977          0.5803801
#> 3          0.1730022          0.4903241          0.1871585          0.4887558
```
