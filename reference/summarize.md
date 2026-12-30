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
#>  Random seed                        = -1302674693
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
#>   eta2 ~ eta1      0.6713      0.0440   15.2597    0.0000 [ 0.5893; 0.7469 ] 
#>   eta3 ~ eta1      0.4585      0.0924    4.9625    0.0000 [ 0.2872; 0.6370 ] 
#>   eta3 ~ eta2      0.3052      0.0969    3.1500    0.0016 [ 0.1377; 0.4829 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0432   15.3391    0.0000 [ 0.5940; 0.7548 ] 
#>   eta1 =~ y12      0.6493      0.0404   16.0813    0.0000 [ 0.5600; 0.7084 ] 
#>   eta1 =~ y13      0.7613      0.0318   23.9364    0.0000 [ 0.7142; 0.8075 ] 
#>   eta2 =~ y21      0.5165      0.0566    9.1191    0.0000 [ 0.4110; 0.6171 ] 
#>   eta2 =~ y22      0.7554      0.0380   19.8955    0.0000 [ 0.6902; 0.8272 ] 
#>   eta2 =~ y23      0.7997      0.0352   22.6894    0.0000 [ 0.7304; 0.8628 ] 
#>   eta3 =~ y31      0.8223      0.0369   22.2576    0.0000 [ 0.7620; 0.8864 ] 
#>   eta3 =~ y32      0.6581      0.0443   14.8709    0.0000 [ 0.5661; 0.7277 ] 
#>   eta3 =~ y33      0.7474      0.0393   19.0129    0.0000 [ 0.6717; 0.8238 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0218   18.1141    0.0000 [ 0.3609; 0.4433 ] 
#>   eta1 <~ y12      0.3873      0.0217   17.8355    0.0000 [ 0.3453; 0.4133 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.6436    0.0000 [ 0.4231; 0.4888 ] 
#>   eta2 <~ y21      0.3058      0.0275   11.1065    0.0000 [ 0.2512; 0.3455 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.6813    0.0000 [ 0.4000; 0.4874 ] 
#>   eta2 <~ y23      0.4735      0.0235   20.1509    0.0000 [ 0.4359; 0.5149 ] 
#>   eta3 <~ y31      0.4400      0.0212   20.7238    0.0000 [ 0.3986; 0.4738 ] 
#>   eta3 <~ y32      0.3521      0.0217   16.2034    0.0000 [ 0.3086; 0.3805 ] 
#>   eta3 <~ y33      0.3999      0.0184   21.7931    0.0000 [ 0.3743; 0.4371 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0440   15.2597    0.0000 [ 0.5893; 0.7469 ] 
#>   eta3 ~ eta1       0.6634      0.0432   15.3636    0.0000 [ 0.5859; 0.7265 ] 
#>   eta3 ~ eta2       0.3052      0.0969    3.1500    0.0016 [ 0.1377; 0.4829 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0654    3.1340    0.0017 [ 0.0912; 0.3162 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04322734 15.339131  4.187632e-53
#> 2 eta1 =~ y12  Common factor 0.6492779 0.04037479 16.081270  3.452308e-58
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03180706 23.936377 1.281095e-126
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05663443  9.119096  7.575331e-20
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03796775 19.895505  4.450978e-88
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03524392 22.689411 5.699606e-114
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03694372 22.257570 9.527384e-110
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04425215 14.870891  5.093060e-50
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03931140 19.012913  1.333394e-80
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5939581          0.7547873
#> 2          0.5600208          0.7084038
#> 3          0.7141809          0.8074983
#> 4          0.4109865          0.6171329
#> 5          0.6902481          0.8271683
#> 6          0.7303942          0.8627808
#> 7          0.7619764          0.8864033
#> 8          0.5661346          0.7276630
#> 9          0.6716590          0.8237535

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
#>  Random seed                        = -1302674693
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
#>   eta2 ~ eta1      0.6713      0.0440   15.2597    0.0000 [ 0.5510; 0.7785 ] 
#>   eta3 ~ eta1      0.4585      0.0924    4.9625    0.0000 [ 0.2351; 0.7130 ] 
#>   eta3 ~ eta2      0.3052      0.0969    3.1500    0.0016 [ 0.0436; 0.5446 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0432   15.3391    0.0000 [ 0.5507; 0.7743 ] 
#>   eta1 =~ y12      0.6493      0.0404   16.0813    0.0000 [ 0.5464; 0.7552 ] 
#>   eta1 =~ y13      0.7613      0.0318   23.9364    0.0000 [ 0.6831; 0.8476 ] 
#>   eta2 =~ y21      0.5165      0.0566    9.1191    0.0000 [ 0.3709; 0.6638 ] 
#>   eta2 =~ y22      0.7554      0.0380   19.8955    0.0000 [ 0.6576; 0.8539 ] 
#>   eta2 =~ y23      0.7997      0.0352   22.6894    0.0000 [ 0.7029; 0.8852 ] 
#>   eta3 =~ y31      0.8223      0.0369   22.2576    0.0000 [ 0.7267; 0.9177 ] 
#>   eta3 =~ y32      0.6581      0.0443   14.8709    0.0000 [ 0.5529; 0.7817 ] 
#>   eta3 =~ y33      0.7474      0.0393   19.0129    0.0000 [ 0.6385; 0.8418 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0218   18.1141    0.0000 [ 0.3377; 0.4506 ] 
#>   eta1 <~ y12      0.3873      0.0217   17.8355    0.0000 [ 0.3310; 0.4433 ] 
#>   eta1 <~ y13      0.4542      0.0201   22.6436    0.0000 [ 0.4032; 0.5069 ] 
#>   eta2 <~ y21      0.3058      0.0275   11.1065    0.0000 [ 0.2370; 0.3794 ] 
#>   eta2 <~ y22      0.4473      0.0227   19.6813    0.0000 [ 0.3906; 0.5081 ] 
#>   eta2 <~ y23      0.4735      0.0235   20.1509    0.0000 [ 0.4113; 0.5329 ] 
#>   eta3 <~ y31      0.4400      0.0212   20.7238    0.0000 [ 0.3848; 0.4946 ] 
#>   eta3 <~ y32      0.3521      0.0217   16.2034    0.0000 [ 0.3008; 0.4132 ] 
#>   eta3 <~ y33      0.3999      0.0184   21.7931    0.0000 [ 0.3485; 0.4434 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0440   15.2597    0.0000 [ 0.5510; 0.7785 ] 
#>   eta3 ~ eta1       0.6634      0.0432   15.3636    0.0000 [ 0.5585; 0.7818 ] 
#>   eta3 ~ eta2       0.3052      0.0969    3.1500    0.0016 [ 0.0436; 0.5446 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0654    3.1340    0.0017 [ 0.0271; 0.3651 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04399377 15.259737 1.418186e-52
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09239481  4.962473 6.960108e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09687356  3.149994 1.632738e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55103350          0.7785445          0.5783531          0.7512248
#> 2         0.23513859          0.7129524          0.2925147          0.6555763
#> 3         0.04359497          0.5445703          0.1037523          0.4844130
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5863672          0.7511778          0.5892972          0.7468875
#> 2          0.2535927          0.6381336          0.2871507          0.6370365
#> 3          0.1259083          0.4852637          0.1376936          0.4829335
```
