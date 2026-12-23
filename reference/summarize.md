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
#>  Random seed                        = -734356042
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
#>   eta2 ~ eta1      0.6713      0.0455   14.7542    0.0000 [ 0.5934; 0.7444 ] 
#>   eta3 ~ eta1      0.4585      0.0822    5.5753    0.0000 [ 0.2786; 0.6340 ] 
#>   eta3 ~ eta2      0.3052      0.0922    3.3099    0.0009 [ 0.1350; 0.4747 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0368   18.0257    0.0000 [ 0.5982; 0.7278 ] 
#>   eta1 =~ y12      0.6493      0.0319   20.3611    0.0000 [ 0.5616; 0.6939 ] 
#>   eta1 =~ y13      0.7613      0.0320   23.7579    0.0000 [ 0.7123; 0.8097 ] 
#>   eta2 =~ y21      0.5165      0.0429   12.0416    0.0000 [ 0.4434; 0.6057 ] 
#>   eta2 =~ y22      0.7554      0.0337   22.4170    0.0000 [ 0.6992; 0.8206 ] 
#>   eta2 =~ y23      0.7997      0.0402   19.9039    0.0000 [ 0.7194; 0.8648 ] 
#>   eta3 =~ y31      0.8223      0.0319   25.8107    0.0000 [ 0.7590; 0.8718 ] 
#>   eta3 =~ y32      0.6581      0.0402   16.3537    0.0000 [ 0.5846; 0.7347 ] 
#>   eta3 =~ y33      0.7474      0.0405   18.4579    0.0000 [ 0.6728; 0.8115 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0203   19.4978    0.0000 [ 0.3590; 0.4337 ] 
#>   eta1 <~ y12      0.3873      0.0161   24.0818    0.0000 [ 0.3597; 0.4217 ] 
#>   eta1 <~ y13      0.4542      0.0192   23.6941    0.0000 [ 0.4319; 0.4931 ] 
#>   eta2 <~ y21      0.3058      0.0229   13.3681    0.0000 [ 0.2673; 0.3554 ] 
#>   eta2 <~ y22      0.4473      0.0206   21.6647    0.0000 [ 0.4188; 0.4877 ] 
#>   eta2 <~ y23      0.4735      0.0197   24.0656    0.0000 [ 0.4395; 0.5179 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.4880    0.0000 [ 0.4050; 0.4689 ] 
#>   eta3 <~ y32      0.3521      0.0168   20.9313    0.0000 [ 0.3248; 0.3860 ] 
#>   eta3 <~ y33      0.3999      0.0211   18.9738    0.0000 [ 0.3644; 0.4458 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0455   14.7542    0.0000 [ 0.5934; 0.7444 ] 
#>   eta3 ~ eta1       0.6634      0.0349   18.9973    0.0000 [ 0.6095; 0.7284 ] 
#>   eta3 ~ eta2       0.3052      0.0922    3.3099    0.0009 [ 0.1350; 0.4747 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0631    3.2458    0.0012 [ 0.0887; 0.3310 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03678463 18.02573  1.223828e-72
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03188816 20.36110  3.702010e-92
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03204601 23.75790 9.104546e-125
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04288924 12.04159  2.147655e-33
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03369714 22.41697 2.688840e-111
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04017614 19.90395  3.761270e-88
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03185799 25.81071 6.723277e-147
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04023979 16.35369  4.094350e-60
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04049336 18.45794  4.501618e-76
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5981720          0.7277998
#> 2          0.5616448          0.6938549
#> 3          0.7123005          0.8096969
#> 4          0.4434123          0.6057289
#> 5          0.6992359          0.8206236
#> 6          0.7194352          0.8647731
#> 7          0.7589999          0.8718397
#> 8          0.5845834          0.7346736
#> 9          0.6728179          0.8114545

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
#>  Random seed                        = -734356042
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
#>   eta2 ~ eta1      0.6713      0.0455   14.7542    0.0000 [ 0.5492; 0.7845 ] 
#>   eta3 ~ eta1      0.4585      0.0822    5.5753    0.0000 [ 0.2324; 0.6577 ] 
#>   eta3 ~ eta2      0.3052      0.0922    3.3099    0.0009 [ 0.0845; 0.5613 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0368   18.0257    0.0000 [ 0.5740; 0.7642 ] 
#>   eta1 =~ y12      0.6493      0.0319   20.3611    0.0000 [ 0.5712; 0.7361 ] 
#>   eta1 =~ y13      0.7613      0.0320   23.7579    0.0000 [ 0.6796; 0.8453 ] 
#>   eta2 =~ y21      0.5165      0.0429   12.0416    0.0000 [ 0.4088; 0.6306 ] 
#>   eta2 =~ y22      0.7554      0.0337   22.4170    0.0000 [ 0.6645; 0.8387 ] 
#>   eta2 =~ y23      0.7997      0.0402   19.9039    0.0000 [ 0.6910; 0.8987 ] 
#>   eta3 =~ y31      0.8223      0.0319   25.8107    0.0000 [ 0.7389; 0.9036 ] 
#>   eta3 =~ y32      0.6581      0.0402   16.3537    0.0000 [ 0.5501; 0.7582 ] 
#>   eta3 =~ y33      0.7474      0.0405   18.4579    0.0000 [ 0.6425; 0.8519 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0203   19.4978    0.0000 [ 0.3436; 0.4486 ] 
#>   eta1 <~ y12      0.3873      0.0161   24.0818    0.0000 [ 0.3454; 0.4286 ] 
#>   eta1 <~ y13      0.4542      0.0192   23.6941    0.0000 [ 0.4017; 0.5008 ] 
#>   eta2 <~ y21      0.3058      0.0229   13.3681    0.0000 [ 0.2503; 0.3686 ] 
#>   eta2 <~ y22      0.4473      0.0206   21.6647    0.0000 [ 0.3938; 0.5006 ] 
#>   eta2 <~ y23      0.4735      0.0197   24.0656    0.0000 [ 0.4222; 0.5240 ] 
#>   eta3 <~ y31      0.4400      0.0187   23.4880    0.0000 [ 0.3926; 0.4894 ] 
#>   eta3 <~ y32      0.3521      0.0168   20.9313    0.0000 [ 0.3081; 0.3951 ] 
#>   eta3 <~ y33      0.3999      0.0211   18.9738    0.0000 [ 0.3468; 0.4558 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0455   14.7542    0.0000 [ 0.5492; 0.7845 ] 
#>   eta3 ~ eta1       0.6634      0.0349   18.9973    0.0000 [ 0.5708; 0.7514 ] 
#>   eta3 ~ eta2       0.3052      0.0922    3.3099    0.0009 [ 0.0845; 0.5613 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0631    3.2458    0.0012 [ 0.0528; 0.3792 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04550102 14.754249 2.888914e-49
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08223894  5.575300 2.471035e-08
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09219474  3.309854 9.334463e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54923839          0.7845440          0.5774940          0.7562884
#> 2         0.23237022          0.6576636          0.2834396          0.6065942
#> 3         0.08448478          0.5612639          0.1417366          0.5040120
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5749370          0.7465189          0.5933765          0.7443976
#> 2          0.2553546          0.6389562          0.2785950          0.6339519
#> 3          0.1059844          0.5052537          0.1349745          0.4747004
```
