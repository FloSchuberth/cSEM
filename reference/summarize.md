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
#>  Random seed                        = -961025707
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
#>   eta2 ~ eta1      0.6713      0.0388   17.3144    0.0000 [ 0.6025; 0.7364 ] 
#>   eta3 ~ eta1      0.4585      0.1035    4.4314    0.0000 [ 0.3101; 0.6718 ] 
#>   eta3 ~ eta2      0.3052      0.1094    2.7890    0.0053 [ 0.0765; 0.4484 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0330   20.0672    0.0000 [ 0.6038; 0.7157 ] 
#>   eta1 =~ y12      0.6493      0.0395   16.4524    0.0000 [ 0.5826; 0.7112 ] 
#>   eta1 =~ y13      0.7613      0.0330   23.0432    0.0000 [ 0.7000; 0.8113 ] 
#>   eta2 =~ y21      0.5165      0.0496   10.4027    0.0000 [ 0.4111; 0.5865 ] 
#>   eta2 =~ y22      0.7554      0.0338   22.3324    0.0000 [ 0.6874; 0.8068 ] 
#>   eta2 =~ y23      0.7997      0.0375   21.2993    0.0000 [ 0.7399; 0.8694 ] 
#>   eta3 =~ y31      0.8223      0.0312   26.3325    0.0000 [ 0.7696; 0.8966 ] 
#>   eta3 =~ y32      0.6581      0.0410   16.0518    0.0000 [ 0.5933; 0.7185 ] 
#>   eta3 =~ y33      0.7474      0.0344   21.7535    0.0000 [ 0.6927; 0.8102 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0198   19.9858    0.0000 [ 0.3552; 0.4292 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.4877    0.0000 [ 0.3522; 0.4210 ] 
#>   eta1 <~ y13      0.4542      0.0180   25.2977    0.0000 [ 0.4302; 0.4890 ] 
#>   eta2 <~ y21      0.3058      0.0254   12.0414    0.0000 [ 0.2680; 0.3459 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4396    0.0000 [ 0.4047; 0.4810 ] 
#>   eta2 <~ y23      0.4735      0.0185   25.6006    0.0000 [ 0.4472; 0.5109 ] 
#>   eta3 <~ y31      0.4400      0.0182   24.1093    0.0000 [ 0.4130; 0.4793 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.9456    0.0000 [ 0.3136; 0.3773 ] 
#>   eta3 <~ y33      0.3999      0.0159   25.2040    0.0000 [ 0.3713; 0.4257 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0388   17.3144    0.0000 [ 0.6025; 0.7364 ] 
#>   eta3 ~ eta1       0.6634      0.0389   17.0336    0.0000 [ 0.6010; 0.7327 ] 
#>   eta3 ~ eta2       0.3052      0.1094    2.7890    0.0053 [ 0.0765; 0.4484 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0747    2.7419    0.0061 [ 0.0543; 0.3041 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03304242 20.06723  1.427374e-89
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03946395 16.45243  8.056830e-61
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03303994 23.04319 1.721191e-117
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04964615 10.40272  2.409649e-25
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03382479 22.33237 1.791679e-110
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03754421 21.29926 1.153354e-100
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03122675 26.33246 8.151348e-153
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04099667 16.05176  5.556315e-58
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03435879 21.75351 6.399472e-105
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6038059          0.7156894
#> 2          0.5825519          0.7111673
#> 3          0.7000379          0.8113386
#> 4          0.4111247          0.5864862
#> 5          0.6874452          0.8067997
#> 6          0.7399419          0.8693534
#> 7          0.7695994          0.8966080
#> 8          0.5932509          0.7185020
#> 9          0.6926840          0.8101759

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
#>  Random seed                        = -961025707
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
#>   eta2 ~ eta1      0.6713      0.0388   17.3144    0.0000 [ 0.5587; 0.7592 ] 
#>   eta3 ~ eta1      0.4585      0.1035    4.4314    0.0000 [ 0.1726; 0.7076 ] 
#>   eta3 ~ eta2      0.3052      0.1094    2.7890    0.0053 [ 0.0355; 0.6013 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0330   20.0672    0.0000 [ 0.5768; 0.7477 ] 
#>   eta1 =~ y12      0.6493      0.0395   16.4524    0.0000 [ 0.5446; 0.7487 ] 
#>   eta1 =~ y13      0.7613      0.0330   23.0432    0.0000 [ 0.6786; 0.8495 ] 
#>   eta2 =~ y21      0.5165      0.0496   10.4027    0.0000 [ 0.3853; 0.6421 ] 
#>   eta2 =~ y22      0.7554      0.0338   22.3324    0.0000 [ 0.6768; 0.8517 ] 
#>   eta2 =~ y23      0.7997      0.0375   21.2993    0.0000 [ 0.6971; 0.8913 ] 
#>   eta3 =~ y31      0.8223      0.0312   26.3325    0.0000 [ 0.7384; 0.8999 ] 
#>   eta3 =~ y32      0.6581      0.0410   16.0518    0.0000 [ 0.5534; 0.7654 ] 
#>   eta3 =~ y33      0.7474      0.0344   21.7535    0.0000 [ 0.6592; 0.8369 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0198   19.9858    0.0000 [ 0.3441; 0.4464 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.4877    0.0000 [ 0.3397; 0.4329 ] 
#>   eta1 <~ y13      0.4542      0.0180   25.2977    0.0000 [ 0.4097; 0.5025 ] 
#>   eta2 <~ y21      0.3058      0.0254   12.0414    0.0000 [ 0.2388; 0.3702 ] 
#>   eta2 <~ y22      0.4473      0.0230   19.4396    0.0000 [ 0.3928; 0.5118 ] 
#>   eta2 <~ y23      0.4735      0.0185   25.6006    0.0000 [ 0.4225; 0.5182 ] 
#>   eta3 <~ y31      0.4400      0.0182   24.1093    0.0000 [ 0.3915; 0.4859 ] 
#>   eta3 <~ y32      0.3521      0.0186   18.9456    0.0000 [ 0.3054; 0.4015 ] 
#>   eta3 <~ y33      0.3999      0.0159   25.2040    0.0000 [ 0.3598; 0.4418 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0388   17.3144    0.0000 [ 0.5587; 0.7592 ] 
#>   eta3 ~ eta1       0.6634      0.0389   17.0336    0.0000 [ 0.5504; 0.7518 ] 
#>   eta3 ~ eta2       0.3052      0.1094    2.7890    0.0053 [ 0.0355; 0.6013 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0747    2.7419    0.0061 [ 0.0179; 0.4042 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.03877314 17.314394 3.663608e-67
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.10346730  4.431417 9.361571e-06
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.10941272  2.788991 5.287249e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55869344          0.7592062          0.5827711          0.7351286
#> 2         0.17255245          0.7076269          0.2368044          0.6433749
#> 3         0.03545064          0.6012714          0.1033947          0.5333274
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.58417056          0.7505065         0.60252864          0.7364271
#> 2         0.28947952          0.6866271         0.31011923          0.6718136
#> 3         0.05038947          0.4908112         0.07649047          0.4483857
```
