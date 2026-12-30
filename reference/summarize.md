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
#>  Random seed                        = 832282421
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
#>   eta2 ~ eta1      0.6713      0.0431   15.5792    0.0000 [ 0.5908; 0.7415 ] 
#>   eta3 ~ eta1      0.4585      0.0765    5.9949    0.0000 [ 0.3243; 0.6257 ] 
#>   eta3 ~ eta2      0.3052      0.0874    3.4901    0.0005 [ 0.1313; 0.4389 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0326   20.3105    0.0000 [ 0.6108; 0.7288 ] 
#>   eta1 =~ y12      0.6493      0.0510   12.7346    0.0000 [ 0.5709; 0.7389 ] 
#>   eta1 =~ y13      0.7613      0.0309   24.6338    0.0000 [ 0.7085; 0.8142 ] 
#>   eta2 =~ y21      0.5165      0.0446   11.5896    0.0000 [ 0.4477; 0.6043 ] 
#>   eta2 =~ y22      0.7554      0.0364   20.7397    0.0000 [ 0.6834; 0.8163 ] 
#>   eta2 =~ y23      0.7997      0.0379   21.1155    0.0000 [ 0.7239; 0.8417 ] 
#>   eta3 =~ y31      0.8223      0.0336   24.5043    0.0000 [ 0.7432; 0.8756 ] 
#>   eta3 =~ y32      0.6581      0.0341   19.2917    0.0000 [ 0.5730; 0.7126 ] 
#>   eta3 =~ y33      0.7474      0.0340   21.9528    0.0000 [ 0.6934; 0.8234 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0239   16.5180    0.0000 [ 0.3575; 0.4371 ] 
#>   eta1 <~ y12      0.3873      0.0212   18.2657    0.0000 [ 0.3529; 0.4235 ] 
#>   eta1 <~ y13      0.4542      0.0181   25.1134    0.0000 [ 0.4216; 0.4859 ] 
#>   eta2 <~ y21      0.3058      0.0228   13.4067    0.0000 [ 0.2705; 0.3496 ] 
#>   eta2 <~ y22      0.4473      0.0240   18.6367    0.0000 [ 0.4004; 0.4886 ] 
#>   eta2 <~ y23      0.4735      0.0177   26.8096    0.0000 [ 0.4382; 0.5064 ] 
#>   eta3 <~ y31      0.4400      0.0175   25.1985    0.0000 [ 0.4049; 0.4703 ] 
#>   eta3 <~ y32      0.3521      0.0149   23.6557    0.0000 [ 0.3173; 0.3757 ] 
#>   eta3 <~ y33      0.3999      0.0161   24.8075    0.0000 [ 0.3745; 0.4249 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0431   15.5792    0.0000 [ 0.5908; 0.7415 ] 
#>   eta3 ~ eta1       0.6634      0.0323   20.5500    0.0000 [ 0.5953; 0.7310 ] 
#>   eta3 ~ eta2       0.3052      0.0874    3.4901    0.0005 [ 0.1313; 0.4389 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0552    3.7142    0.0002 [ 0.0837; 0.2953 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03264661 20.31052  1.037903e-91
#> 2 eta1 =~ y12  Common factor 0.6492779 0.05098539 12.73459  3.798449e-37
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03090652 24.63382 5.486419e-134
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04456196 11.58959  4.653584e-31
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03642222 20.73975  1.517222e-95
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03787085 21.11555  5.724348e-99
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03355640 24.50434 1.327980e-132
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03411149 19.29171  6.305701e-83
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03404694 21.95276 8.150492e-107
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6108394          0.7287877
#> 2          0.5708607          0.7389135
#> 3          0.7084715          0.8141601
#> 4          0.4477297          0.6043079
#> 5          0.6834394          0.8162978
#> 6          0.7239254          0.8417276
#> 7          0.7432064          0.8755866
#> 8          0.5729958          0.7125939
#> 9          0.6933802          0.8233824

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
#>  Random seed                        = 832282421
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
#>   eta2 ~ eta1      0.6713      0.0431   15.5792    0.0000 [ 0.5673; 0.7901 ] 
#>   eta3 ~ eta1      0.4585      0.0765    5.9949    0.0000 [ 0.2390; 0.6346 ] 
#>   eta3 ~ eta2      0.3052      0.0874    3.4901    0.0005 [ 0.0878; 0.5400 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0326   20.3105    0.0000 [ 0.5773; 0.7461 ] 
#>   eta1 =~ y12      0.6493      0.0510   12.7346    0.0000 [ 0.5075; 0.7712 ] 
#>   eta1 =~ y13      0.7613      0.0309   24.6338    0.0000 [ 0.6859; 0.8457 ] 
#>   eta2 =~ y21      0.5165      0.0446   11.5896    0.0000 [ 0.3975; 0.6280 ] 
#>   eta2 =~ y22      0.7554      0.0364   20.7397    0.0000 [ 0.6654; 0.8538 ] 
#>   eta2 =~ y23      0.7997      0.0379   21.1155    0.0000 [ 0.7030; 0.8988 ] 
#>   eta3 =~ y31      0.8223      0.0336   24.5043    0.0000 [ 0.7383; 0.9118 ] 
#>   eta3 =~ y32      0.6581      0.0341   19.2917    0.0000 [ 0.5628; 0.7393 ] 
#>   eta3 =~ y33      0.7474      0.0340   21.9528    0.0000 [ 0.6583; 0.8343 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0239   16.5180    0.0000 [ 0.3345; 0.4584 ] 
#>   eta1 <~ y12      0.3873      0.0212   18.2657    0.0000 [ 0.3291; 0.4388 ] 
#>   eta1 <~ y13      0.4542      0.0181   25.1134    0.0000 [ 0.4123; 0.5059 ] 
#>   eta2 <~ y21      0.3058      0.0228   13.4067    0.0000 [ 0.2445; 0.3625 ] 
#>   eta2 <~ y22      0.4473      0.0240   18.6367    0.0000 [ 0.3870; 0.5111 ] 
#>   eta2 <~ y23      0.4735      0.0177   26.8096    0.0000 [ 0.4281; 0.5195 ] 
#>   eta3 <~ y31      0.4400      0.0175   25.1985    0.0000 [ 0.3979; 0.4882 ] 
#>   eta3 <~ y32      0.3521      0.0149   23.6557    0.0000 [ 0.3113; 0.3882 ] 
#>   eta3 <~ y33      0.3999      0.0161   24.8075    0.0000 [ 0.3591; 0.4425 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0431   15.5792    0.0000 [ 0.5673; 0.7901 ] 
#>   eta3 ~ eta1       0.6634      0.0323   20.5500    0.0000 [ 0.5674; 0.7343 ] 
#>   eta3 ~ eta2       0.3052      0.0874    3.4901    0.0005 [ 0.0878; 0.5400 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0552    3.7142    0.0002 [ 0.0714; 0.3567 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04309172 15.579176 1.008466e-54
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07648307  5.994879 2.036366e-09
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.08743439  3.490058 4.829150e-04
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.56725719          0.7901032          0.5940166          0.7633438
#> 2         0.23903907          0.6345663          0.2865342          0.5870712
#> 3         0.08781963          0.5399809          0.1421154          0.4856852
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5772697          0.7419003          0.5908453          0.7415150
#> 2          0.3050258          0.6538982          0.3242779          0.6257056
#> 3          0.1105232          0.4854998          0.1313479          0.4388554
```
