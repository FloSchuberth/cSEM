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
#>  Random seed                        = -631366728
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
#>   eta2 ~ eta1      0.6713      0.0442   15.1805    0.0000 [ 0.5970; 0.7521 ] 
#>   eta3 ~ eta1      0.4585      0.0871    5.2661    0.0000 [ 0.3346; 0.6380 ] 
#>   eta3 ~ eta2      0.3052      0.0973    3.1353    0.0017 [ 0.0959; 0.4737 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0402   16.5015    0.0000 [ 0.5992; 0.7319 ] 
#>   eta1 =~ y12      0.6493      0.0384   16.9033    0.0000 [ 0.5744; 0.7234 ] 
#>   eta1 =~ y13      0.7613      0.0314   24.2232    0.0000 [ 0.7218; 0.8339 ] 
#>   eta2 =~ y21      0.5165      0.0470   10.9847    0.0000 [ 0.4109; 0.5714 ] 
#>   eta2 =~ y22      0.7554      0.0421   17.9581    0.0000 [ 0.6780; 0.8246 ] 
#>   eta2 =~ y23      0.7997      0.0403   19.8672    0.0000 [ 0.7068; 0.8625 ] 
#>   eta3 =~ y31      0.8223      0.0316   26.0470    0.0000 [ 0.7580; 0.8766 ] 
#>   eta3 =~ y32      0.6581      0.0330   19.9599    0.0000 [ 0.6072; 0.7207 ] 
#>   eta3 =~ y33      0.7474      0.0423   17.6637    0.0000 [ 0.6646; 0.8195 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0204   19.3930    0.0000 [ 0.3545; 0.4324 ] 
#>   eta1 <~ y12      0.3873      0.0200   19.3249    0.0000 [ 0.3400; 0.4174 ] 
#>   eta1 <~ y13      0.4542      0.0208   21.8612    0.0000 [ 0.4252; 0.4938 ] 
#>   eta2 <~ y21      0.3058      0.0299   10.2161    0.0000 [ 0.2492; 0.3429 ] 
#>   eta2 <~ y22      0.4473      0.0208   21.5543    0.0000 [ 0.4196; 0.5044 ] 
#>   eta2 <~ y23      0.4735      0.0191   24.8347    0.0000 [ 0.4442; 0.5076 ] 
#>   eta3 <~ y31      0.4400      0.0180   24.4908    0.0000 [ 0.4009; 0.4722 ] 
#>   eta3 <~ y32      0.3521      0.0146   24.1588    0.0000 [ 0.3310; 0.3791 ] 
#>   eta3 <~ y33      0.3999      0.0208   19.2036    0.0000 [ 0.3566; 0.4321 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0442   15.1805    0.0000 [ 0.5970; 0.7521 ] 
#>   eta3 ~ eta1       0.6634      0.0374   17.7425    0.0000 [ 0.5882; 0.7412 ] 
#>   eta3 ~ eta2       0.3052      0.0973    3.1353    0.0017 [ 0.0959; 0.4737 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0668    3.0680    0.0022 [ 0.0666; 0.3226 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err   t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.04018236 16.50152  3.577931e-61
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03841134 16.90329  4.255157e-64
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03143044 24.22320 1.267359e-129
#> 4 eta2 =~ y21  Common factor 0.5164548 0.04701593 10.98468  4.528570e-28
#> 5 eta2 =~ y22  Common factor 0.7553877 0.04206393 17.95809  4.148657e-72
#> 6 eta2 =~ y23  Common factor 0.7996637 0.04025051 19.86717  7.829618e-88
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03156903 26.04696 1.456241e-149
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03296954 19.95991  1.229451e-88
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04231405 17.66374  7.978079e-70
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5991623          0.7319407
#> 2          0.5744230          0.7234076
#> 3          0.7218482          0.8339274
#> 4          0.4108714          0.5714173
#> 5          0.6780300          0.8246318
#> 6          0.7067741          0.8624933
#> 7          0.7579777          0.8766204
#> 8          0.6072220          0.7207139
#> 9          0.6645710          0.8194802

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
#>  Random seed                        = -631366728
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
#>   eta2 ~ eta1      0.6713      0.0442   15.1805    0.0000 [ 0.5538; 0.7825 ] 
#>   eta3 ~ eta1      0.4585      0.0871    5.2661    0.0000 [ 0.2287; 0.6789 ] 
#>   eta3 ~ eta2      0.3052      0.0973    3.1353    0.0017 [ 0.0567; 0.5600 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0402   16.5015    0.0000 [ 0.5662; 0.7740 ] 
#>   eta1 =~ y12      0.6493      0.0384   16.9033    0.0000 [ 0.5557; 0.7543 ] 
#>   eta1 =~ y13      0.7613      0.0314   24.2232    0.0000 [ 0.6726; 0.8352 ] 
#>   eta2 =~ y21      0.5165      0.0470   10.9847    0.0000 [ 0.4029; 0.6460 ] 
#>   eta2 =~ y22      0.7554      0.0421   17.9581    0.0000 [ 0.6440; 0.8615 ] 
#>   eta2 =~ y23      0.7997      0.0403   19.8672    0.0000 [ 0.7067; 0.9148 ] 
#>   eta3 =~ y31      0.8223      0.0316   26.0470    0.0000 [ 0.7408; 0.9041 ] 
#>   eta3 =~ y32      0.6581      0.0330   19.9599    0.0000 [ 0.5716; 0.7421 ] 
#>   eta3 =~ y33      0.7474      0.0423   17.6637    0.0000 [ 0.6441; 0.8629 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0204   19.3930    0.0000 [ 0.3460; 0.4515 ] 
#>   eta1 <~ y12      0.3873      0.0200   19.3249    0.0000 [ 0.3379; 0.4415 ] 
#>   eta1 <~ y13      0.4542      0.0208   21.8612    0.0000 [ 0.3945; 0.5019 ] 
#>   eta2 <~ y21      0.3058      0.0299   10.2161    0.0000 [ 0.2298; 0.3846 ] 
#>   eta2 <~ y22      0.4473      0.0208   21.5543    0.0000 [ 0.3875; 0.4948 ] 
#>   eta2 <~ y23      0.4735      0.0191   24.8347    0.0000 [ 0.4260; 0.5246 ] 
#>   eta3 <~ y31      0.4400      0.0180   24.4908    0.0000 [ 0.3921; 0.4850 ] 
#>   eta3 <~ y32      0.3521      0.0146   24.1588    0.0000 [ 0.3128; 0.3881 ] 
#>   eta3 <~ y33      0.3999      0.0208   19.2036    0.0000 [ 0.3481; 0.4558 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0442   15.1805    0.0000 [ 0.5538; 0.7825 ] 
#>   eta3 ~ eta1       0.6634      0.0374   17.7425    0.0000 [ 0.5634; 0.7567 ] 
#>   eta3 ~ eta2       0.3052      0.0973    3.1353    0.0017 [ 0.0567; 0.5600 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0668    3.0680    0.0022 [ 0.0336; 0.3789 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04422338 15.180508 4.760828e-52
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08706820  5.266065 1.393793e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09732742  3.135305 1.716756e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55378848          0.7824869          0.5812507          0.7550247
#> 2         0.22865712          0.6789247          0.2827255          0.6248564
#> 3         0.05668993          0.5600124          0.1171291          0.4995732
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.57689801          0.7629112         0.59704769          0.7520925
#> 2         0.30766998          0.6704240         0.33455304          0.6379992
#> 3         0.09532124          0.4933779         0.09590151          0.4736722
```
