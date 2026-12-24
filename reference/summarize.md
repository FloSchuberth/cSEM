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
#>  Random seed                        = -411072027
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
#>   eta2 ~ eta1      0.6713      0.0402   16.6884    0.0000 [ 0.5871; 0.7346 ] 
#>   eta3 ~ eta1      0.4585      0.0552    8.2988    0.0000 [ 0.3713; 0.5915 ] 
#>   eta3 ~ eta2      0.3052      0.0683    4.4683    0.0000 [ 0.1742; 0.4162 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0295   22.4843    0.0000 [ 0.5975; 0.6987 ] 
#>   eta1 =~ y12      0.6493      0.0390   16.6400    0.0000 [ 0.5944; 0.7210 ] 
#>   eta1 =~ y13      0.7613      0.0331   22.9924    0.0000 [ 0.6954; 0.8181 ] 
#>   eta2 =~ y21      0.5165      0.0566    9.1246    0.0000 [ 0.4434; 0.6587 ] 
#>   eta2 =~ y22      0.7554      0.0365   20.7084    0.0000 [ 0.6680; 0.8032 ] 
#>   eta2 =~ y23      0.7997      0.0365   21.9308    0.0000 [ 0.7148; 0.8403 ] 
#>   eta3 =~ y31      0.8223      0.0329   25.0233    0.0000 [ 0.7647; 0.8822 ] 
#>   eta3 =~ y32      0.6581      0.0395   16.6556    0.0000 [ 0.6079; 0.7200 ] 
#>   eta3 =~ y33      0.7474      0.0439   17.0175    0.0000 [ 0.6822; 0.8185 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0191   20.6658    0.0000 [ 0.3574; 0.4292 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.5143    0.0000 [ 0.3551; 0.4286 ] 
#>   eta1 <~ y13      0.4542      0.0196   23.1185    0.0000 [ 0.4225; 0.4921 ] 
#>   eta2 <~ y21      0.3058      0.0288   10.6291    0.0000 [ 0.2615; 0.3737 ] 
#>   eta2 <~ y22      0.4473      0.0207   21.6102    0.0000 [ 0.4115; 0.4824 ] 
#>   eta2 <~ y23      0.4735      0.0214   22.1728    0.0000 [ 0.4359; 0.5060 ] 
#>   eta3 <~ y31      0.4400      0.0186   23.6288    0.0000 [ 0.4123; 0.4820 ] 
#>   eta3 <~ y32      0.3521      0.0196   18.0090    0.0000 [ 0.3070; 0.3830 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6842    0.0000 [ 0.3574; 0.4302 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0402   16.6884    0.0000 [ 0.5871; 0.7346 ] 
#>   eta3 ~ eta1       0.6634      0.0287   23.1095    0.0000 [ 0.6126; 0.7237 ] 
#>   eta3 ~ eta2       0.3052      0.0683    4.4683    0.0000 [ 0.1742; 0.4162 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0496    4.1321    0.0000 [ 0.1115; 0.2896 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.02949033 22.484318 5.910215e-112
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03901921 16.639954  3.578937e-62
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03311298 22.992369 5.557221e-117
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05660030  9.124595  7.200492e-20
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03647740 20.708375  2.911094e-95
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03646308 21.930780 1.321415e-106
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03286051 25.023268 3.412951e-138
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03951026 16.655645  2.753601e-62
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04392092 17.017495  6.092182e-65
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5974602          0.6987367
#> 2          0.5944305          0.7209666
#> 3          0.6954470          0.8181017
#> 4          0.4434142          0.6586639
#> 5          0.6679747          0.8032365
#> 6          0.7147507          0.8403243
#> 7          0.7647166          0.8821602
#> 8          0.6078742          0.7199975
#> 9          0.6821609          0.8184559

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
#>  Random seed                        = -411072027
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
#>   eta2 ~ eta1      0.6713      0.0402   16.6884    0.0000 [ 0.5661; 0.7742 ] 
#>   eta3 ~ eta1      0.4585      0.0552    8.2988    0.0000 [ 0.3151; 0.6009 ] 
#>   eta3 ~ eta2      0.3052      0.0683    4.4683    0.0000 [ 0.1260; 0.4791 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0295   22.4843    0.0000 [ 0.5918; 0.7443 ] 
#>   eta1 =~ y12      0.6493      0.0390   16.6400    0.0000 [ 0.5451; 0.7469 ] 
#>   eta1 =~ y13      0.7613      0.0331   22.9924    0.0000 [ 0.6778; 0.8491 ] 
#>   eta2 =~ y21      0.5165      0.0566    9.1246    0.0000 [ 0.3557; 0.6484 ] 
#>   eta2 =~ y22      0.7554      0.0365   20.7084    0.0000 [ 0.6652; 0.8538 ] 
#>   eta2 =~ y23      0.7997      0.0365   21.9308    0.0000 [ 0.7217; 0.9103 ] 
#>   eta3 =~ y31      0.8223      0.0329   25.0233    0.0000 [ 0.7369; 0.9069 ] 
#>   eta3 =~ y32      0.6581      0.0395   16.6556    0.0000 [ 0.5519; 0.7562 ] 
#>   eta3 =~ y33      0.7474      0.0439   17.0175    0.0000 [ 0.6326; 0.8598 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0191   20.6658    0.0000 [ 0.3480; 0.4470 ] 
#>   eta1 <~ y12      0.3873      0.0189   20.5143    0.0000 [ 0.3359; 0.4335 ] 
#>   eta1 <~ y13      0.4542      0.0196   23.1185    0.0000 [ 0.4035; 0.5051 ] 
#>   eta2 <~ y21      0.3058      0.0288   10.6291    0.0000 [ 0.2216; 0.3704 ] 
#>   eta2 <~ y22      0.4473      0.0207   21.6102    0.0000 [ 0.3937; 0.5008 ] 
#>   eta2 <~ y23      0.4735      0.0214   22.1728    0.0000 [ 0.4253; 0.5358 ] 
#>   eta3 <~ y31      0.4400      0.0186   23.6288    0.0000 [ 0.3934; 0.4897 ] 
#>   eta3 <~ y32      0.3521      0.0196   18.0090    0.0000 [ 0.3009; 0.4021 ] 
#>   eta3 <~ y33      0.3999      0.0203   19.6842    0.0000 [ 0.3485; 0.4536 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0402   16.6884    0.0000 [ 0.5661; 0.7742 ] 
#>   eta3 ~ eta1       0.6634      0.0287   23.1095    0.0000 [ 0.5862; 0.7347 ] 
#>   eta3 ~ eta2       0.3052      0.0683    4.4683    0.0000 [ 0.1260; 0.4791 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0496    4.1321    0.0000 [ 0.0742; 0.3306 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04022751 16.688417 1.591342e-62
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.05524953  8.298836 1.051365e-16
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.06829185  4.468339 7.882929e-06
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1          0.5661478          0.7741817          0.5911286          0.7492009
#> 2          0.3151480          0.6008674          0.3494574          0.5665581
#> 3          0.1259550          0.4791218          0.1683634          0.4367134
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5839816          0.7439926          0.5871448          0.7346419
#> 2          0.3524173          0.6005852          0.3712526          0.5915495
#> 3          0.1213802          0.4218743          0.1742414          0.4161799
```
