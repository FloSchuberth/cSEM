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
#>  Random seed                        = 354646099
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
#>   eta2 ~ eta1      0.6713      0.0569   11.7895    0.0000 [ 0.5679; 0.7465 ] 
#>   eta3 ~ eta1      0.4585      0.0739    6.2076    0.0000 [ 0.3327; 0.5962 ] 
#>   eta3 ~ eta2      0.3052      0.0779    3.9182    0.0001 [ 0.2067; 0.4553 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0386   17.1631    0.0000 [ 0.5967; 0.7237 ] 
#>   eta1 =~ y12      0.6493      0.0349   18.6150    0.0000 [ 0.5849; 0.6907 ] 
#>   eta1 =~ y13      0.7613      0.0337   22.5744    0.0000 [ 0.7034; 0.8205 ] 
#>   eta2 =~ y21      0.5165      0.0535    9.6616    0.0000 [ 0.4216; 0.5932 ] 
#>   eta2 =~ y22      0.7554      0.0392   19.2566    0.0000 [ 0.6745; 0.8225 ] 
#>   eta2 =~ y23      0.7997      0.0393   20.3274    0.0000 [ 0.7363; 0.9060 ] 
#>   eta3 =~ y31      0.8223      0.0340   24.1683    0.0000 [ 0.7661; 0.8824 ] 
#>   eta3 =~ y32      0.6581      0.0342   19.2205    0.0000 [ 0.5913; 0.7167 ] 
#>   eta3 =~ y33      0.7474      0.0368   20.2998    0.0000 [ 0.6959; 0.8111 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0212   18.6227    0.0000 [ 0.3614; 0.4347 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7134    0.0000 [ 0.3560; 0.4207 ] 
#>   eta1 <~ y13      0.4542      0.0178   25.4853    0.0000 [ 0.4274; 0.4938 ] 
#>   eta2 <~ y21      0.3058      0.0254   12.0503    0.0000 [ 0.2642; 0.3529 ] 
#>   eta2 <~ y22      0.4473      0.0216   20.6898    0.0000 [ 0.4036; 0.4948 ] 
#>   eta2 <~ y23      0.4735      0.0243   19.4754    0.0000 [ 0.4215; 0.5131 ] 
#>   eta3 <~ y31      0.4400      0.0180   24.4055    0.0000 [ 0.4067; 0.4654 ] 
#>   eta3 <~ y32      0.3521      0.0170   20.7562    0.0000 [ 0.3219; 0.3753 ] 
#>   eta3 <~ y33      0.3999      0.0167   23.9220    0.0000 [ 0.3760; 0.4332 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0569   11.7895    0.0000 [ 0.5679; 0.7465 ] 
#>   eta3 ~ eta1       0.6634      0.0392   16.9204    0.0000 [ 0.5937; 0.7423 ] 
#>   eta3 ~ eta2       0.3052      0.0779    3.9182    0.0001 [ 0.2067; 0.4553 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0515    3.9770    0.0001 [ 0.1289; 0.3292 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03863352 17.163070  5.018870e-66
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03487931 18.614989  2.429082e-77
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03372604 22.574417 7.732229e-113
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05345459  9.661561  4.391221e-22
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03922757 19.256550  1.243945e-82
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03933913 20.327438  7.354411e-92
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03402295 24.168314 4.793353e-129
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03423791 19.220472  2.494880e-82
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03681932 20.299783  1.291540e-91
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5966581          0.7236740
#> 2          0.5849408          0.6906635
#> 3          0.7033639          0.8205119
#> 4          0.4215995          0.5931568
#> 5          0.6744657          0.8225460
#> 6          0.7363350          0.9060279
#> 7          0.7660942          0.8823587
#> 8          0.5913184          0.7166898
#> 9          0.6958591          0.8111029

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
#>  Random seed                        = 354646099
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
#>   eta2 ~ eta1      0.6713      0.0569   11.7895    0.0000 [ 0.5263; 0.8208 ] 
#>   eta3 ~ eta1      0.4585      0.0739    6.2076    0.0000 [ 0.2793; 0.6613 ] 
#>   eta3 ~ eta2      0.3052      0.0779    3.9182    0.0001 [ 0.0872; 0.4899 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0386   17.1631    0.0000 [ 0.5645; 0.7643 ] 
#>   eta1 =~ y12      0.6493      0.0349   18.6150    0.0000 [ 0.5670; 0.7474 ] 
#>   eta1 =~ y13      0.7613      0.0337   22.5744    0.0000 [ 0.6753; 0.8497 ] 
#>   eta2 =~ y21      0.5165      0.0535    9.6616    0.0000 [ 0.3778; 0.6542 ] 
#>   eta2 =~ y22      0.7554      0.0392   19.2566    0.0000 [ 0.6498; 0.8526 ] 
#>   eta2 =~ y23      0.7997      0.0393   20.3274    0.0000 [ 0.7002; 0.9036 ] 
#>   eta3 =~ y31      0.8223      0.0340   24.1683    0.0000 [ 0.7361; 0.9120 ] 
#>   eta3 =~ y32      0.6581      0.0342   19.2205    0.0000 [ 0.5669; 0.7439 ] 
#>   eta3 =~ y33      0.7474      0.0368   20.2998    0.0000 [ 0.6490; 0.8394 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0212   18.6227    0.0000 [ 0.3387; 0.4486 ] 
#>   eta1 <~ y12      0.3873      0.0187   20.7134    0.0000 [ 0.3411; 0.4378 ] 
#>   eta1 <~ y13      0.4542      0.0178   25.4853    0.0000 [ 0.4056; 0.4978 ] 
#>   eta2 <~ y21      0.3058      0.0254   12.0503    0.0000 [ 0.2412; 0.3724 ] 
#>   eta2 <~ y22      0.4473      0.0216   20.6898    0.0000 [ 0.3900; 0.5018 ] 
#>   eta2 <~ y23      0.4735      0.0243   19.4754    0.0000 [ 0.4129; 0.5387 ] 
#>   eta3 <~ y31      0.4400      0.0180   24.4055    0.0000 [ 0.3956; 0.4888 ] 
#>   eta3 <~ y32      0.3521      0.0170   20.7562    0.0000 [ 0.3079; 0.3956 ] 
#>   eta3 <~ y33      0.3999      0.0167   23.9220    0.0000 [ 0.3563; 0.4427 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0569   11.7895    0.0000 [ 0.5263; 0.8208 ] 
#>   eta3 ~ eta1       0.6634      0.0392   16.9204    0.0000 [ 0.5641; 0.7669 ] 
#>   eta3 ~ eta2       0.3052      0.0779    3.9182    0.0001 [ 0.0872; 0.4899 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0515    3.9770    0.0001 [ 0.0620; 0.3284 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.05694352 11.789461 4.423647e-32
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.07386245  6.207576 5.380823e-10
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.07788080  3.918182 8.921951e-05
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.52633939          0.8208191          0.5617006          0.7854579
#> 2         0.27930682          0.6612817          0.3251745          0.6154140
#> 3         0.08716158          0.4899171          0.1355247          0.4415541
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5524836          0.7540978          0.5678912          0.7465062
#> 2          0.3151179          0.5997634          0.3327310          0.5961601
#> 3          0.1949830          0.5113424          0.2067025          0.4553278
```
