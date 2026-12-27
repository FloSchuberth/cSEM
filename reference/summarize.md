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
#>  Random seed                        = 131782686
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
#>   eta2 ~ eta1      0.6713      0.0485   13.8500    0.0000 [ 0.5940; 0.7502 ] 
#>   eta3 ~ eta1      0.4585      0.0867    5.2906    0.0000 [ 0.2668; 0.5994 ] 
#>   eta3 ~ eta2      0.3052      0.0931    3.2788    0.0010 [ 0.1775; 0.5183 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0353   18.7784    0.0000 [ 0.5915; 0.7136 ] 
#>   eta1 =~ y12      0.6493      0.0333   19.5203    0.0000 [ 0.5869; 0.7184 ] 
#>   eta1 =~ y13      0.7613      0.0329   23.1386    0.0000 [ 0.7114; 0.8222 ] 
#>   eta2 =~ y21      0.5165      0.0522    9.8917    0.0000 [ 0.4220; 0.5934 ] 
#>   eta2 =~ y22      0.7554      0.0309   24.4109    0.0000 [ 0.7023; 0.7982 ] 
#>   eta2 =~ y23      0.7997      0.0334   23.9187    0.0000 [ 0.7354; 0.8556 ] 
#>   eta3 =~ y31      0.8223      0.0322   25.5148    0.0000 [ 0.7499; 0.8701 ] 
#>   eta3 =~ y32      0.6581      0.0350   18.7872    0.0000 [ 0.5946; 0.7020 ] 
#>   eta3 =~ y33      0.7474      0.0441   16.9297    0.0000 [ 0.6852; 0.8278 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0161   24.5185    0.0000 [ 0.3641; 0.4225 ] 
#>   eta1 <~ y12      0.3873      0.0159   24.4370    0.0000 [ 0.3606; 0.4090 ] 
#>   eta1 <~ y13      0.4542      0.0210   21.5944    0.0000 [ 0.4142; 0.5019 ] 
#>   eta2 <~ y21      0.3058      0.0246   12.4346    0.0000 [ 0.2609; 0.3397 ] 
#>   eta2 <~ y22      0.4473      0.0179   25.0534    0.0000 [ 0.4255; 0.4816 ] 
#>   eta2 <~ y23      0.4735      0.0238   19.9270    0.0000 [ 0.4412; 0.5232 ] 
#>   eta3 <~ y31      0.4400      0.0169   26.0416    0.0000 [ 0.4159; 0.4734 ] 
#>   eta3 <~ y32      0.3521      0.0199   17.6724    0.0000 [ 0.3249; 0.3896 ] 
#>   eta3 <~ y33      0.3999      0.0212   18.8426    0.0000 [ 0.3758; 0.4392 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0485   13.8500    0.0000 [ 0.5940; 0.7502 ] 
#>   eta3 ~ eta1       0.6634      0.0380   17.4562    0.0000 [ 0.5935; 0.7129 ] 
#>   eta3 ~ eta2       0.3052      0.0931    3.2788    0.0010 [ 0.1775; 0.5183 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0675    3.0357    0.0024 [ 0.1127; 0.3690 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03531021 18.778416  1.134138e-78
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03326174 19.520262  7.385865e-85
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03290375 23.138570 1.894925e-118
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05221105  9.891676  4.523878e-23
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03094471 24.410884 1.310664e-131
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03343259 23.918692 1.957410e-126
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03222743 25.514832 1.349553e-143
#> 8 eta3 =~ y32  Common factor 0.6580689 0.03502746 18.787229  9.606720e-79
#> 9 eta3 =~ y33  Common factor 0.7474241 0.04414866 16.929711  2.717118e-64
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.5914697          0.7135913
#> 2          0.5868633          0.7183729
#> 3          0.7114054          0.8221654
#> 4          0.4220414          0.5933717
#> 5          0.7023456          0.7982257
#> 6          0.7353664          0.8555857
#> 7          0.7498688          0.8701413
#> 8          0.5945756          0.7020089
#> 9          0.6852206          0.8278161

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
#>  Random seed                        = 131782686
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
#>   eta2 ~ eta1      0.6713      0.0485   13.8500    0.0000 [ 0.5433; 0.7939 ] 
#>   eta3 ~ eta1      0.4585      0.0867    5.2906    0.0000 [ 0.2557; 0.7039 ] 
#>   eta3 ~ eta2      0.3052      0.0931    3.2788    0.0010 [ 0.0445; 0.5258 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0353   18.7784    0.0000 [ 0.5771; 0.7597 ] 
#>   eta1 =~ y12      0.6493      0.0333   19.5203    0.0000 [ 0.5677; 0.7397 ] 
#>   eta1 =~ y13      0.7613      0.0329   23.1386    0.0000 [ 0.6733; 0.8434 ] 
#>   eta2 =~ y21      0.5165      0.0522    9.8917    0.0000 [ 0.3820; 0.6520 ] 
#>   eta2 =~ y22      0.7554      0.0309   24.4109    0.0000 [ 0.6822; 0.8422 ] 
#>   eta2 =~ y23      0.7997      0.0334   23.9187    0.0000 [ 0.7126; 0.8855 ] 
#>   eta3 =~ y31      0.8223      0.0322   25.5148    0.0000 [ 0.7435; 0.9102 ] 
#>   eta3 =~ y32      0.6581      0.0350   18.7872    0.0000 [ 0.5742; 0.7553 ] 
#>   eta3 =~ y33      0.7474      0.0441   16.9297    0.0000 [ 0.6328; 0.8611 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0161   24.5185    0.0000 [ 0.3554; 0.4389 ] 
#>   eta1 <~ y12      0.3873      0.0159   24.4370    0.0000 [ 0.3474; 0.4293 ] 
#>   eta1 <~ y13      0.4542      0.0210   21.5944    0.0000 [ 0.3959; 0.5046 ] 
#>   eta2 <~ y21      0.3058      0.0246   12.4346    0.0000 [ 0.2418; 0.3690 ] 
#>   eta2 <~ y22      0.4473      0.0179   25.0534    0.0000 [ 0.4032; 0.4956 ] 
#>   eta2 <~ y23      0.4735      0.0238   19.9270    0.0000 [ 0.4095; 0.5323 ] 
#>   eta3 <~ y31      0.4400      0.0169   26.0416    0.0000 [ 0.3958; 0.4831 ] 
#>   eta3 <~ y32      0.3521      0.0199   17.6724    0.0000 [ 0.3017; 0.4048 ] 
#>   eta3 <~ y33      0.3999      0.0212   18.8426    0.0000 [ 0.3422; 0.4520 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0485   13.8500    0.0000 [ 0.5433; 0.7939 ] 
#>   eta3 ~ eta1       0.6634      0.0380   17.4562    0.0000 [ 0.5717; 0.7682 ] 
#>   eta3 ~ eta2       0.3052      0.0931    3.2788    0.0010 [ 0.0445; 0.5258 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0675    3.0357    0.0024 [ 0.0156; 0.3646 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04847160 13.850037 1.271460e-43
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.08666507  5.290560 1.219423e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.09306725  3.278824 1.042406e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.54327102          0.7939387          0.5733713          0.7638385
#> 2         0.25570325          0.7038861          0.3095212          0.6500681
#> 3         0.04452241          0.5258137          0.1023161          0.4680200
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1          0.5486888          0.7507552          0.5939983          0.7501795
#> 2          0.2596738          0.6106674          0.2668239          0.5993565
#> 3          0.1692486          0.5216624          0.1774751          0.5183080
```
