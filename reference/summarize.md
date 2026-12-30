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
#>  Random seed                        = -652981622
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
#>   eta2 ~ eta1      0.6713      0.0443   15.1647    0.0000 [ 0.5896; 0.7637 ] 
#>   eta3 ~ eta1      0.4585      0.0912    5.0274    0.0000 [ 0.3106; 0.6318 ] 
#>   eta3 ~ eta2      0.3052      0.1042    2.9273    0.0034 [ 0.0997; 0.4804 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_percentile   
#>   Loading        Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 =~ y11      0.6631      0.0343   19.3166    0.0000 [ 0.6004; 0.7221 ] 
#>   eta1 =~ y12      0.6493      0.0378   17.1949    0.0000 [ 0.5834; 0.7075 ] 
#>   eta1 =~ y13      0.7613      0.0301   25.3285    0.0000 [ 0.7222; 0.8154 ] 
#>   eta2 =~ y21      0.5165      0.0550    9.3866    0.0000 [ 0.4433; 0.6067 ] 
#>   eta2 =~ y22      0.7554      0.0316   23.9332    0.0000 [ 0.6958; 0.7981 ] 
#>   eta2 =~ y23      0.7997      0.0387   20.6596    0.0000 [ 0.7249; 0.8691 ] 
#>   eta3 =~ y31      0.8223      0.0347   23.6986    0.0000 [ 0.7605; 0.8735 ] 
#>   eta3 =~ y32      0.6581      0.0452   14.5703    0.0000 [ 0.5622; 0.7169 ] 
#>   eta3 =~ y33      0.7474      0.0335   22.3232    0.0000 [ 0.6808; 0.8079 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_percentile   
#>   Weight         Estimate  Std. error   t-stat.   p-value         95%        
#>   eta1 <~ y11      0.3956      0.0186   21.2455    0.0000 [ 0.3593; 0.4225 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.5528    0.0000 [ 0.3626; 0.4223 ] 
#>   eta1 <~ y13      0.4542      0.0190   23.8543    0.0000 [ 0.4312; 0.4957 ] 
#>   eta2 <~ y21      0.3058      0.0277   11.0510    0.0000 [ 0.2708; 0.3449 ] 
#>   eta2 <~ y22      0.4473      0.0246   18.1808    0.0000 [ 0.3953; 0.4927 ] 
#>   eta2 <~ y23      0.4735      0.0184   25.7019    0.0000 [ 0.4466; 0.5181 ] 
#>   eta3 <~ y31      0.4400      0.0195   22.5247    0.0000 [ 0.4067; 0.4764 ] 
#>   eta3 <~ y32      0.3521      0.0207   16.9934    0.0000 [ 0.3140; 0.3791 ] 
#>   eta3 <~ y33      0.3999      0.0190   21.0505    0.0000 [ 0.3762; 0.4394 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_percentile   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta2 ~ eta1       0.6713      0.0443   15.1647    0.0000 [ 0.5896; 0.7637 ] 
#>   eta3 ~ eta1       0.6634      0.0397   16.6954    0.0000 [ 0.5824; 0.7393 ] 
#>   eta3 ~ eta2       0.3052      0.1042    2.9273    0.0034 [ 0.0997; 0.4804 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_percentile   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         95%        
#>   eta3 ~ eta1          0.2049      0.0669    3.0643    0.0022 [ 0.0696; 0.3314 ] 
#> ________________________________________________________________________________

# Extract e.g. the loadings
res_summarize$Estimates$Loading_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat       p_value
#> 1 eta1 =~ y11  Common factor 0.6630699 0.03432646 19.316580  3.896256e-83
#> 2 eta1 =~ y12  Common factor 0.6492779 0.03775990 17.194906  2.899277e-66
#> 3 eta1 =~ y13  Common factor 0.7613458 0.03005892 25.328451 1.552705e-141
#> 4 eta2 =~ y21  Common factor 0.5164548 0.05502061  9.386569  6.198634e-21
#> 5 eta2 =~ y22  Common factor 0.7553877 0.03156228 23.933244 1.381042e-126
#> 6 eta2 =~ y23  Common factor 0.7996637 0.03870670 20.659570  8.007359e-95
#> 7 eta3 =~ y31  Common factor 0.8222773 0.03469736 23.698556 3.731434e-124
#> 8 eta3 =~ y32  Common factor 0.6580689 0.04516494 14.570349  4.336713e-48
#> 9 eta3 =~ y33  Common factor 0.7474241 0.03348191 22.323220 2.198711e-110
#>   CI_percentile.95%L CI_percentile.95%U
#> 1          0.6004079          0.7221135
#> 2          0.5834161          0.7075173
#> 3          0.7221512          0.8153622
#> 4          0.4433275          0.6067038
#> 5          0.6958262          0.7980655
#> 6          0.7249267          0.8691071
#> 7          0.7605124          0.8735468
#> 8          0.5622003          0.7169425
#> 9          0.6808497          0.8078977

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
#>  Random seed                        = -652981622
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
#>   eta2 ~ eta1      0.6713      0.0443   15.1647    0.0000 [ 0.5575; 0.7864 ] 
#>   eta3 ~ eta1      0.4585      0.0912    5.0274    0.0000 [ 0.2239; 0.6955 ] 
#>   eta3 ~ eta2      0.3052      0.1042    2.9273    0.0034 [ 0.0389; 0.5780 ] 
#> 
#> Estimated loadings:
#> ===================
#>                                                              CI_standard_t   
#>   Loading        Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 =~ y11      0.6631      0.0343   19.3166    0.0000 [ 0.5770; 0.7546 ] 
#>   eta1 =~ y12      0.6493      0.0378   17.1949    0.0000 [ 0.5556; 0.7508 ] 
#>   eta1 =~ y13      0.7613      0.0301   25.3285    0.0000 [ 0.6845; 0.8400 ] 
#>   eta2 =~ y21      0.5165      0.0550    9.3866    0.0000 [ 0.3708; 0.6553 ] 
#>   eta2 =~ y22      0.7554      0.0316   23.9332    0.0000 [ 0.6823; 0.8455 ] 
#>   eta2 =~ y23      0.7997      0.0387   20.6596    0.0000 [ 0.6989; 0.8991 ] 
#>   eta3 =~ y31      0.8223      0.0347   23.6986    0.0000 [ 0.7326; 0.9120 ] 
#>   eta3 =~ y32      0.6581      0.0452   14.5703    0.0000 [ 0.5515; 0.7850 ] 
#>   eta3 =~ y33      0.7474      0.0335   22.3232    0.0000 [ 0.6628; 0.8360 ] 
#> 
#> Estimated weights:
#> ==================
#>                                                              CI_standard_t   
#>   Weight         Estimate  Std. error   t-stat.   p-value         99%        
#>   eta1 <~ y11      0.3956      0.0186   21.2455    0.0000 [ 0.3471; 0.4434 ] 
#>   eta1 <~ y12      0.3873      0.0180   21.5528    0.0000 [ 0.3414; 0.4344 ] 
#>   eta1 <~ y13      0.4542      0.0190   23.8543    0.0000 [ 0.4031; 0.5016 ] 
#>   eta2 <~ y21      0.3058      0.0277   11.0510    0.0000 [ 0.2319; 0.3750 ] 
#>   eta2 <~ y22      0.4473      0.0246   18.1808    0.0000 [ 0.3871; 0.5144 ] 
#>   eta2 <~ y23      0.4735      0.0184   25.7019    0.0000 [ 0.4243; 0.5195 ] 
#>   eta3 <~ y31      0.4400      0.0195   22.5247    0.0000 [ 0.3861; 0.4871 ] 
#>   eta3 <~ y32      0.3521      0.0207   16.9934    0.0000 [ 0.3016; 0.4087 ] 
#>   eta3 <~ y33      0.3999      0.0190   21.0505    0.0000 [ 0.3488; 0.4470 ] 
#> 
#> ------------------------------------ Effects -----------------------------------
#> 
#> Estimated total effects:
#> ========================
#>                                                               CI_standard_t   
#>   Total effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta2 ~ eta1       0.6713      0.0443   15.1647    0.0000 [ 0.5575; 0.7864 ] 
#>   eta3 ~ eta1       0.6634      0.0397   16.6954    0.0000 [ 0.5660; 0.7715 ] 
#>   eta3 ~ eta2       0.3052      0.1042    2.9273    0.0034 [ 0.0389; 0.5780 ] 
#> 
#> Estimated indirect effects:
#> ===========================
#>                                                                  CI_standard_t   
#>   Indirect effect    Estimate  Std. error   t-stat.   p-value         99%        
#>   eta3 ~ eta1          0.2049      0.0669    3.0643    0.0022 [ 0.0362; 0.3819 ] 
#> ________________________________________________________________________________

# Extract the loading including both confidence intervals
res_summarize$Estimates$Path_estimates
#>          Name Construct_type  Estimate    Std_err    t_stat      p_value
#> 1 eta2 ~ eta1  Common factor 0.6713334 0.04426944 15.164715 6.056088e-52
#> 2 eta3 ~ eta1  Common factor 0.4585068 0.09120139  5.027410 4.971493e-07
#> 3 eta3 ~ eta2  Common factor 0.3051511 0.10424348  2.927292 3.419276e-03
#>   CI_standard_t.99%L CI_standard_t.99%U CI_standard_t.95%L CI_standard_t.95%U
#> 1         0.55747235          0.7864089          0.5849632          0.7589181
#> 2         0.22387318          0.6955153          0.2805082          0.6388803
#> 3         0.03892567          0.5780141          0.1036597          0.5132801
#>   CI_percentile.99%L CI_percentile.99%U CI_percentile.95%L CI_percentile.95%U
#> 1         0.56723561          0.7784809         0.58956862          0.7636957
#> 2         0.30508779          0.6617504         0.31063650          0.6318384
#> 3         0.08878108          0.5157682         0.09968319          0.4803926
```
