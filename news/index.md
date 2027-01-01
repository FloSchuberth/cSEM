# Changelog

## cSEM 0.7.1.9000 (development version)

- [`calculateGFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  and
  [`calculateNFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  gain a `.saturated` argument, and
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  now passes its `.saturated` argument to them. Before, both were always
  computed for the estimated structural model, even with
  `.saturated = TRUE`, although, unlike CFI, IFI, NNFI, and RMSEA, they
  do not depend on the degrees of freedom. Moreover,
  `calculateGFI(.saturated = TRUE)` silently ignored the argument.

- Fix bug in the mixed approach for second-order constructs
  (`.approach_2ndorder = "mixed"`):
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md),
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md),
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md),
  and the resampling of multi-group objects stopped with an error, since
  they used the repeated indicators of the first stage.
  [`calculateDf()`](https://floschuberth.github.io/cSEM/reference/calculateDf.md)
  counted them as well, e.g., 157 instead of 58 degrees of freedom for
  the model in [\#677](https://github.com/FloSchuberth/cSEM/issues/677).
  Moreover, the permutation runs of
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  and the bootstrap that
  [`doNonlinearEffectsAnalysis()`](https://floschuberth.github.io/cSEM/reference/doNonlinearEffectsAnalysis.md)
  runs for objects without resamples used the “2stage” approach. Thanks
  to M-Colley for this contribution
  ([\#677](https://github.com/FloSchuberth/cSEM/issues/677)).

- [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  with `.resample_method = "permutation"`: the column with the permuted
  group identifiers now keeps its name and position. Before, it was
  moved to the last column and renamed to `id`, so the resamples could
  not be split with the original `.id`. For a list of data sets, the
  column is still added as `id`
  ([\#671](https://github.com/FloSchuberth/cSEM/issues/671)).

- Fix bug in
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  for multi-group objects with second-order constructs: the function
  stopped with an error for all resampling methods, since it looked for
  the data outside the first stage, where these objects store them.
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md)
  is not affected, as it resamples each group separately
  ([\#671](https://github.com/FloSchuberth/cSEM/issues/671)).

- Fix bug in
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  with `.resample_method = "permutation"`: for multi-group objects
  estimated from a list of data sets, the function stopped with an
  error. If `.id` was a column index, each permutation resample
  contained only the group id and no indicators. Thanks to M-Colley for
  this contribution
  ([\#671](https://github.com/FloSchuberth/cSEM/issues/671)).

- [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) now
  stops with an informative error for models containing second-order
  constructs and `.approach_paths = "2SLS"`. Before, it stopped with
  “2SLS requires instruments” even if instruments were supplied, since
  the instruments were not passed on to the stages
  ([\#676](https://github.com/FloSchuberth/cSEM/issues/676)).

- Fix bug in
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  and
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  for second-order models: the names of the VIFs had the internal suffix
  `_temp`, e.g., `LOY_temp`. The values are not affected. Thanks to
  M-Colley for this contribution
  ([\#676](https://github.com/FloSchuberth/cSEM/issues/676)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.approach_paths = "2SLS"`: the variance inflation factors of an
  equation with instruments were computed from the correlations of the
  instruments and labeled with their names. They are now computed from
  the fitted regressors of the second stage, as stated in the code.
  Values therefore differ from earlier versions, and equations with a
  single regressor no longer report a VIF, as for OLS. The VIF table of
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  and
  [`exportToExcel()`](https://floschuberth.github.io/cSEM/reference/exportToExcel.md)
  no longer lists instruments that are not regressors of an equation.
  Thanks to M-Colley for this contribution
  ([\#673](https://github.com/FloSchuberth/cSEM/issues/673)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) for
  models with two cubic terms, e.g., `X.X.X` and `Z.Z.Z`: the covariance
  between these terms subtracted the product of the third moments of the
  proxies divided by Q instead of Q^3 (Dijkstra & Schermelleh-Engel,
  2014, Eq. 28). Estimates were therefore inconsistent for skewed
  constructs with a reliability below 1. Under normality, results differ
  only by sampling error
  ([\#666](https://github.com/FloSchuberth/cSEM/issues/666)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) for
  models with nonlinear terms: the adjusted R2 did not count the
  intercept, i.e., it used n - k instead of n - k - 1 degrees of
  freedom. This affected all structural equations of such models,
  including linear ones, e.g., the adjusted R2 of an equation with a
  single explanatory variable equaled its R2. The adjusted R2 is now
  computed as for linear models, so its values are slightly smaller than
  in earlier versions. Thanks to M-Colley for this contribution
  ([\#666](https://github.com/FloSchuberth/cSEM/issues/666)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.approach_nl = "replace"`: estimation stopped with an error if an
  endogenous construct explained another construct. Only the first
  exogenous construct was added to the structural equations used for the
  replacement, and an internal helper applied `&&` to vectors, which is
  an error since R 4.3.0. Estimates of models that could be estimated
  before are unchanged. Thanks to M-Colley for this contribution
  ([\#662](https://github.com/FloSchuberth/cSEM/issues/662)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.approach_nl = "replace"`: constructs whose names contain `zeta` or
  `_` were mistaken for structural error terms or were given the error
  variance of another construct. Path coefficients of such models were
  wrong ([\#662](https://github.com/FloSchuberth/cSEM/issues/662)).

- [`print()`](https://rdrr.io/r/base/print.html) for
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  output with more than one confidence interval referred to a
  non-existent option for printing all intervals. It now states where
  all intervals are stored.

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.PLS_approach_cf = "mean_geometric"`: the correction factor was
  infinite for common factors with many indicators, e.g., from about 14
  indicators with loadings of 0.7. The geometric mean of the ratios was
  computed as the nth root of their product, which overflows in double
  precision. It is now computed on the log scale.

- Fix bug in
  [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md)
  and
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md):
  the HTMT2 was 0, `Inf` or `NaN` for constructs with many indicators.
  The geometric means were computed as the nth root of the product of
  the correlations, and this product underflows to zero in double
  precision, e.g., for 900 heterotrait correlations of about 0.25. The
  geometric means are now computed on the log scale. Results change only
  where the product lost precision. In addition, the warning for
  heterotrait correlations with a negative product is now also given for
  large blocks. Thanks to M-Colley for this contribution
  ([\#670](https://github.com/FloSchuberth/cSEM/issues/670)).

- Fix bug in [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for results
  of
  [`doNonlinearEffectsAnalysis()`](https://floschuberth.github.io/cSEM/reference/doNonlinearEffectsAnalysis.md)
  on multi-group objects. [`print()`](https://rdrr.io/r/base/print.html)
  and `plot(.plot_type = "floodlight")` stopped with an error, and the
  default simple effects plot was empty.
  [`print()`](https://rdrr.io/r/base/print.html) now prints each group
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
  named list with one plot per group.

- Fix bug in
  [`doNonlinearEffectsAnalysis()`](https://floschuberth.github.io/cSEM/reference/doNonlinearEffectsAnalysis.md):
  `.values_moderator`, `.value_independent` and `.alpha` were ignored
  for multi-group results. Thanks to M-Colley for this contribution
  ([\#669](https://github.com/FloSchuberth/cSEM/issues/669)).

- Fix bug in
  [`doModelSearch()`](https://floschuberth.github.io/cSEM/reference/doModelSearch.md):
  the candidate models were estimated with the default arguments of
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) on
  the standardized data. Settings of `.object` such as `.disattenuate`,
  `.PLS_weight_scheme_inner` or `.approach_cor_robust` were ignored, so
  `best_fitness` was not comparable with `original_fitness`. The
  candidates now use the settings and data of `.object`. Thanks to
  M-Colley for this contribution
  ([\#665](https://github.com/FloSchuberth/cSEM/issues/665)).

- [`doModelSearch()`](https://floschuberth.github.io/cSEM/reference/doModelSearch.md)
  now stops for models estimated with `.approach_paths = "2SLS"`.
  Before, such models were searched with OLS without notice.

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html):
  `Q2_predict` subtracted the test-set mean from the prediction errors
  of the target model and of the mean benchmark before squaring. A
  systematic bias of the predictions was therefore ignored, and the
  benchmark was the test mean instead of the training mean. `Q2_predict`
  now compares the sum of squared prediction errors with that of the
  training-sample mean (Shmueli et al. 2016, 2019). Values of
  `Q2_predict` therefore differ from earlier versions. In addition,
  observations without a target prediction
  (`.handle_inadmissibles = "set_NA"`) are now also excluded from the
  benchmark, and `Q2_predict` is `NaN` instead of 1 if no target
  prediction is available. Thanks to M-Colley for this contribution
  ([\#663](https://github.com/FloSchuberth/cSEM/issues/663)).

- [`predict()`](https://rdrr.io/r/stats/predict.html) no longer warns
  that disattenuation is not applicable to the `lm` benchmark. The
  warning appeared for every call with the default arguments. Results
  are not affected
  ([\#663](https://github.com/FloSchuberth/cSEM/issues/663)).

- [`predict()`](https://rdrr.io/r/stats/predict.html): the warning about
  predictions that are equal for all test observations now states
  whether the target or the benchmark predictions are affected. The help
  page now lists `$Predictions_target` instead of `$Prediction_target`
  ([\#663](https://github.com/FloSchuberth/cSEM/issues/663)).

- Fix bug in
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  with grouped data (`.id` or a list of data sets) and
  `.resample_method = "bootstrap"` or `"cross-validation"`: each group
  was resampled with the same random number stream. Groups of equal size
  were therefore resampled with the same row positions, and future.apply
  warned that random numbers were generated without a declared seed.
  Each group and run now has its own random number stream. For a given
  `.seed`, resamples of the first group are unchanged, but resamples of
  all further groups differ from earlier versions. Functions that call
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  internally are not affected, as they do not resample grouped data with
  these methods.

- Fix bug in
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md):
  an object called `data_split` in the user’s workspace was resampled in
  place of the data. This affected the jackknife in
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md)
  as well as cross-validation in
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`testCVPAT()`](https://floschuberth.github.io/cSEM/reference/testCVPAT.md).
  In addition, cross-validation with groups chose the fold size from the
  total number of observations instead of the size of each group, which
  could leave a fold empty. Thanks to M-Colley for this contribution
  ([\#660](https://github.com/FloSchuberth/cSEM/issues/660)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) and
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  when the column given to `.id` is a factor with unused levels, for
  example after subsetting the data.
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md)
  stopped with an error, and
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  returned empty resamples for each unused level without a warning.
  Unused levels are now dropped. In addition, both functions now stop if
  the column given to `.id` contains missing values. Previously, these
  observations were dropped without a warning.
  [`resampleData()`](https://floschuberth.github.io/cSEM/reference/resampleData.md)
  with `.resample_method = "cross-validation"` now stops if `.cv_folds`
  exceeds the number of observations of the smallest group. Previously,
  only the largest group was checked. Thanks to M-Colley for this
  contribution
  ([\#661](https://github.com/FloSchuberth/cSEM/issues/661)).

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html): the
  disturbance proportion of the MSE (`UD_target` and `UD_benchmark`) was
  computed with the squared variance of the actual values instead of the
  variance. `UD` was too large for indicators with a variance above 1
  and too small for indicators with a variance below 1, and `UM`, `UR`
  and `UD` did not add up to 1. Values of `UD` therefore differ from
  earlier versions. Thanks to M-Colley for this contribution
  ([\#659](https://github.com/FloSchuberth/cSEM/issues/659)).

- Fix bug in
  [`testHausman()`](https://floschuberth.github.io/cSEM/reference/testHausman.md):
  if not every structural equation had instruments, coefficients were
  assigned to the wrong equation, listed twice, or the function stopped
  with an error. Estimates and standard errors were not affected, only
  their assignment to equations. Each equation with instruments now has
  one row per regressor and one per first-stage residual. Thanks to
  M-Colley for this contribution
  ([\#658](https://github.com/FloSchuberth/cSEM/issues/658)).

- Fix bug in
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  with `.parameters_to_compare`: if the comparison model listed
  parameters in a different order than the model estimates, parameter
  differences were labeled with the names of other parameters. For
  `.approach_mgd = "Keil"` and `"Nitzl"`, the difference of one
  parameter was divided by the standard error of another, and `"Nitzl"`
  also used the degrees of freedom of another parameter. For
  `"CI_para"`, the estimate of one parameter was compared with the
  confidence interval of another. Test statistics, p-values and
  decisions of these approaches therefore change for reordered
  comparison models. For `"Chin"`, only the labels were wrong. In
  addition, [`print()`](https://rdrr.io/r/base/print.html) now shows the
  p-values of `"Henseler"` next to the correct parameters. Before, they
  were mislabeled if the comparison model was reordered or contained
  both composites and common factors. Thanks to M-Colley for this
  contribution
  ([\#657](https://github.com/FloSchuberth/cSEM/issues/657)).

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html) with
  `.test_data`: for `.benchmark = "unit"`, `"PLS-PM"`, `"PCA"`, `"GSCA"`
  or `"MAXVAR"`, the estimates of `object` were reused for the benchmark
  whenever the disattenuation settings matched, even if the weighting
  approaches differed. Benchmark predictions, residuals and metrics then
  equaled those of the target without a warning. The benchmark model is
  now estimated unless it uses the same weighting approach as `object`.
  Thanks to M-Colley for this contribution
  ([\#656](https://github.com/FloSchuberth/cSEM/issues/656)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.approach_2ndorder = "mixed"`: if the model contained a second-order
  common factor and at least one other second-order construct, every
  first-order construct of the model was regressed on the second-order
  common factor in the first stage, not only its own first-order
  constructs. Estimates changed without a warning. Thanks to M-Colley
  for this contribution
  ([\#655](https://github.com/FloSchuberth/cSEM/issues/655)).

- Fix bug in
  [`calculateDf()`](https://floschuberth.github.io/cSEM/reference/calculateDf.md):
  for second-order models, each measurement error correlation was
  subtracted once per common factor instead of once. The degrees of
  freedom were therefore too small for second-order models with
  correlated measurement errors. Fit measures based on the degrees of
  freedom, i.e.,
  [`calculateChiSquareDf()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md),
  [`calculateCFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md),
  [`calculateIFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md),
  [`calculateNNFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  and
  [`calculateRMSEA()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md),
  change accordingly for these models. Thanks to M-Colley for this
  contribution
  ([\#647](https://github.com/FloSchuberth/cSEM/issues/647)).

- Fix warnings from progressr with `.resample_method2 != "none"` in
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md):
  the progress bar of each inner resampling run interfered with the
  progress bar of the outer run. Progress updates of the inner runs are
  now muffled.

- Fix bug in
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md):
  an object resampled with `.resample_method = "jackknife"` was passed
  to the approaches by Sarstedt et al. (2011), Keil et al. (2000), Nitzl
  (2010), Henseler (2007), CI_para, and CI_overlap, which assume
  bootstrap resamples.
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  now stops in this case.

- Fix bug in
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md):
  with `.resample_method = "jackknife"`, the reported number of runs was
  `.R` instead of the number of observations. The same applied to
  `.resample_method2 = "jackknife"`, for which the number of runs per
  resample is now the number of observations, or the number of
  observations minus one if the first-stage resamples are also jackknife
  resamples. Estimates, standard errors, and confidence intervals are
  not affected. Thanks to M-Colley for this contribution
  ([\#675](https://github.com/FloSchuberth/cSEM/issues/675)).

- Fix bug in the Croon approach (`.approach_weights` other than PLS-PM
  and GSCA, with `.disattenuate = TRUE`): the loadings taken from lavaan
  were not standardized and were too small by the factor sqrt((n - 1) /
  n). As a consequence, reliabilities were too small by the factor
  (n - 1) / n (e.g., the reliability of a single-indicator construct was
  below 1), and disattenuated construct correlations and path
  coefficients were slightly too large. Weights are unaffected. Thanks
  to M-Colley for this contribution
  ([\#664](https://github.com/FloSchuberth/cSEM/issues/664)).

- Fix:
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  with `.handle_inadmissibles = "replace"` advanced the progress bar for
  repeated permutation runs, which caused warnings from progressr. In
  addition, `.R_permutation` larger than 10,000 always failed with “Not
  enough admissible result”.
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  now stops only if more than `10 * .R_permutation` permutation runs are
  inadmissible. Results are not affected otherwise.

- Fix:
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  with `.handle_inadmissibles = "replace"` advanced the progress bar for
  repeated runs, which caused warnings from progressr. Inadmissible runs
  no longer advance it. In addition,
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  now stops if more than `10 * .R` runs are inadmissible instead of
  running indefinitely. Results are not affected.

- Fix bug in
  [`infer()`](https://floschuberth.github.io/cSEM/reference/infer.md)
  with `.quantity = "CI_bca"`: the acceleration of the BCa interval was
  computed from the bootstrap estimates instead of jackknife estimates
  (Efron 1987; DiCiccio and Efron 1996), since the jackknife results
  were appended after the existing bootstrap results and never used. As
  a consequence, the acceleration shrank with the number of bootstrap
  runs and the BCa interval was close to the BC interval for large `.R`.
  The jackknife now computes the same quantities as the original
  resampling, including `.user_funs` and the arguments passed to them
  via `...`, and uses the same `.handle_inadmissibles` and
  `.sign_change_option`. For this purpose,
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md)
  stores `.user_funs` and their arguments in `$Information_resample`. In
  addition, the BCa interval no longer returns `NaN` for quantities that
  are constant across resamples, e.g., the HTMT matrix returned by
  `calculateHTMT(.inference = "bootstrap", .ci = "CI_bca")`. Non-finite
  jackknife estimates (e.g., an HTMT2 that cannot be computed) are
  ignored with a warning. BCa intervals therefore differ from earlier
  versions. Thanks to M-Colley for this contribution
  ([\#652](https://github.com/FloSchuberth/cSEM/issues/652)).

- Fix:
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  with `.approach_mgd = "CI_para"` alone returned `NA` for the bootstrap
  seed, the number of bootstrap runs and the number of admissible
  results, and [`print()`](https://rdrr.io/r/base/print.html) showed
  `NA` as well. The test decisions were not affected. The help page now
  names the approach `"CI_para"` instead of `"CI_param"`, which
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  did not accept. Thanks to M-Colley for this contribution
  ([\#672](https://github.com/FloSchuberth/cSEM/issues/672)).

- Fix bug in [`print()`](https://rdrr.io/r/base/print.html) for the
  output of
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md):
  it stopped with an error for models with fewer than two constructs
  modeled as common factors. It now states that the HTMT and HTMT2 could
  not be computed instead. In this case,
  [`exportToExcel()`](https://floschuberth.github.io/cSEM/reference/exportToExcel.md)
  now writes `NA` to the HTMT and HTMT2 sheets, as intended. Thanks to
  M-Colley for this contribution
  ([\#674](https://github.com/FloSchuberth/cSEM/issues/674)).

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html) with
  ordinal indicators if a category does not occur in the training data,
  e.g., in a cross-validation fold. The thresholds were taken from the
  last correlation computed for an indicator. Polyserial correlations
  gave two equal thresholds or a threshold of `-Inf`, so
  [`predict()`](https://rdrr.io/r/stats/predict.html) failed with
  `inequality a < b not fulfilled`. Polychoric correlations dropped the
  empty category, so test observations were assigned to the interval of
  the next category, or
  [`predict()`](https://rdrr.io/r/stats/predict.html) stopped with “The
  test dataset contains more categories than the train dataset”. The
  thresholds are now computed once per indicator from its category
  frequencies and keep empty categories, including the last one. In
  addition, [`predict()`](https://rdrr.io/r/stats/predict.html) no
  longer predicts category 0 or K + 1 for scores outside \[-4, 4\], and
  `.approach_score_target = "mode"` and
  `.approach_score_benchmark = "mode"` now return the correct category
  if a category is empty. Estimates are not affected.
  `$Information$Threshold_parameter_estimates` and predictions differ
  from earlier versions only if a category is empty or a score is
  outside \[-4, 4\]. Thanks to M-Colley for this contribution
  ([\#506](https://github.com/FloSchuberth/cSEM/issues/506),
  [\#654](https://github.com/FloSchuberth/cSEM/issues/654)).

- Fix bug in
  [`calculateRelativeGoF()`](https://floschuberth.github.io/cSEM/reference/calculateRelativeGoF.md):
  the outer model term averaged `loading^2 / eigenvalue` over all
  indicators instead of averaging the sum of squared loadings divided by
  the largest eigenvalue over constructs (Tenenhaus et al. 2004, Eq. 3).
  Values were too small by the factor sqrt(Q/P), with Q the number of
  constructs with more than one indicator and P their number of
  indicators. The function now also returns a real instead of a complex
  number and reproduces the relative GoF of Henseler and Sarstedt
  (2013). It warns if constructs modeled as common factors are
  disattenuated, since the index can then exceed 1. Results therefore
  differ from earlier versions. Thanks to M-Colley for this contribution
  ([\#649](https://github.com/FloSchuberth/cSEM/issues/649)).

- Fix bug in
  [`calculateDf()`](https://floschuberth.github.io/cSEM/reference/calculateDf.md)
  and
  [`calculateCN()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  for multi-group results: `.null_model` and `.alpha` were not passed on
  to the groups, so both functions returned the values for the default
  arguments without a warning. Results of direct calls with non-default
  arguments therefore differ from earlier versions.
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  is not affected. Thanks to M-Colley for this contribution
  ([\#648](https://github.com/FloSchuberth/cSEM/issues/648)).

- Fix bug in
  [`calculateGFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  for `.type_gfi = "ML"` (the default) and `"GLS"`: the traces in the
  GFI were computed as `trace(t(A) %*% A)` instead of `trace(A %*% A)`.
  Since `A` is not symmetric, the two differ. The GFI is now computed as
  in Mulaik et al. (1989) for ML and Tanaka and Huba (1985) for GLS.
  This also affects the GFI reported by
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  and
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  with `.fit_measures = TRUE`. GFI values for `"ML"` and `"GLS"`
  therefore differ from earlier versions. For example, the GFI of the
  model in the README changes from 0.728 to 0.813. `.type_gfi = "ULS"`
  is not affected. Thanks to M-Colley for this contribution
  ([\#646](https://github.com/FloSchuberth/cSEM/issues/646)).

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html): the
  `lm` benchmark regressed the endogenous indicators on the exogenous
  indicators without an intercept. For data that are not centered,
  benchmark predictions, residuals, RMSE and MAE were wrong, which
  typically made the benchmark look worse than the target model. The
  regression now includes an intercept and matches
  [`lm()`](https://rdrr.io/r/stats/lm.html). Q2_predict is not affected.
  Results for `.benchmark = "lm"` (the default) will therefore differ
  from earlier versions. Thanks to M-Colley for this contribution
  ([\#651](https://github.com/FloSchuberth/cSEM/issues/651)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md) with
  `.approach_weights = "GENVAR"` or `"SSQCORR"`: both criteria were
  evaluated on the sum of all composite correlations instead of the
  composite correlation matrix. As a consequence, `"GENVAR"` returned
  the `"SUMCORR"` solution, and `"SSQCORR"` minimized the absolute sum
  of the composite correlations. Both criteria are now optimized as
  defined by Kettenring (1971). Estimates obtained with `"GENVAR"` and
  `"SSQCORR"` differ from earlier versions. Thanks to M-Colley for this
  contribution
  ([\#650](https://github.com/FloSchuberth/cSEM/issues/650)).

- The signs of the weights obtained by Kettenring’s approaches
  (`"SUMCORR"`, `"MAXVAR"`, `"SSQCORR"`, `"MINVAR"`, `"GENVAR"`) are now
  determined. For `"SUMCORR"`, the sum of all composite loadings is
  positive. For the other approaches, the sum of the composite loadings
  of each block is positive. Previously, the signs were arbitrary. Signs
  of weights and loadings can therefore differ from earlier versions.

- Fix bug in [`predict()`](https://rdrr.io/r/stats/predict.html) for
  multi-group models: only `.benchmark`, `.cv_folds`,
  `.handle_inadmissibles`, `.r` and `.test_data` were passed on to the
  groups. All other arguments, including `.seed`, `.approach_predict`
  and `.disattenuate`, were silently replaced by their defaults. Results
  for multi-group models can therefore differ from earlier versions.

- [`predict()`](https://rdrr.io/r/stats/predict.html) is now an S3
  method for [`stats::predict()`](https://rdrr.io/r/stats/predict.html)
  ([`predict.cSEMResults()`](https://floschuberth.github.io/cSEM/reference/predict.cSEMResults.md))
  instead of a separate exported function. Previously, attaching cSEM
  masked [`stats::predict()`](https://rdrr.io/r/stats/predict.html), so
  [`predict()`](https://rdrr.io/r/stats/predict.html) failed for other
  model classes such as `lm`. The first argument is renamed from
  `.object` to `object`. `predict(.object = res)` still works but is
  deprecated. [`cSEM::predict()`](https://rdrr.io/r/stats/predict.html)
  no longer exists; use
  [`predict()`](https://rdrr.io/r/stats/predict.html) instead. Thanks to
  stolucc for reporting this issue and proposing a fix, and to M-Colley
  for this contribution
  ([\#643](https://github.com/FloSchuberth/cSEM/issues/643),
  [\#645](https://github.com/FloSchuberth/cSEM/issues/645)).

- Fix bug in
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md): PCA
  weights, i.e., `.approach_weights = "PCA"` or `"PCA"` as a mode in
  `.PLS_modes`, failed with an error if a construct had a single
  indicator, because
  [`psych::principal()`](https://rdrr.io/pkg/psych/man/principal.html)
  does not accept a 1 x 1 correlation matrix. PCA weights are now
  computed directly from the eigendecomposition of the indicator
  correlation matrix of each block: the weights are the first
  eigenvector divided by the square root of the largest eigenvalue, with
  the sign chosen such that the weights sum to a positive value.
  Constructs with a single indicator obtain a weight of 1. Weights of
  constructs with more than one indicator are unchanged. Thanks to
  stolucc for reporting this issue
  ([\#642](https://github.com/FloSchuberth/cSEM/issues/642)).

- Fix bug in `print.assess()`: RMS_theta_mi returned RMS_theta

- Fix bug in
  [`resamplecSEMResults()`](https://floschuberth.github.io/cSEM/reference/resamplecSEMResults.md):
  `.sign_change_option = "individual"` did not work. The internal helper
  `reverseSign()` started from an empty list instead of the resampled
  estimates, so resampling failed with an error as soon as a sign
  differed from the original estimate (for second-order models in every
  resample). In addition, total and indirect effects were flipped
  according to the sign pattern of the weights instead of their own.
  Each parameter whose sign differs from the original estimate is now
  multiplied by -1, and all other estimates are kept unchanged.
  Bootstrap results obtained with `.sign_change_option = "individual"`
  will therefore differ from those of earlier versions.

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md)
  now stops if categorical indicators are involved, i.e., if polychoric
  or polyserial correlations are used (e.g., OrdPLS). The weights then
  refer to the latent response variables underlying the categorical
  indicators, so composite scores based on the observed indicators are
  not meaningful.

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md)
  now checks `.R` and `.approach_p_adjust` before the permutation runs
  start.

- Fix bug in
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md):
  the Step 2 composite scores are now computed from the standardized
  pooled indicators. Previously, the test statistic c and its p-value
  depended on the units of the indicators, although the weights did not.
  Results change for data that are not standardized. Thanks to
  bashar-al-aghao for reporting this issue.

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md):
  p-values are now computed with the correction of Phipson and Smyth
  (2010), as in
  [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md),
  so they never equal 0. Step 3 p-values are computed from the
  equal-tailed permutation distribution, which corresponds to the
  percentile interval used by Henseler et al. (2016). P-values therefore
  differ slightly from previous versions.

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md)
  regains an `.alpha` argument (default 0.05) to set the significance
  level(s). It had been removed in cSEM 0.3.0
  ([\#393](https://github.com/FloSchuberth/cSEM/issues/393)). `.alpha`
  does not affect the test statistics or p-values. For each level,
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md)
  returns the lower quantile of the Step 2 permutation distribution
  (`Critical_value`), the Step 3 percentile intervals
  (`Permutation_interval`), and the test decisions (`Decision`).
  Quantiles and intervals are computed as order statistics, so they
  agree with the unadjusted p-values. The print method shows the
  quantiles.

- Fix bug in
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md):
  with three or more groups, Step 3 results could be printed under the
  wrong group pair, and with ten or more groups Step 2 p-values could be
  assigned to the wrong pair.

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md):
  `.R` larger than 10,000 no longer causes an error. A warning is issued
  when more than two groups are compared without p-value adjustment and
  when the pooled estimation in Step 3 is inadmissible. An informative
  error is returned if all permutation runs are inadmissible.

## cSEM 0.7.1

CRAN release: 2026-09-08

- Fix bug in calculating the moments used to estimate non-linear models.

- Fix bug in testMICOM(). Thanks to manzi0 for this contribution!

- Fix issue with setting a seed in non-interactive session. Thanks to
  Kjell S. Slupphaug and Jason Berger for their contribution.

- Fix bug in PLS-PM estimation of non-linear models involving
  second-order constructs. Thanks to Kjell S. Slupphaug for this
  contribution.

- Fix smaller issue in the print function for
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md).

- Replace helper function from the matrixcalc package. Thanks to
  Kjell S. Slupphaug for this contribution.

- Replace the polycor package by a more efficient implementation to
  calculate polychoric/polyserial correlations. Thanks to Kjell S.
  Slupphaug who contributed this implementation.

- Adjust p-value calculation in testMGD in case of permutation-based
  tests to prevent that p-values can be exactly 0. Thanks to Michael

- Fix bug in BasicCIResample(). Thanks to Michael.

- Implement AGAS-PLS. Thanks to Gloria Pietropolli

- Update R dependency (R\>= 4.1.0)

## cSEM 0.6.1

CRAN release: 2025-05-16

- fix issue in the
  [`fit()`](https://floschuberth.github.io/cSEM/reference/fit.md)
  function to avoid partial matching. Thanks to Kss2k for this
  contribution
  ([\#558](https://github.com/FloSchuberth/cSEM/issues/558))

- Adjust description file, i.e., NeedsCompilation: no

## cSEM 0.6.0 (2025-02-24)

CRAN release: 2025-02-25

- Implement [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  function which visualizes cSEM models. Thanks to Nguyen Huu Phuc for
  this contribution
  ([\#430](https://github.com/FloSchuberth/cSEM/issues/430)).

- Bug fix in the predict function when the model contains only a single
  categorical indicator.

- Bug fix in case of a second-order composite that is formed by one
  common factor.

- Implement `calculateRelativeGoF`. Now the relative GoF can be
  obtained.

- Bug fix in `calculateGoF`. Now single-indicator constructs are
  excluded. Thanks to Mehmet Mehmetoglu and Sergio Venturini.

- Bug fix in
  [`calculateEffects()`](https://floschuberth.github.io/cSEM/reference/calculateEffects.md).
  Now it is distinguished between recursive and non-recursive models.
  For recursive models rounding is no longer necessary.

- Bug fix in
  [`calculateReliabilities()`](https://floschuberth.github.io/cSEM/reference/calculateReliabilities.md).
  Now correction for attenuation is correctly done for PLS-PM Mode B.

## cSEM 0.5.0 (2022-05-09)

CRAN release: 2022-11-24

- Bug fix in
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md).
  Now the saturated argument is passed to the discrepancy/fit measures.

- Bug fix in `.resampleData()` when crossvalidation is used. Empty
  datasets are not possible anymore.

- Implemented several other prediction metrics.

- Bug fix: Revision of the predict metrics in the `predict` function.

- Update the .eval_plan argument since the multiprocess argument of the
  future package is deprecated. Now multisession or multicore need to be
  used. Note multicore does not work on Windows machines.

- Bug fix: Calculation of the R2 and adjR2 in the print function of the
  assess function

- Revise the description of the two-stage approach in the csem help file
  ([\#418](https://github.com/FloSchuberth/cSEM/issues/418))

- Bug fix: fix print method for
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  when disattenuate is set to TRUE internally. Now disattenuate as
  treated in csem is reported and not the value provided by the user.
  ([\#419](https://github.com/FloSchuberth/cSEM/issues/419))

- Use singular value decomposition in GSCAm to deal with large datasets
  ([\#444](https://github.com/FloSchuberth/cSEM/issues/444))

- Bug fix: GSCAm (i.e., `.approach_weights = "GSCA"` with constructs
  modeled as common factors) no longer fails when a single indicator
  construct is supplied
  ([\#441](https://github.com/FloSchuberth/cSEM/issues/441))

- The default value for argument `.r` (the number of repetitions) of
  [`predict()`](https://rdrr.io/r/stats/predict.html) was changed from
  10 to 1 since more than one repetition is hardly ever necessary.

- [`predict()`](https://rdrr.io/r/stats/predict.html) is now able to
  predict categorical indicators (a procedure known as OrdPLScPredict).
  [`predict()`](https://rdrr.io/r/stats/predict.html) therefore gains a
  number of new arguments, namely: `.approach_score_target`,
  `.sim_points`, `.treat_as_continuous`, and
  `.approach_score_benchmark`.

- Removed argument `.verbose` from
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  as it did not have any effect
  ([\#445](https://github.com/FloSchuberth/cSEM/issues/445)).

- Bug fix: GSCAm (i.e., `.approach_weights = "GSCA"` with constructs
  modeled as common factors) no longer fails when a single indicator
  construct is supplied
  ([\#441](https://github.com/FloSchuberth/cSEM/issues/441))

- Bug fix: [`predict()`](https://rdrr.io/r/stats/predict.html) no longer
  fails when LOOCV is used
  ([\#337](https://github.com/FloSchuberth/cSEM/issues/337))

- Bug fix: fix print method for
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  when resampling with constant values (weights or loadings) is
  conducted. The standard error, t-value, p-value and CI are properly
  set to `NA` now.
  ([\#433](https://github.com/FloSchuberth/cSEM/issues/433))

- `postestimate_test_CVPAT()`: Perform a Cross-Validated Predictive
  Ability Test (CVPAT) to compare the predictive performance of two
  models ([\#455](https://github.com/FloSchuberth/cSEM/issues/455))

- [`predict()`](https://rdrr.io/r/stats/predict.html) is now able to
  perform predictions either based on the earliest antecedents, i.e.,
  the values of the indicators associated to exogenous constructs or
  based on the direct antecedents, i.e., based on the values or
  predictions associated to the direct antecedents (3485)

- [`predict()`](https://rdrr.io/r/stats/predict.html) a variety of
  prediction metrics are added

## cSEM 0.4.0 (2021-04-20)

CRAN release: 2021-04-19

#### Major changes

- New function
  [`exportToExcel()`](https://floschuberth.github.io/cSEM/reference/exportToExcel.md).
  The function conveniently exports the results from
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  and
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md)
  to an .xlsx file.

#### Bug fixes

- Critical bug fix: `calculateVifModeB()` did not calculate the VIFs for
  modeB constructs correctly because of a bug in the calculation of the
  R^2. PLEASE REVIEW YOUR CALCULATIONS in cSEM version \< 0.3.1:9000!
  (thanks to [@Benjamin](https://github.com/Benjamin) Liengaard for
  pointing it out).

- Bug fix: [`predict()`](https://rdrr.io/r/stats/predict.html) no longer
  silently returns empty predictions when `.test_data` does not contain
  rownames.

- Bug fix: calculation of the MSE in `modelSelectionCriteria()` resulted
  in a vector of incorrect length. In some cases this affected the
  computation of “GM” and “Mallows_cp”.

## cSEM 0.3.1 (2021-02-14)

CRAN release: 2021-02-14

- Bug fix:
  [`summarize()`](https://floschuberth.github.io/cSEM/reference/summarize.md)
  no longer fails when `.object` is a of class `cSEMResults_2ndorder`
  and contains no indirect effects.

- Add argument `type_htmt` to
  [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md).
  `type_htmt = "htmt2"` calculates a consistent estimator for congeneric
  measurement models.

## cSEM 0.3.0 (2020-12-10)

CRAN release: 2020-10-12

- Add lifecylce badges to postestimation
  functions.([\#376](https://github.com/FloSchuberth/cSEM/issues/376))

- Some arguments accepted by
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)’s
  `...` argument had not been documented properly. This has been fixed.
  See `args_assess_dotdotdot` for a complete list of available
  arguments.

- [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md)
  now allows users to chose the type of confidence interval to use when
  computing the critical (1-alpha)% quantile of the HTMT values
  ([\#379](https://github.com/FloSchuberth/cSEM/issues/379))

- [`testMGD()`](https://floschuberth.github.io/cSEM/reference/testMGD.md)
  gains a new `.output_type` argument. By default
  (`.output_type = "structured"`), the standard output is returned. If
  `.output_type = "structured"`, however, a tibble (data frame)
  summarizing the test decisions in a user-friendly way is returned.
  ([\#398](https://github.com/FloSchuberth/cSEM/issues/398))

- Remove warning from
  [`fit()`](https://floschuberth.github.io/cSEM/reference/fit.md) when
  polychoric or polyserial indicator correlation is used during
  estimation. ([\#413](https://github.com/FloSchuberth/cSEM/issues/413))

- [`print.cSEMAssess()`](https://floschuberth.github.io/cSEM/reference/print.cSEMAssess.md)
  no longer prints zero for VIF values of constructs that are not part
  of a particular structural equation.

- [`print.cSEMAssess()`](https://floschuberth.github.io/cSEM/reference/print.cSEMAssess.md)
  now prints the results of
  [`calculateVIFModeB()`](https://floschuberth.github.io/cSEM/reference/calculateVIFModeB.md).
  This had been missing in previous releases.
  ([\#384](https://github.com/FloSchuberth/cSEM/issues/384))

- Breaking:
  [`calculateVIFModeB()`](https://floschuberth.github.io/cSEM/reference/calculateVIFModeB.md)
  now returns a matrix with the dependent construct in the rows and the
  VIFs for the coresponding weights in the columns. Previously, the
  output was a list.

- Add model selection criteria. See the
  [`calculateModelSelectionCriteria()`](https://floschuberth.github.io/cSEM/reference/calculateModelSelectionCriteria.md)
  function for details. As usual, all criteria are available via
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md).
  ([\#412](https://github.com/FloSchuberth/cSEM/issues/412))

- Combine functions for surface, floodlight and simple effects analysis
  in the
  [`doNonlinearEffectsAnalysis()`](https://floschuberth.github.io/cSEM/reference/doNonlinearEffectsAnalysis.md)
  function; Breaking: functions `doFloodlightAnalysis()` and
  `doSurfaceAnalysis()` have been removed!

- Progress bars are now supported for every function that does
  resampling. Progress bars are fully customizable via the `progressr`
  framework created by

  1.  Note: to suppress the progress bar use
      `progressr::handlers("void")` and then run your csem commands.
      ([\#359](https://github.com/FloSchuberth/cSEM/issues/359))

- Fix bug in the computation of the Bc and Bca interval. Computation
  failed for models that had no indirect effects.

- List element “reliability” of
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  is changed to “Reliability” to be consistent with the naming scheme of
  the other list elements.

- [`infer()`](https://floschuberth.github.io/cSEM/reference/infer.md)
  automatically computes bootstrap resamples now by default if `.object`
  does not have class `cSEMResults_resampled` already.
  ([\#389](https://github.com/FloSchuberth/cSEM/issues/389))

- Remove `.alpha` argument from
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md).
  The argument is no longer required as decisions are made via (possibly
  adjusted) p-values.
  ([\#393](https://github.com/FloSchuberth/cSEM/issues/393))

- Add checks to plot methods for
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  `doFloodlightAnalysis`, and, `doFloodlightAnalysis`.

- Several documentation updates and typo corrections.

- The Fornell-Larcker criterion is now computed by its own function
  [`calculateFLCriterion()`](https://floschuberth.github.io/cSEM/reference/calculateFLCriterion.md).
  Previously, it was only available via
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md).
  ([\#387](https://github.com/FloSchuberth/cSEM/issues/387))

- Implement importance-performance matrix analysis via
  [`doIPMA()`](https://floschuberth.github.io/cSEM/reference/doIPMA.md).
  A corresponding plot method is also available.

## cSEM 0.2.0 (30.03.2020)

CRAN release: 2020-03-29

### Major changes

- [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md)
  gains the `.approach_p_adjust` argument. The argument takes a single
  character string or a vector of character strings naming the p-value
  adjustment for multiple comparisons.
  ([\#138](https://github.com/FloSchuberth/cSEM/issues/138))

- Review
  [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md).
  1.) Add inference; 2) fix wrong handling of single-indicator
  constructs
  ([\#351](https://github.com/FloSchuberth/cSEM/issues/351)); 3) Remove
  warning produced by
  [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md)
  when the estimated model contains less than 2 common factors.
  ([\#325](https://github.com/FloSchuberth/cSEM/issues/325))

- Breaking: Rename argument in `doFloodlightAnalysis()`.
  ([\#343](https://github.com/FloSchuberth/cSEM/issues/343))

- New function `doSurfaceAnalysis()`. See
  `?doSurfaceAnalysis()`([\#349](https://github.com/FloSchuberth/cSEM/issues/349))

- Implement degrees of freedom calculation for second-order constructs.

- Add new function
  [`getConstructScores()`](https://floschuberth.github.io/cSEM/reference/getConstructScores.md).
  The function returns the standardized or unstandardized construct
  scores. Requires a `cSEMResults` object as input.
  ([\#340](https://github.com/FloSchuberth/cSEM/issues/340))

- Fix bug in `doFloodlightAnalysis()`. There was an internal bug.
  Earlier versions returned the wrong direct effect. If you have used
  `doFloodlightAnalysis()` from cSEM v. 0.1.0 results are likely wrong.

- Export plot method for `cSEMFloodlight` objects.

- Allow users to specify a lavaan model without a structural model. Now,
  users can specify a model with several measurement equations (via `<~`
  or `=~`) but no structural equations. Instead the correlations between
  all! constructs must be given. Failing to do so causes an error.

#### New example data

- Add indicator correlation matrix for a modified version of
  Summers (1965) model. See
  [`?Sigma_Summers_composites`](https://floschuberth.github.io/cSEM/reference/Sigma_Summers_composites.md)

- Add example data sets used in Henseler (2020). See
  [`?BergamiBagozzi2000`](https://floschuberth.github.io/cSEM/reference/BergamiBagozzi2000.md),
  [`?ITFlex`](https://floschuberth.github.io/cSEM/reference/ITFlex.md),
  [`?LancelotMiltgenetal2016`](https://floschuberth.github.io/cSEM/reference/LancelotMiltgenetal2016.md),
  [`?Russett`](https://floschuberth.github.io/cSEM/reference/Russett.md),
  [`?Switching`](https://floschuberth.github.io/cSEM/reference/Switching.md),
  and
  [`?Yooetal2000`](https://floschuberth.github.io/cSEM/reference/Yooetal2000.md).

#### assess()

- Update documentation and vignettes

- The following functions called by
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  are now exported and support all of cSEM’s native classes
  ([\#357](https://github.com/FloSchuberth/cSEM/issues/357),
  [\#369](https://github.com/FloSchuberth/cSEM/issues/369)):

  - [`calculateAVE()`](https://floschuberth.github.io/cSEM/reference/calculateAVE.md)
  - [`calculateDf()`](https://floschuberth.github.io/cSEM/reference/calculateDf.md)
  - [`calculateGoF()`](https://floschuberth.github.io/cSEM/reference/calculateGoF.md)
  - [`calculateHTMT()`](https://floschuberth.github.io/cSEM/reference/calculateHTMT.md)
    (does not support models containing second-order constructs)
  - [`calculateRhoT()`](https://floschuberth.github.io/cSEM/reference/reliability.md)
  - [`calculateRhoT()`](https://floschuberth.github.io/cSEM/reference/reliability.md)
  - [`calculatef2()`](https://floschuberth.github.io/cSEM/reference/calculatef2.md)
  - [`calculateDML()`](https://floschuberth.github.io/cSEM/reference/distance_measures.md)
  - [`calculateDG()`](https://floschuberth.github.io/cSEM/reference/distance_measures.md)
  - [`calculateDL()`](https://floschuberth.github.io/cSEM/reference/distance_measures.md)
  - [`calculateChiSquare()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateChiSquareDf()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateGFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateNFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateNNFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateIFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateCFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateSRMR()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateRMSEA()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateRMSTheta()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md)
  - [`calculateVIFModeB()`](https://floschuberth.github.io/cSEM/reference/calculateVIFModeB.md)

- [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  now supports all of cSEM’s native classes.
  ([\#323](https://github.com/FloSchuberth/cSEM/issues/323))

- [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  now also computes and prints the total and indirect effects for each
  variable as they are often used for model assessment and may thus be
  considered a quality criteria. In addition, the variance accounted for
  (VAF) is computed and printed as well.
  ([\#335](https://github.com/FloSchuberth/cSEM/issues/335))

- Breaking: change the name of the the quality criterion “effect size
  (f2)” from `esize` to `f2` and the corresponding function from
  `calculateEffectSize()` to
  [`calculatef2()`](https://floschuberth.github.io/cSEM/reference/calculatef2.md)as
  this is more common.
  ([\#336](https://github.com/FloSchuberth/cSEM/issues/336))

- Add the Chi_square statistic and the Chi_square statistic divided by
  its degrees of freedom to the list of fit indices. See:
  `?calculateChiSquare()` and `?calculateChiSquareDf()`

- Fix bug in
  [`calculatef2()`](https://floschuberth.github.io/cSEM/reference/calculatef2.md)/[`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  when one of the equations of the structural model has only one
  explanatory variable.

- Fix bug related to dotdotdot arguments incorrectly passed to functions
  supplied to `.user_funs` when resampling. Add additional example to
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  illustrating the use of the `.user_funs` arguments when given multiple
  functions. ([\#334](https://github.com/FloSchuberth/cSEM/issues/334))

- Remove warning produced when printing a `cSEMAssess` object based on a
  model containing only constructs modeled as composites.

#### predict()

- Update documentation for
  [`predict()`](https://rdrr.io/r/stats/predict.html).

- Integrate and document `cSEMPredict` method for generic function
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). Now users
  may call [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on
  an object created by
  [`predict()`](https://rdrr.io/r/stats/predict.html).
  ([\#337](https://github.com/FloSchuberth/cSEM/issues/337))

- Add the density of the residuals as plot to
  [`plot.cSEMPredict()`](https://floschuberth.github.io/cSEM/reference/plot.cSEMPredict.md).
  ([\#337](https://github.com/FloSchuberth/cSEM/issues/337))

- Remove argument `.only_common_factors` for postestimation function
  [`predict()`](https://rdrr.io/r/stats/predict.html). Now
  [`predict()`](https://rdrr.io/r/stats/predict.html) returns
  predictions for composite models as well. This will break existing
  code that uses `predict(..., .only_common_factors = ...)`. You will
  get an `unused argument (.only_common_factors = FALSE)` error. Simply
  remove the argument to fix it.
  ([\#330](https://github.com/FloSchuberth/cSEM/issues/330))

- Fixed error in [`predict()`](https://rdrr.io/r/stats/predict.html)
  when the dataset used to obtain `.object` contained a character
  column. ([\#345](https://github.com/FloSchuberth/cSEM/issues/345))

#### Experimental features

- Add `.fit_measures` argument to
  [`testOMF()`](https://floschuberth.github.io/cSEM/reference/testOMF.md).
  Now other fit measures such as the RMSEA or the GFI can be used as the
  test statistic. This is a rather experimental feature and may be
  removed in future versions.

### Minor changes and bug fixes

- Using `.approach_weights = "GSCA"` for models containing nonlinear
  terms gives a more meaningful error message.
  ([\#342](https://github.com/FloSchuberth/cSEM/issues/342))

- [`print.cSEMTestMICOM()`](https://floschuberth.github.io/cSEM/reference/print.cSEMTestMICOM.md)
  no longer prints the decision but additional bootstrap information.
  (in parts: [\#339](https://github.com/FloSchuberth/cSEM/issues/339))

- If the weighting scheme is `"PLS-PM"` and `.disattenuate = TRUE`,
  dissatenuation is longer applied to constructs using modes other than
  “modeA”” or “modeB”.
  ([\#352](https://github.com/FloSchuberth/cSEM/issues/352))

- Model-implied indicator correlation matrix for non-recursive models
  should now be calculated correctly.
  ([\#264](https://github.com/FloSchuberth/cSEM/issues/264))

- [`calculatef2()`](https://floschuberth.github.io/cSEM/reference/calculatef2.md)
  gives an error when the path model estimator is not “OLS”.
  ([\#360](https://github.com/FloSchuberth/cSEM/issues/360),
  [\#370](https://github.com/FloSchuberth/cSEM/issues/370))

- Add `.type` argument to
  [`calculateGFI()`](https://floschuberth.github.io/cSEM/reference/fit_measures.md).
  Now GFI based on the ML and ULS fitting function can be computed.
  ([\#371](https://github.com/FloSchuberth/cSEM/issues/371))

- [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md)
  gives a meaningful error when the structural model contains only
  second-order constructs
  ([\#366](https://github.com/FloSchuberth/cSEM/issues/366))

- Fix bug in
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md).
  Function produced an error if the data set provided contained more
  columns than indicators used in the model used for
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md).
  ([\#355](https://github.com/FloSchuberth/cSEM/issues/355))

- Fix bug in
  [`testMICOM()`](https://floschuberth.github.io/cSEM/reference/testMICOM.md).
  Function produced an error if the data set provided contained an
  id-column even if the id-column was correctly supplied to
  [`csem()`](https://floschuberth.github.io/cSEM/reference/csem.md).
  ([\#344](https://github.com/FloSchuberth/cSEM/issues/344),
  [\#338](https://github.com/FloSchuberth/cSEM/issues/338))

- When calculating the HTMT via
  [`assess()`](https://floschuberth.github.io/cSEM/reference/assess.md)
  the geometric mean of the average monotrait−heteromethod correlation
  construct eta_i with the average monotrait−heteromethod correlation of
  other constructs can be negative. NaNs produced are produced in this
  case and the HTMT was not printed. Added a warning and forced printing
  the NaNs as well.
  ([\#346](https://github.com/FloSchuberth/cSEM/issues/346))

- Add CITATION file
  ([\#331](https://github.com/FloSchuberth/cSEM/issues/331))

- Add informative error message if `.data` contains missing values.

- Update vignettes `csem-notation`

## Initial release: cSEM 0.1.0 (07.01.2020)

CRAN release: 2020-01-13
