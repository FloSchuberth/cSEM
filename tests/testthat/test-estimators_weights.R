
# GSCA, GSCAM and IGSCA ------------------------------------------------------------------

## Model Specification and Load Data ---------------------------------------
tutorial_igsca_model <- "
# Composite Model
NetworkingBehavior <~ Behavior1 + Behavior2 + Behavior3 + Behavior5 + Behavior7 + Behavior8 + Behavior9
Numberofjobinterviews <~ Interview1 + Interview2
Numberofjoboffers <~ Offer1 + Offer2

# Reflective Measurement Model
HonestyHumility =~ Honesty1 + Honesty2 + Honesty3 + Honesty4 + Honesty5 + Honesty6 + Honesty7 + Honesty8 + Honesty9 + Honesty10
Emotionality =~ Emotion1 + Emotion2 + Emotion3 + Emotion4 + Emotion5 + Emotion6 + Emotion8 + Emotion10
Extraversion =~ Extraver2 + Extraver3 + Extraver4 + Extraver5 + Extraver6 + Extraver7 + Extraver8 + Extraver9 + Extraver10
Agreeableness =~ Agreeable1 + Agreeable3 + Agreeable4 + Agreeable5 + Agreeable7 + Agreeable8 + Agreeable9 + Agreeable10
Conscientiousness =~ Conscientious1 + Conscientious3 + Conscientious4 + Conscientious6 + Conscientious7 + Conscientious8 + Conscientious9 + Conscientious10
OpennesstoExperience =~ Openness1 + Openness2 + Openness3 + Openness5 + Openness7 + Openness8 + Openness9 + Openness10

# Structural Model
NetworkingBehavior ~ HonestyHumility + Emotionality + Extraversion + Agreeableness + Conscientiousness + OpennesstoExperience
Numberofjobinterviews ~ NetworkingBehavior
Numberofjoboffers ~ NetworkingBehavior
"

### Compute and tabulate igsca ----------------------------------------------------
mod <- csem(
  .data = LeDang2022,
  .model = tutorial_igsca_model,
  .approach_weights = "GSCA",
  .dominant_indicators = NULL,
  .tolerance = 0.0001,
  .conv_criterion = "sum_diff_absolute",
  .GSCA_modes = "NCMP",
  .iter_max = 600
)


#### Compute GSCA_M and GSCA for Reference ----------------------------------
gsca_model <- "
# Measurement Model
NetworkingBehavior <~ Behavior1 + Behavior2 + Behavior3 + Behavior5 + Behavior7 + Behavior8 + Behavior9
Numberofjobinterviews <~ Interview1 + Interview2
Numberofjoboffers <~ Offer1 + Offer2
HonestyHumility <~ Honesty1 + Honesty2 + Honesty3 + Honesty4 + Honesty5 + Honesty6 + Honesty7 + Honesty8 + Honesty9 + Honesty10
Emotionality <~ Emotion1 + Emotion2 + Emotion3 + Emotion4 + Emotion5 + Emotion6 + Emotion8 + Emotion10
Extraversion <~ Extraver2 + Extraver3 + Extraver4 + Extraver5 + Extraver6 + Extraver7 + Extraver8 + Extraver9 + Extraver10
Agreeableness <~ Agreeable1 + Agreeable3 + Agreeable4 + Agreeable5 + Agreeable7 + Agreeable8 + Agreeable9 + Agreeable10
Conscientiousness <~ Conscientious1 + Conscientious3 + Conscientious4 + Conscientious6 + Conscientious7 + Conscientious8 + Conscientious9 + Conscientious10
OpennesstoExperience <~ Openness1 + Openness2 + Openness3 + Openness5 + Openness7 + Openness8 + Openness9 + Openness10

# Structural Model
NetworkingBehavior ~ HonestyHumility + Emotionality + Extraversion + Agreeableness + Conscientiousness + OpennesstoExperience
Numberofjobinterviews ~ NetworkingBehavior
Numberofjoboffers ~ NetworkingBehavior
"

gsca_mod <- csem(
  .data = LeDang2022,
  gsca_model,
  .approach_weights = "GSCA",
  .dominant_indicators = NULL,
  .tolerance = 0.0001,
  .conv_criterion = "sum_diff_absolute",
  .GSCA_modes = "NCMP",
  .iter_max = 600
)

test_that("GSCA estimates are nominal", {
  expect_true(all(verify(gsca_mod) == FALSE))
  expect_true(all(gsca_mod$Estimates$Reliabilities == 1))
})

# gsca_mod$Estimates$Loading_estimates |> View()

gsca_m_model <- "
# Measurement Model
NetworkingBehavior =~ Behavior1 + Behavior2 + Behavior3 + Behavior5 + Behavior7 + Behavior8 + Behavior9
Numberofjobinterviews =~ Interview1 + Interview2
Numberofjoboffers =~ Offer1 + Offer2
HonestyHumility =~ Honesty1 + Honesty2 + Honesty3 + Honesty4 + Honesty5 + Honesty6 + Honesty7 + Honesty8 + Honesty9 + Honesty10
Emotionality =~ Emotion1 + Emotion2 + Emotion3 + Emotion4 + Emotion5 + Emotion6 + Emotion8 + Emotion10
Extraversion =~ Extraver2 + Extraver3 + Extraver4 + Extraver5 + Extraver6 + Extraver7 + Extraver8 + Extraver9 + Extraver10
Agreeableness =~ Agreeable1 + Agreeable3 + Agreeable4 + Agreeable5 + Agreeable7 + Agreeable8 + Agreeable9 + Agreeable10
Conscientiousness =~ Conscientious1 + Conscientious3 + Conscientious4 + Conscientious6 + Conscientious7 + Conscientious8 + Conscientious9 + Conscientious10
OpennesstoExperience =~ Openness1 + Openness2 + Openness3 + Openness5 + Openness7 + Openness8 + Openness9 + Openness10

# Structural Model
NetworkingBehavior ~ HonestyHumility + Emotionality + Extraversion + Agreeableness + Conscientiousness + OpennesstoExperience
Numberofjobinterviews ~ NetworkingBehavior
Numberofjoboffers ~ NetworkingBehavior
"

gsca_m_mod <- csem(
  .data = LeDang2022,
  gsca_m_model,
  .approach_weights = "GSCA",
  .dominant_indicators = NULL,
  .tolerance = 0.0001,
  .conv_criterion = "sum_diff_absolute"
)

test_that("GSCA-M estimates are nominal", {
  expect_true(all(verify(gsca_m_mod) == FALSE))
  expect_true(all(gsca_m_mod$Estimates$Reliabilities <= 1))
})

##### .conv_criterion for GSCAM ----------------------------------------------
test_that(".conv_criterion affects GSCAM", {
  HolzingerSwineford1939 <- lavaan::HolzingerSwineford1939

  HS.model_csem <- ' visual  =~ x1 + x2 + x3
                textual =~ x4 + x5 + x6
                speed   =~ x7 + x8 + x9
                visual ~~ textual
                speed ~~ textual
                visual ~~ speed'
  
  sum_diff_absolute_mod <- cSEM::csem(
    .data = HolzingerSwineford1939,
    .model = HS.model_csem,
    .approach_weights = "GSCA",
    .disattenuate = TRUE,
    .conv_criterion = 'sum_diff_absolute'
  )
  
  mean_diff_absolute_mod <- cSEM::csem(
    .data = HolzingerSwineford1939,
    .model = HS.model_csem,
    .approach_weights = "GSCA",
    .disattenuate = TRUE,
    .conv_criterion = 'mean_diff_absolute'
  )
  expect_failure(expect_equal(sum_diff_absolute_mod, mean_diff_absolute_mod))
})

# gsca_m_mod$Estimates$Loading_estimates |> View()

## Parameter Estimates Only on Allowed Parameters -------------------------
test_that("Only specified path-coefficients are non-zero", {
  # Zero path coefficients where expected
  expect_true(all(
    c(mod$Estimate$Path_estimates)[c(mod$Information$Model$structural == 0)] ==
      0
  ))
  # Non-zero path coefficients where expected
  expect_true(all(
    c(mod$Estimate$Path_estimates)[c(mod$Information$Model$structural == 1)] !=
      0
  ))
})

test_that("Only specified loadings are non-zero", {
  # Zero loadings where expected
  expect_true(all(
    c(mod$Estimate$Loading_estimates)[c(
      mod$Information$Model$measurement == 0
    )] ==
      0
  ))
  # Non-zero loadings where expected
  expect_true(all(
    c(mod$Estimate$Loading_estimates)[c(
      mod$Information$Model$measurement == 1
    )] !=
      0
  ))
})

test_that("Only specified weights are non-zero", {
  # Note that we can use `mod$information$Model$measurement` as a substitute because for GSCA,
  # all constructs will always have both weights and loadings.

  # Zero weights where expected
  expect_true(all(
    c(mod$Estimate$Weight_estimates)[c(
      mod$Information$Model$measurement == 0
    )] ==
      0
  ))
  # Non-zero weights where expected
  expect_true(all(
    c(mod$Estimate$Weight_estimates)[c(
      mod$Information$Model$measurement == 1
    )] !=
      0
  ))
})

test_that("Only indicators of common factors have uniqueness scores and unique loadings. And the mean of the unique scores and construct scores is equal to 0", {
  names_cf <- names(mod$Information$Model$construct_type[
    mod$Information$Model$construct_type == "Common factor"
  ])

  names_c <- names(mod$Information$Model$construct_type[
    mod$Information$Model$construct_type == "Composite"
  ])

  indicator_cf <- apply(
    mod$Information$Model$measurement[names_cf, , drop = FALSE],
    2,
    function(col) as.logical(col) |> any()
  )

  indicator_c <- apply(
    mod$Information$Model$measurement[names_c, , drop = FALSE],
    2,
    function(col) as.logical(col) |> any()
  )

  absolute_sum_U <- colSums(abs(mod$Estimate$Unique_scores))

  # Unique Scores and Construct Scores have a mean of 0
  expect_equal(colMeans(mod$Estimates$Unique_scores), rep(0, ncol(mod$Estimates$Unique_scores)), ignore_attr = TRUE)
  expect_equal(colMeans(mod$Estimates$Construct_scores), rep(0, ncol(mod$Estimates$Construct_scores)), ignore_attr = TRUE)

  # Zero uniqueness scores and unique loadings where expected
  expect_true(all(absolute_sum_U[indicator_c] == 0))
  expect_true(all(mod$Estimate$Unique_loading_estimates[indicator_c] == 0))

  # Non-zero uniqueness scores and unique loadings where expected
  expect_false(is.null(mod$Estimate$Unique_scores))
  expect_false(is.null(mod$Estimate$Unique_loading_estimates))
  expect_true(all(absolute_sum_U[indicator_cf] != 0))
  expect_true(all(mod$Estimate$Unique_loading_estimates[indicator_cf] != 0))
})


## Standardized Construct, Unique and Data --------------------------------

test_that("Returned data, construct scores and unique scores are standardized, as opposed to normalized", {
  # This test assumes that the normalization factor is sqrt(n_case - 1)
  # https://github.com/FloSchuberth/cSEM/issues/581

  normalization_factor <- sqrt(nrow(LeDang2022) - 1)

  normed_sd <- 1 / normalization_factor

  cf_indicator_names <- apply(mod$Estimates$Unique_scores, 2, sum) |>
    vapply(function(x) x != 0, TRUE)

  cf_indicator_names <- names(cf_indicator_names)[cf_indicator_names == TRUE]

  standardized_data_scores <- Reduce(
    cbind,
    list(
      mod$Information$Data,
      mod$Estimates$Construct_scores,
      mod$Estimates$Unique_scores[, cf_indicator_names],
      gsca_mod$Estimates$Construct_scores,
      gsca_mod$Information$Data,
      gsca_m_mod$Estimates$Construct_scores,
      gsca_m_mod$Estimates$Unique_scores,
      gsca_m_mod$Information$Data
    )
  ) |>
    apply(2, sd)

  # If everything is standardized then the standard deviation should be closer to 1 than the normed_sd
  expect_true(
    all(
      abs(standardized_data_scores - 1) <
        abs(standardized_data_scores - normed_sd)
    )
  )
})


## Valid Reliabilities ----------------------------------------------------
test_that("Reliabilities are correctly estimated", {
  expect_true(all(mod$Estimates$Reliabilities <= 1))
})

test_that("Model estimation passes standards", {
  # Counter-intuitively, FALSE means that convergence was OK
  expect_true(all(!verify(mod)))
})


## DGP Data ---------------------------------------------------------------
test_that("Tests pass use of lavaan::simulateData", {
  testthat::skip_if_not_installed(c("purrr", "dplyr"))

  #' Build a data frame of expected population values for a single model
  #'
  #' Constructs a reference data frame mapping model terms to their known
  #' population values. Terms are built from the names of the supplied vectors,
  #' so all population value vectors must be named.
  #' 
  #' Written with the help of Claude Opus 4.6.
  #' 
  #' @param mod_name Character. Model identifier for the `mod` column.
  #' @param weights Named list of named numeric vectors. Each element represents
  #'   a composite construct (list name = construct name). Vector names are
  #'   indicator names, values are population weights.
  #'   Example: `list(xi1 = c(x11 = 0.64, x12 = 0.48, x13 = 0.32))`
  #' @param loadings Named list of named numeric vectors. Same structure as
  #'   `weights` but for common factor loadings (uses the `=~` operator).
  #' @param paths Named numeric vector. Names are path terms in `"lhs ~ rhs"`
  #'   format, values are population path coefficients.
  #'   Example: `c("xi2 ~ xi1" = 0.5)`
  #'
  #' @return A data.frame with columns: `mod`, `term`, `pop_value`.
  build_expected_popvalues <- function(
    mod_name,
    weights = NULL,
    loadings = NULL,
    paths = NULL
  ) {
    rows <- list()

    if (!is.null(weights)) {
      for (construct in names(weights)) {
        w <- weights[[construct]]
        stopifnot("weights must be a named vector" = !is.null(names(w)))
        rows <- c(
          rows,
          list(data.frame(
            mod = mod_name,
            term = paste(construct, "<~", names(w)),
            pop_value = unname(w)
          ))
        )
      }
    }

    if (!is.null(loadings)) {
      for (construct in names(loadings)) {
        l <- loadings[[construct]]
        stopifnot("loadings must be a named vector" = !is.null(names(l)))
        rows <- c(
          rows,
          list(data.frame(
            mod = mod_name,
            term = paste(construct, "=~", names(l)),
            pop_value = unname(l)
          ))
        )
      }
    }

    if (!is.null(paths)) {
      stopifnot("paths must be a named vector" = !is.null(names(paths)))
      rows <- c(
        rows,
        list(data.frame(
          mod = mod_name,
          term = names(paths),
          pop_value = unname(paths)
        ))
      )
    }

    return(Reduce(rbind, rows))
  }

  #' Generate expected population values from model name conventions
  #' 
  #'
  #' Parses model names to automatically determine which constructs get weights
  #' vs loadings, and whether they use single or triple indicators.
  #'
  #' Name format: `"{count}[Type]_{count}[Type]"` where the first part maps to
  #' xi1 and the second to xi2.
  #' - count: `"uni"` (1 indicator) or `"tri"` (3 indicators)
  #' 
  #' Written with the help of Claude Opus 4.6.
  #'
  #' @param mod_names Character vector of model names (e.g., `"uniC_triF"`).
  #' @param paths Named numeric vector of path coefficients.
  #' @param tri_weights Named list (`xi1`, `xi2`) of population weight vectors
  #'   for triple-indicator composites.
  #' @param tri_loadings Named list (`xi1`, `xi2`) of population loading vectors
  #'   for triple-indicator factors.
  #' 
  #'
  #' @return A data.frame with columns: `mod`, `term`, `pop_value`.
  make_expected_from_names <- function(
    mod_names,
    paths,
    tri_weights = list(xi1 = xi1_tri_cmp_weights, xi2 = xi2_tri_cmp_weights),
    tri_loadings = list(xi1 = xi1_tri_fct_loadings, xi2 = xi2_tri_fct_loadings)
  ) {
    constructs <- c("xi1", "xi2")

    parse_part <- function(part) {
      n <- nchar(part)
      count <- substr(part, 1, n - 1)
      type <- substr(part, n, n)
      return(list(count = count, type = type))
    }

    configs <- lapply(mod_names, function(mn) {
      parts <- strsplit(mn, "_", fixed = TRUE)[[1]]
      stopifnot(length(parts) == 2)

      cfg <- list(mod_name = mn, paths = paths)

      for (i in seq_along(parts)) {
        parsed <- parse_part(parts[i])
        xi <- constructs[i]
        uni_name <- paste0("x", i, "1")

        if (parsed$type == "C") {
          val <- if (parsed$count == "uni") {
            setNames(1, uni_name)
          } else {
            tri_weights[[xi]]
          }
          cfg$weights <- c(cfg$weights, setNames(list(val), xi))
        } else {
          val <- if (parsed$count == "uni") {
            setNames(1, uni_name)
          } else {
            tri_loadings[[xi]]
          }
          cfg$loadings <- c(cfg$loadings, setNames(list(val), xi))
        }
      }

      return(cfg)
    })

    configs |>
      lapply(\(cfg) do.call(build_expected_popvalues, cfg)) |>
      (\(dfs) Reduce(rbind, dfs))()
  }

  # General Population Values ----------------------------------------------

  # Note: lavaan::simulateData() takes fixed parameter values at face value, so
  # the population models below are written in explicitly standardized form:
  # composites get canonical weights (unit-variance composite), factor
  # indicators get residual variances 1 - lambda^2, exogenous factors get unit
  # variance, and endogenous constructs get residual variance 1 - 0.25. This
  # reproduces the population indicator correlation matrix that cSEM.DGP
  # (which standardizes implicitly) used to generate.

  # These are the actual weights used to construct the population correlation matrix,
  # from which the data is sampled
  Sxi1 <- matrix(c(1, 0.4, -0.3, 0.4, 1, 0.4, -0.3, 0.4, 1), 3, 3)
  w1 <- c(0.4, 0.3, 0.2)

  w1 %*% Sxi1 %*% w1
  # 0.386

  (cmp_canonical_weights <- w1 / c(sqrt(w1 %*% Sxi1 %*% w1)))
  # [1] 0.6438228 0.4828671 0.3219114

  (single_indicator_weight <- .4 / sqrt(.4 %*% 1 %*% .4))
  # 1

  # Character version of the canonical weights used to build the lavaan
  # population model syntax. as.character() keeps ~15 significant digits; the
  # weight recovery test uses the default expect_equal() tolerance, so rounded
  # weights would not do.
  cw <- as.character(cmp_canonical_weights)

  # Composite weight lines shared by the population models below
  xi1_cw_line <- paste0('xi1 <~ ', cw[1], '*x11 + ', cw[2], '*x12 + ', cw[3], '*x13')
  xi2_cw_line <- paste0('xi2 <~ ', cw[1], '*x21 + ', cw[2], '*x22 + ', cw[3], '*x23')

  # Named population vectors for tests
  xi1_tri_cmp_weights <- setNames(cmp_canonical_weights, c("x11", "x12", "x13"))
  xi2_tri_cmp_weights <- setNames(cmp_canonical_weights, c("x21", "x22", "x23"))
  xi1_tri_fct_loadings <- c(x11 = 0.6, x12 = 0.8, x13 = 0.7)
  xi2_tri_fct_loadings <- c(x21 = 0.6, x22 = 0.8, x23 = 0.7)
  path_xi2_xi1 <- c("xi2 ~ xi1" = 0.5)

  # IGSCA ------------------------------------------------------------------

  igsca_pop <- list(
    uniC_uniF = 'xi1 <~ 1*x11

               xi2 =~ 1*x21
               x21 ~~ 0*x21

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2',
    uniC_triF = 'xi1 <~ 1*x11

               xi2=~0.6*x21 + 0.8*x22 + 0.7*x23
               x21 ~~ 0.64*x21
               x22 ~~ 0.36*x22
               x23 ~~ 0.51*x23

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2',
    triC_uniF = paste0(xi1_cw_line, '
               x11~~0.4*x12 + -0.3*x13
               x12~~0.4*x13

               xi2 =~ 1*x21
               x21 ~~ 0*x21

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2'),
    triC_triF = paste0(xi1_cw_line, '
               x11~~0.4*x12 + -0.3*x13
               x12~~0.4*x13

               xi2=~0.6*x21 + 0.8*x22 + 0.7*x23
               x21 ~~ 0.64*x21
               x22 ~~ 0.36*x22
               x23 ~~ 0.51*x23

               xi2 ~ 0.5*xi1
               xi2 ~~ .75*xi2'),
    uniF_uniC = 'xi1 =~ 1*x11
               x11 ~~ 0*x11
               xi1 ~~ 1*xi1

               xi2 <~ 1*x21

               xi2 ~ .5*xi1',
    uniF_triC = paste0('xi1 =~ 1*x11
               x11 ~~ 0*x11
               xi1 ~~ 1*xi1

               ', xi2_cw_line, '
               x21~~0.4*x22 + -0.3*x23
               x22~~0.4*x23

               xi2 ~ .5*xi1'),
    triF_uniC = 'xi1=~0.6*x11 + 0.8*x12 + 0.7*x13
               x11 ~~ 0.64*x11
               x12 ~~ 0.36*x12
               x13 ~~ 0.51*x13
               xi1 ~~ 1*xi1

               xi2 <~ 1*x21

               xi2 ~ .5*xi1',
    triF_triC = paste0('xi1=~0.6*x11 + 0.8*x12 + 0.7*x13
               x11 ~~ 0.64*x11
               x12 ~~ 0.36*x12
               x13 ~~ 0.51*x13
               xi1 ~~ 1*xi1

               ', xi2_cw_line, '
               x21~~0.4*x22 + -0.3*x23
               x22~~0.4*x23

               xi2 ~ 0.5*xi1')
  )

  igsca_datapop <- lapply(
    igsca_pop,
    lavaan::simulateData,
    sample.nobs = 200,
    empirical = TRUE
  )

  igsca_model_spec <- list(
    uniC_uniF = 'xi1 <~ x11

               xi2 =~ x21

               xi2 ~ xi1',
    uniC_triF = 'xi1 <~ x11

               xi2=~x21 + x22 + x23

               xi2 ~ xi1',
    triC_uniF = 'xi1<~x11 + x12 + x13
               
               xi2 =~ x21
               
               xi2 ~ xi1',
    triC_triF = 'xi1<~x11 + x12 + x13
               
               xi2=~x21 + x22 + x23
               
               xi2 ~ xi1',
    uniF_uniC = 'xi1 =~ x11

               xi2 <~ x21

               xi2 ~ xi1',
    uniF_triC = 'xi1 =~ x11

               xi2<~x21 + x22 + x23

               xi2 ~ xi1',
    triF_uniC = 'xi1=~x11 + x12 + x13
               
               xi2 <~ x21
               
               xi2 ~ xi1',
    triF_triC = 'xi1=~x11 + x12 + x13
               
               xi2<~x21 + x22 + x23
               
               xi2 ~ xi1'
  )

  igsca_mods <- mapply(
    cSEM::csem,
    .data = igsca_datapop,
    .model = igsca_model_spec,
    SIMPLIFY = FALSE,
    .approach_weights = 'GSCA',
    .disattenuate = TRUE,
    .conv_criterion = "sum_diff_absolute",
    .GSCA_modes = "CCMP",
    .tolerance = 0.001,
    .iter_max = 1000
  )
  # Note that the uniC_uniF can sometimes create false positive convergence failures despite appearing to produce correct parameter estimates
  tidied_igsca_mods <- suppressWarnings({
    lapply(igsca_mods, function(x) {
      tidy(x) |>
        dplyr::filter(op %in% c('=~', '~', '<~')) |>
        dplyr::select(term, op, estimate)
    }) |>
      purrr::list_rbind(names_to = 'mod') |>
      # Model names follow the "{xi1 part}_{xi2 part}" convention, so the 4th
      # character gives xi1's type and the last character gives xi2's type
      dplyr::filter(
        !((startsWith(term, 'xi2 <~') &
          endsWith(mod, 'F')) &
          (startsWith(term, 'xi1 <~') &
            substr(mod, 4, 4) == 'F'))
      )
  })

  ## Test IGSCA parameter recovery ------------------------------------------
  # Note: There seems to sometimes be convergence problems when using factors
  # with only one indicator, but not always.

  igsca_expected <- make_expected_from_names(
    c(
      "uniC_uniF",
      "uniC_triF",
      "triC_uniF",
      "triC_triF",
      "uniF_uniC",
      "uniF_triC",
      "triF_uniC",
      "triF_triC"
    ),
    paths = path_xi2_xi1
  )

  igsca_joined <- merge(
    tidied_igsca_mods,
    igsca_expected,
    by = c("mod", "term")
  )

  testthat::test_that("IGSCA recovers population weights, loadings, and path coefficients", {
    testthat::expect_equal(
      nrow(igsca_joined),
      nrow(igsca_expected),
      info = "All expected terms should be present in tidy output"
    )
    is_loading <- igsca_joined$op == "=~"
    is_weight <- igsca_joined$op == "<~"
    is_path <- !is_loading & !is_weight
    testthat::expect_equal(
      igsca_joined$estimate[is_weight],
      igsca_joined$pop_value[is_weight] #,
      # tolerance = 0.0001
    )
    testthat::expect_equal(
      igsca_joined$estimate[is_path],
      igsca_joined$pop_value[is_path],
      tolerance = 0.01
    )
    testthat::expect_equal(
      igsca_joined$estimate[is_loading],
      igsca_joined$pop_value[is_loading],
      tolerance = 0.02
    )
  })

  # View(igsca_joined)

  # GSCA -------------------------------------------------------------------

  gsca_pops <- list(
    uniC_uniC = 'xi1 <~ 1*x11

               xi2 <~ 1*x21

               xi2 ~ .5*xi1',
    uniC_triC = paste0('xi1 <~ 1*x11

               ', xi2_cw_line, '
               x21~~0.4*x22 + -0.3*x23
               x22~~0.4*x23

               xi2 ~ .5*xi1'),
    triC_uniC = paste0(xi1_cw_line, '
               x11~~0.4*x12 + -0.3*x13
               x12~~0.4*x13

               xi2 <~ 1*x21

               xi2 ~ .5*xi1'),
    triC_triC = paste0(xi1_cw_line, '
               x11~~0.4*x12 + -0.3*x13
               x12~~0.4*x13

               ', xi2_cw_line, '
               x21~~0.4*x22 + -0.3*x23
               x22~~0.4*x23

               xi2 ~ 0.5*xi1')
  )

  gsca_datapop <- lapply(
    gsca_pops,
    lavaan::simulateData,
    sample.nobs = 200,
    empirical = TRUE
  )

  gsca_model_spec <- list(
    uniC_uniC = 'xi1 <~ x11

               xi2 <~ x21

               xi2 ~ xi1',
    uniC_triC = 'xi1 <~ x11

               xi2<~x21 + x22 + x23

               xi2 ~ xi1',
    triC_uniC = 'xi1<~x11 + x12 + x13
               
               xi2 <~ x21
               
               xi2 ~ xi1',
    triC_triC = 'xi1<~x11 + x12 + x13
               
               xi2<~x21 + x22 + x23
               
               xi2 ~ xi1'
  )

  gsca_mods <- mapply(
    cSEM::csem,
    .data = gsca_datapop,
    .model = gsca_model_spec,
    SIMPLIFY = FALSE,
    .approach_weights = 'GSCA',
    .disattenuate = FALSE,
    .GSCA_modes = "CCMP"
  )

  tidied_gsca_mods <- suppressWarnings({
    lapply(gsca_mods, function(x) {
      tidy(x) |>
        dplyr::filter(op %in% c('<~', '~')) |>
        dplyr::select(term, estimate)
    }) |>
      purrr::list_rbind(names_to = 'mod')
  })

  ## Test GSCA parameter recovery -------------------------------------------

  gsca_expected <- make_expected_from_names(
    c(
      "uniC_uniC",
      "uniC_triC",
      "triC_uniC",
      "triC_triC"
    ),
    paths = path_xi2_xi1
  )

  gsca_joined <- merge(tidied_gsca_mods, gsca_expected, by = c("mod", "term"))

  testthat::test_that("GSCA recovers population weights and path coefficients", {
    testthat::expect_equal(
      nrow(gsca_joined),
      nrow(gsca_expected),
      info = "All expected terms should be present in tidy output"
    )
    testthat::expect_equal(
      gsca_joined$estimate,
      gsca_joined$pop_value
    )
  })

  # GSCA M -----------------------------------------------------------------
  gscam_pop <- list(
    uniF_uniF = 'xi1 =~ 1*x11
               x11 ~~ 0*x11
               xi1 ~~ 1*xi1

               xi2 =~ 1*x21
               x21 ~~ 0*x21

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2',
    uniF_triF = 'xi1 =~ 1*x11
               x11 ~~ 0*x11
               xi1 ~~ 1*xi1

               xi2=~0.6*x21 + 0.8*x22 + 0.7*x23
               x21 ~~ 0.64*x21
               x22 ~~ 0.36*x22
               x23 ~~ 0.51*x23

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2',
    triF_uniF = 'xi1=~0.6*x11 + 0.8*x12 + 0.7*x13
               x11 ~~ 0.64*x11
               x12 ~~ 0.36*x12
               x13 ~~ 0.51*x13
               xi1 ~~ 1*xi1

               xi2 =~ 1*x21
               x21 ~~ 0*x21

               xi2 ~ .5*xi1
               xi2 ~~ .75*xi2',
    triF_triF = 'xi1=~0.6*x11 + 0.8*x12 + 0.7*x13
               x11 ~~ 0.64*x11
               x12 ~~ 0.36*x12
               x13 ~~ 0.51*x13
               xi1 ~~ 1*xi1

               xi2=~0.6*x21 + 0.8*x22 + 0.7*x23
               x21 ~~ 0.64*x21
               x22 ~~ 0.36*x22
               x23 ~~ 0.51*x23

               xi2 ~ 0.5*xi1
               xi2 ~~ .75*xi2'
  )

  gscam_datapop <- lapply(
    gscam_pop,
    lavaan::simulateData,
    sample.nobs = 200,
    empirical = TRUE
  )

  gscam_model_spec <- list(
    uniF_uniF = 'xi1 =~ x11

               xi2 =~ x21

               xi2 ~ xi1',
    uniF_triF = 'xi1 =~ x11

               xi2=~x21 + x22 + x23

               xi2 ~ xi1',
    triF_uniF = 'xi1=~x11 + x12 + x13
               
               xi2 =~ x21
               
               xi2 ~ xi1',
    triF_triF = 'xi1=~x11 + x12 + x13
               
               xi2=~x21 + x22 + x23
               
               xi2 ~ xi1'
  )

  gscam_mods <- mapply(
    cSEM::csem,
    .data = gscam_datapop,
    .model = gscam_model_spec,
    SIMPLIFY = FALSE,
    .approach_weights = 'GSCA',
    .disattenuate = TRUE,
    .conv_criterion = "sum_diff_absolute"
  )

  tidied_gscam_mods <- suppressWarnings({
    lapply(gscam_mods, function(x) {
      tidy(x) |>
        dplyr::filter(op %in% c('=~', '~')) |>
        dplyr::select(term, op, estimate)
    }) |>
      purrr::list_rbind(names_to = 'mod')
  })

  ## Test GSCAM parameter recovery ------------------------------------------
  # Note: The current GSCA_M may sometimes have trouble in computing D2 and U,
  # especially when there's only one indicator for a common factor with a small loading

  gscam_expected <- make_expected_from_names(
    c(
      "uniF_uniF",
      "uniF_triF",
      "triF_uniF",
      "triF_triF"
    ),
    paths = path_xi2_xi1,
  )

  gscam_joined <- merge(
    tidied_gscam_mods,
    gscam_expected,
    by = c("mod", "term")
  )

  testthat::test_that("GSCAM recovers population loadings and path coefficients", {
    testthat::expect_equal(
      nrow(gscam_joined),
      nrow(gscam_expected),
      info = "All expected terms should be present in tidy output"
    )
    is_loading <- gscam_joined$op == "=~"
    is_path <- !is_loading
    testthat::expect_equal(
      gscam_joined$estimate[is_path],
      gscam_joined$pop_value[is_path],
      tolerance = 0.02
    )
    testthat::expect_equal(
      gscam_joined$estimate[is_loading],
      gscam_joined$pop_value[is_loading],
      tolerance = 0.01
    )
  })
})


#### Custom Function for Organizing IGSCA Results ----------------------------

#' Converts Output of igsca functions into a table to facilitate comparisons
#'
#' Assumes that indicators only load onto one factor and that there are no cross-factor loadings
#'
#' I chose not to use the tidy method for the tests because it would be a lot of
#' work to make the GSCAPro results fit in the tidy format.
#'
#' @param weights Weights matrix
#' @param loadings Loadings matrix
#' @param uniqueD Vector of Uniqueness for each indicator of a common factor
#' @param paths Path coefficients matrix
#' @importFrom lavaan lavaanify
#' @author Michael S. Truong
#' @return Table of Weights, Loadings, Path-Coefficients and Uniqueness terms from i-gsca algorithms in Matlab or R.
#'
get_lavaan_table_igsca_matrix <- function(
  model,
  weights,
  loadings,
  uniqueD,
  paths
) {
  table <- lavaan::lavaanify(model = model)[, c("lhs", "op", "rhs")]
  # Remove unnecessary rows
  table <- table[table$op %in% c("=~", "<~", "~"), ]
  # Pre-allocate Columns
  table <-
    cbind(
      table,
      list(
        "weights" = 0,
        "loadings" = 0,
        "uniqueD" = 0,
        "paths" = 0
      )
    )

  # Slide in weights
  for (indicator in rownames(weights)) {
    for (lv in colnames(weights)) {
      table[
        ((table$lhs == lv &
          table$rhs == indicator) &
          table$op %in% c("<~", "=~")),
        "weights"
      ] <- weights[indicator, lv]
    }
  }

  # Slide in loadings
  for (indicator in rownames(loadings)) {
    for (lv in colnames(loadings)) {
      table[
        ((table$lhs == lv &
          table$rhs == indicator) &
          table$op %in% c("<~", "=~")),
        "loadings"
      ] <- loadings[indicator, lv]
    }
  }

  # Slide in uniqueD
  for (indicator in names(uniqueD)) {
    # This assumes that every indicator only loads onto one factor
    # Cross-factor loadings will not work with this
    table[
      ((table$rhs == indicator) &
        (table$op == "=~")),
      "uniqueD"
    ] <- uniqueD[indicator]
  }

  # Slide in Paths
  for (lv_from in rownames(paths)) {
    for (lv_to in colnames(paths)) {
      table[
        ((table$rhs == lv_from &
          table$lhs == lv_to) &
          table$op == "~"),
        "paths"
      ] <- paths[lv_from, lv_to]
    }
  }

  # Remove zeros for cells that shouldn't have values
  table[!(table$op %in% c("<~", "=~")), "weights"] <- NA
  table[!(table$op %in% c("<~", "=~")), "loadings"] <- NA
  table[!(table$op %in% c("=~")), "uniqueD"] <- NA
  table[!(table$op %in% c("~")), "paths"] <- NA

  return(table)
}


#### Fetching igsca_r_table Results ------------------------------------------
igsca_r_table <- with(
  mod$Estimates,
  get_lavaan_table_igsca_matrix(
    model = tutorial_igsca_model,
    weights = t(Weight_estimates),
    loadings = t(Loading_estimates),
    uniqueD = Unique_loading_estimates,
    paths = t(Path_estimates)
  )
)

## Comparisons between cSEM::igsca(), GSCAPro and igsca_sim.-----------------

### Load Matlab Results -----------------------------------------------------
# Loads into igsca_sim_m_table
load(testthat::test_path("data", "igsca_matlab.RData"))
# The original matlab code squares the unique loadings
igsca_sim_m_table$uniqueD <- sqrt(igsca_sim_m_table$uniqueD)

### Load GSCAPro Results ----------------------------------------------------
# Loads into igsca_gscapro
load(testthat::test_path("data", "igsca_gscapro.RData"))
# Presumably, the original GSCA Pro reports the squared unique loadings
igsca_gscapro$uniqueD <- sqrt(igsca_gscapro$uniqueD)


### Compare Matlab and cSEM::igsca()------------------------------------------
testthat::expect_failure(testthat::expect_equal(
  object = igsca_r_table,
  expected = igsca_sim_m_table,
  tolerance = .00034
))

testthat::expect_equal(
  object = igsca_r_table,
  expected = igsca_sim_m_table,
  tolerance = .006
)

# If the kronecker bypass for Loadings is done:
# testthat::expect_success(testthat::expect_equal(object = igsca_r_table,
#                                                 expected = igsca_sim_m_table, tolerance = .037))

testthat::expect_failure(
  testthat::expect_identical(
    object = igsca_r_table,
    expected = igsca_sim_m_table
  ),
  info = "Matlab and R versions should be very similar, but not identical"
)

# waldo::compare(igsca_sim_m_table, igsca_r_table, max_diffs = Inf)

# all.equal(igsca_sim_m_table, igsca_r_table)

### GSCAPro and R ---------------------------------------------------
testthat::expect_success(testthat::expect_equal(
  igsca_r_table,
  igsca_gscapro,
  tolerance = 0.0335
))

# waldo::compare(igsca_r_table, igsca_gscapro, max_diffs = Inf)

# all.equal(igsca_r_table, igsca_gscapro)

### Compare GSCAPro and Matlab ----------------------------------------------
testthat::expect_success(testthat::expect_equal(
  igsca_sim_m_table,
  igsca_gscapro,
  tolerance = 0.0335
))

# waldo::compare(igsca_sim_m_table, igsca_gscapro, max_diffs = Inf)

# all.equal(igsca_sim_m_table, igsca_gscapro)

## Comparing Different Ways of Fitting Group Models ------------------------

## Starting Values --------------------------------------------------------
test_that("Starting Values run with IGSCA and IGSCA Primer results are replicated", {
  # Using IGSCA  Primer results
  data(corp_rep_data, package = "cSEM")

  # Code from https://osf.io/9tm2y/files/wk5vz?view_only=59d9792bab994892a735e4efc763b511
  # Schamberger et al. (2025)
  x_clean <- corp_rep_data |>
    dplyr::mutate(across(everything(), ~ ifelse(.x == -99, NA, .x))) |>
    na.omit()

  model <- '
Quality <~ qual_1 + qual_2 + qual_3 + qual_4 + qual_5 + qual_6 + qual_7 + qual_8
Performance <~ perf_1 + perf_2 + perf_3 + perf_4 + perf_5
CorpSocResp <~ csor_1 + csor_2 + csor_3 + csor_4 + csor_5
Attractiveness <~ attr_1 + attr_2 + attr_3

Competence =~ comp_1 + comp_2 + comp_3
CustomerLoyality =~ cusl_1 + cusl_2 + cusl_3
Likeability =~ like_1 + like_2 + like_3
CustomerSatisfaction =~ cusa

Competence ~ Quality + Performance + CorpSocResp + Attractiveness
Likeability ~ Quality + Performance + CorpSocResp + Attractiveness
CustomerSatisfaction ~ Competence + Likeability
CustomerLoyality ~ CustomerSatisfaction + Competence + Likeability'

  igsca <- csem(
    x_clean,
    model,
    .approach_weights = "GSCA",
    .disattenuate = TRUE,
    .dominant_indicators = NULL,
    .tolerance = 0.001,
    .conv_criterion = "sum_diff_absolute",
    .GSCA_modes = "NCMP",
    .iter_max = 600,
    .starting_values = list(
      "Quality" = c(
        "qual_1" = 0.173,
        "qual_2" = 0.143,
        "qual_3" = 0.184,
        "qual_4" = 0.161,
        "qual_5" = 0.179,
        "qual_6" = 0.193,
        "qual_7" = 0.177,
        "qual_8" = 0.142
      ),
      "Performance" = c(
        "perf_1" = 0.301,
        "perf_2" = 0.313,
        "perf_3" = 0.243,
        "perf_4" = 0.285,
        "perf_5" = 0.268
      ),
      "CorpSocResp" = c(
        "csor_1" = 0.252,
        "csor_2" = 0.252,
        "csor_3" = 0.282,
        "csor_4" = 0.258,
        "csor_5" = 0.27
      ),
      "Attractiveness" = c("attr_1" = 0.469, "attr_2" = 0.404, "attr_3" = 0.463)
    )
  )
  tidied_igsca <- tidy(igsca)

  igscaPrimer <- read.csv(testthat::test_path(
    "data",
    "corp_rep_igscaPrimer.csv"
  )) |>
    subset(select = c(term, estimate))

  tidied_igsca <- subset(
    tidied_igsca,
    term %in% igscaPrimer$term & (op %in% c("~", "=~", "<~")),
    select = c(term, estimate)
  )

  tidied_igsca <- tidied_igsca[order(tidied_igsca$term), ]

  igscaPrimer <- igscaPrimer[order(igscaPrimer$term), ]

  # There is a sizable difference between this implementation of IGSCA
  # and the igscaPrimer results. This suggests that the implementation of IGSCA
  # here and the implementation of IGSCA in GSCA Pro. 
  testthat::expect_equal(
    object = tidied_igsca,
    expected = igscaPrimer,
    tolerance = .03,
    ignore_attr = TRUE
  )
})

# test_that("GSCA handles correlated composite models", {
#   # Modified from Pull Request #604, which was originally authored by Abdullah Alamer
#   # TODO: Consider later
#   data(threecommonfactors)
  
#   model_correlated_composites <- "
#   eta1 <~ y11 + y12 + y13
#   eta2 <~ y21 + y22 + y23
#   eta3 <~ y31 + y32 + y33
#   eta1 ~~ eta2
#   eta1 ~~ eta3
#   eta2 ~~ eta3
#   "
#   debugonce(calculateWeightsGSCA)
#   res <- csem(
#     threecommonfactors,
#     model_correlated_composites,
#     .approach_weights = "GSCA"
#   )
  
#   expect_true(res$Information$Weight_info$Convergence_status)
#   expect_equal(rownames(res$Estimates$Weight_estimates), c("eta1", "eta2", "eta3"))
# })
# calculateGSCAErrors --------------------------------------------------------
test_that("calculateGSCAErrors works for single and multigroup GSCA, GSCA-M and IGSCA models:", {
  model_GSCA = "
# Measurement models
OrgPres <~ cei1 + cei2 + cei3
OrgIden <~ ma1 + ma2 + ma3
AffJoy <~ orgcmt1 + orgcmt2 + orgcmt3
AffLove  <~ orgcmt5 + orgcmt6 + orgcmt8

# Structural model
OrgIden ~ OrgPres
AffLove ~ OrgIden
AffJoy  ~ OrgIden"

  model_GSCAM = "
# Measurement models
OrgPres =~ cei1 + cei2 + cei3
OrgIden =~ ma1 + ma2 + ma3
AffJoy =~ orgcmt1 + orgcmt2 + orgcmt3
AffLove  =~ orgcmt5 + orgcmt6 + orgcmt8

# Structural model
OrgIden ~ OrgPres
AffLove ~ OrgIden
AffJoy  ~ OrgIden"

  model_IGSCA = "
# Measurement models
OrgPres =~ cei1 + cei2 + cei3
OrgIden <~ ma1 + ma2 + ma3
AffJoy <~ orgcmt1 + orgcmt2 + orgcmt3
AffLove  <~ orgcmt5 + orgcmt6 + orgcmt8

# Structural model
OrgIden ~ OrgPres
AffLove ~ OrgIden
AffJoy  ~ OrgIden"

  models <- list(
    GSCA = model_GSCA,
    GSCAM = model_GSCAM,
    IGSCA = model_IGSCA
  )

  # Single group and multigroup fits for each GSCA flavor
  fits_single <- lapply(models, function(m) {
    csem(
      .data = BergamiBagozzi2000,
      .model = m,
      .approach_weights = "GSCA",
      .tolerance = 1e-4,
      .conv_criterion = "sum_diff_absolute",
      .GSCA_modes = "NCMP",
      .iter_max = 600
    )
  })

  fits_mg <- lapply(models, function(m) {
    csem(
      .data = BergamiBagozzi2000,
      .model = m,
      .approach_weights = "GSCA",
      .id = "gender",
      .tolerance = 1e-4,
      .conv_criterion = "sum_diff_absolute",
      .GSCA_modes = "NCMP",
      .iter_max = 600
    )
  })

  for (fit in c(fits_single, fits_mg)) {
    expect_no_error(E <- calculateGSCAErrors(fit))

    parts <- constructGSCAObjectiveParts(fit)

    # Shape: one row per observation, one column per indicator and construct
    expect_true(is.matrix(E))
    expect_identical(dim(E), dim(parts$Psi))
    expect_identical(colnames(E), colnames(parts$Psi))

    # First block = indicator errors, second block = construct errors.
    # Subset by position: multigroup models block diagonalize each group's
    # matrices, so column names are duplicated across groups.
    p <- ncol(parts$Z)
    q <- ncol(parts$Eta)
    expect_equal(
      E[, seq_len(p), drop = FALSE],
      parts$Z - (parts$Eta %*% parts$Lambda) - parts$UD,
      ignore_attr = TRUE
    )
    expect_equal(
      E[, p + seq_len(q), drop = FALSE],
      parts$Eta - (parts$Eta %*% t(parts$B)),
      ignore_attr = TRUE
    )

    # Consistency with calculateFIT: FIT = 1 - ||E||^2 / ||Psi||^2
    expect_equal(
      1 - (sum(E^2) / sum(parts$Psi^2)),
      calculateFIT(fit)
    )
  }

  # Non-GSCA objects: constructGSCAObjectiveParts returns NA, so must we
  fit_pls <- csem(.data = BergamiBagozzi2000, .model = model_GSCA)
  expect_identical(calculateGSCAErrors(fit_pls), NA)
})

# hasCompleteStartingValues ---------------------------------------------------
test_that("hasCompleteStartingValues correctly detects complete/partial/missing starting values", {
  # Constructs-as-rows 0/1 pattern (P x J), mirroring setStartingValues()'s .W
  W_pattern <- matrix(
    c(
      1, 1, 1, 0, 0, 0,
      0, 0, 0, 1, 1, 1
    ),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(c("eta1", "eta2"), c("y11", "y12", "y13", "y21", "y22", "y23"))
  )

  # Complete: every construct with free weights is present, and each named
  # vector covers exactly that construct's pattern indicators
  sv_complete <- list(
    "eta1" = c("y11" = 0.3, "y12" = 0.3, "y13" = 0.3),
    "eta2" = c("y21" = 0.3, "y22" = 0.3, "y23" = 0.3)
  )
  expect_true(hasCompleteStartingValues(.W = W_pattern, .starting_values = sv_complete))

  # Missing construct: eta2 not specified at all
  sv_missing_construct <- list(
    "eta1" = c("y11" = 0.3, "y12" = 0.3, "y13" = 0.3)
  )
  expect_false(hasCompleteStartingValues(.W = W_pattern, .starting_values = sv_missing_construct))

  # Missing indicator: eta2's y23 is not specified
  sv_missing_indicator <- list(
    "eta1" = c("y11" = 0.3, "y12" = 0.3, "y13" = 0.3),
    "eta2" = c("y21" = 0.3, "y22" = 0.3)
  )
  expect_false(hasCompleteStartingValues(.W = W_pattern, .starting_values = sv_missing_indicator))

  # NULL / non-list starting values
  expect_false(hasCompleteStartingValues(.W = W_pattern, .starting_values = NULL))
  expect_false(hasCompleteStartingValues(.W = W_pattern, .starting_values = "not_a_list"))
})

# IGSCA starting-values bypass ------------------------------------------------
test_that("Complete starting values bypass the internal plain-GSCA initialization in IGSCA", {
  model_IGSCA <- "
# Measurement models
OrgPres =~ cei1 + cei2 + cei3
OrgIden <~ ma1 + ma2 + ma3
AffJoy <~ orgcmt1 + orgcmt2 + orgcmt3
AffLove  <~ orgcmt5 + orgcmt6 + orgcmt8

# Structural model
OrgIden ~ OrgPres
AffLove ~ OrgIden
AffJoy  ~ OrgIden"

  sv_complete <- list(
    "OrgPres" = c("cei1" = 0.34, "cei2" = 0.51, "cei3" = 0.38),
    "OrgIden" = c("ma1" = 0.45, "ma2" = 0.41, "ma3" = 0.39),
    "AffLove" = c("orgcmt5" = 0.45, "orgcmt6" = 0.40, "orgcmt8" = 0.46),
    "AffJoy" = c("orgcmt1" = 0.39, "orgcmt2" = 0.41, "orgcmt3" = 0.43)
  )

  # Only one out of four constructs is specified -> partial
  sv_partial <- sv_complete["OrgPres"]

  testthat::local_mocked_bindings(
    calculateWeightsGSCA = function(...) stop("GSCA init called"),
    .package = "cSEM"
  )

  # Complete starting values: the plain-GSCA initialization call must be
  # skipped entirely, so mocking it to error must NOT trigger the error.
  expect_no_error(
    csem(
      .data = BergamiBagozzi2000,
      .model = model_IGSCA,
      .approach_weights = "GSCA",
      .tolerance = 1e-4,
      .conv_criterion = "sum_diff_absolute",
      .GSCA_modes = "NCMP",
      .iter_max = 600,
      .starting_values = sv_complete
    )
  )

  # Partial starting values: old behavior (uses plain-GSCA initialization)
  # must be retained, so the mock error must be triggered.
  expect_error(
    csem(
      .data = BergamiBagozzi2000,
      .model = model_IGSCA,
      .approach_weights = "GSCA",
      .tolerance = 1e-4,
      .conv_criterion = "sum_diff_absolute",
      .GSCA_modes = "NCMP",
      .iter_max = 600,
      .starting_values = sv_partial
    ),
    "GSCA init called"
  )
})

test_that("Single-group IGSCA weights can be passed as complete starting values for a multigroup IGSCA fit", {
  model_IGSCA <- "
# Measurement models
OrgPres =~ cei1 + cei2 + cei3
OrgIden <~ ma1 + ma2 + ma3
AffJoy <~ orgcmt1 + orgcmt2 + orgcmt3
AffLove  <~ orgcmt5 + orgcmt6 + orgcmt8

# Structural model
OrgIden ~ OrgPres
AffLove ~ OrgIden
AffJoy  ~ OrgIden"

  res_single <- csem(
    .data = BergamiBagozzi2000,
    .model = model_IGSCA,
    .approach_weights = "GSCA",
    .tolerance = 1e-4,
    .conv_criterion = "sum_diff_absolute",
    .GSCA_modes = "NCMP",
    .iter_max = 600
  )

  expect_true(res_single$Information$Weight_info$Convergence_status)

  # Convert Weight_estimates (P x J) into a complete .starting_values list:
  # for each construct, the named vector of its nonzero-pattern indicators
  W <- res_single$Estimates$Weight_estimates
  sv <- lapply(rownames(W), function(construct) {
    w <- W[construct, ]
    w[w != 0]
  })
  names(sv) <- rownames(W)

  # Refit single-group with these starting values: should converge to
  # (essentially) the same solution
  res_single_refit <- csem(
    .data = BergamiBagozzi2000,
    .model = model_IGSCA,
    .approach_weights = "GSCA",
    .tolerance = 1e-4,
    .conv_criterion = "sum_diff_absolute",
    .GSCA_modes = "NCMP",
    .iter_max = 600,
    .starting_values = sv
  )

  expect_true(res_single_refit$Information$Weight_info$Convergence_status)
  expect_equal(
    res_single_refit$Estimates$Weight_estimates,
    W,
    tolerance = 1e-2
  )

  # Fit multigroup with the same (single-group-derived) starting values
  res_multi <- csem(
    .data = BergamiBagozzi2000,
    .model = model_IGSCA,
    .approach_weights = "GSCA",
    .tolerance = 1e-4,
    .conv_criterion = "sum_diff_absolute",
    .GSCA_modes = "NCMP",
    .iter_max = 600,
    .id = "gender",
    .starting_values = sv
  )

  expect_length(res_multi, 2)
  for (g in res_multi) {
    expect_true(g$Information$Weight_info$Convergence_status)
  }
})

# Multi-start starting values -------------------------------------------------

mstart_model <- "
OrgIden <~ ma1 + ma2 + ma3
AffJoy  <~ orgcmt1 + orgcmt2 + orgcmt3
OrgPres =~ cei1 + cei2 + cei3
OrgIden ~ OrgPres
AffJoy  ~ OrgIden
"

test_that("isMultiStartStartingValues detects the multi-start form", {
  single <- list(OrgIden = c(ma1 = 1, ma2 = 1, ma3 = 1))
  multi  <- list(single, single)
  expect_false(isMultiStartStartingValues(single))
  expect_true(isMultiStartStartingValues(multi))
  expect_false(isMultiStartStartingValues(NULL))
  expect_false(isMultiStartStartingValues(list()))
  expect_false(isMultiStartStartingValues(c(n = 3, min = -1, max = 1)))
})

test_that("checkRandomStartingSpec validates the random spec", {
  expect_equal(checkRandomStartingSpec(c(n = 5, min = -1, max = 1)),
               list(n = 5L, min = -1, max = 1))
  expect_error(checkRandomStartingSpec(c(5, -1, 1)))                 # unnamed
  expect_error(checkRandomStartingSpec(c(a = 5, b = -1, c = 1)))     # wrong names
  expect_error(checkRandomStartingSpec(c(n = 5, min = 1, max = 1)))  # min >= max
  expect_error(checkRandomStartingSpec(c(n = 0, min = -1, max = 1))) # n < 1
  expect_error(checkRandomStartingSpec(c(n = 2.5, min = -1, max = 1)))# fractional n
})

test_that("generateRandomStartingValues produces complete sets matching the weight pattern", {
  m <- parseModel(mstart_model)
  sets <- generateRandomStartingValues(m$measurement, .n = 4, .min = -1, .max = 1)
  expect_length(sets, 4)
  free_constructs <- rownames(m$measurement)[rowSums(m$measurement != 0) > 0]
  expect_setequal(names(sets[[1]]), free_constructs)
  for (cn in free_constructs) {
    inds <- colnames(m$measurement)[m$measurement[cn, ] != 0]
    expect_setequal(names(sets[[1]][[cn]]), inds)
  }
  expect_true(all(unlist(sets) >= -1 & unlist(sets) <= 1))
})

test_that("generateRandomStartingValues is reproducible under set.seed()", {
  m <- parseModel(mstart_model)
  set.seed(1)
  x <- generateRandomStartingValues(m$measurement, .n = 3, .min = -1, .max = 1)
  set.seed(1)
  y <- generateRandomStartingValues(m$measurement, .n = 3, .min = -1, .max = 1)
  expect_identical(x, y)
})

test_that("multi-start GSCA selects the best-FIT starting-value set", {
  set1 <- list(OrgIden = c(ma1 = 1, ma2 = 1, ma3 = 1),
               AffJoy  = c(orgcmt1 = 1, orgcmt2 = 1, orgcmt3 = 1),
               OrgPres = c(cei1 = 1, cei2 = 1, cei3 = 1))
  set2 <- list(OrgIden = c(ma1 = 1, ma2 = -1, ma3 = 1),
               AffJoy  = c(orgcmt1 = -1, orgcmt2 = 1, orgcmt3 = 1),
               OrgPres = c(cei1 = 1, cei2 = 1, cei3 = -1))

  res <- csem(BergamiBagozzi2000, mstart_model,
              .approach_weights = "GSCA", .GSCA_modes = "NCMP",
              .tolerance = 1e-4, .iter_max = 600,
              .starting_values = list(set1, set2))

  ms <- res$Information$Weight_info$Multistart
  expect_equal(ms$n_candidates, 2)
  expect_length(ms$FIT_candidates, 2)
  expect_equal(ms$FIT_selected, max(ms$FIT_candidates, na.rm = TRUE))
  expect_equal(calculateFIT(res), ms$FIT_selected)
})

test_that("multi-start skips candidates that fail to fit, with a warning", {
  good <- list(OrgIden = c(ma1 = 1, ma2 = 1, ma3 = 1))
  bad  <- list(OrgIden = c(does_not_exist = 1))

  expect_warning(
    res <- csem(BergamiBagozzi2000, mstart_model,
                .approach_weights = "GSCA", .GSCA_modes = "NCMP",
                .tolerance = 1e-4, .iter_max = 600,
                .starting_values = list(good, bad))
  )
  ms <- res$Information$Weight_info$Multistart
  expect_equal(ms$n_candidates, 2)
  expect_true(is.na(ms$FIT_candidates[2]))
})

# .GSCA_approach_cf: switchable unique-score computation in updateUD() ----------
test_that(".GSCA_approach_cf switches the unique-score method for GSCA_M and IGSCA", {
  HS.model_csem <- ' visual  =~ x1 + x2 + x3
                textual =~ x4 + x5 + x6
                speed   =~ x7 + x8 + x9
                visual ~~ textual
                speed ~~ textual
                visual ~~ speed'
  fit_m <- function(...) {
    csem(
      .data = lavaan::HolzingerSwineford1939,
      .model = HS.model_csem,
      .approach_weights = "GSCA",
      .disattenuate = TRUE,
      ...
    )
  }
  fit_i <- function(...) {
    csem(
      .data = LeDang2022,
      .model = tutorial_igsca_model,
      .approach_weights = "GSCA",
      .tolerance = 0.0001,
      .conv_criterion = "sum_diff_absolute",
      .GSCA_modes = "NCMP",
      .iter_max = 600,
      ...
    )
  }
  for (fit in list(fit_m, fit_i)) {
    default  <- fit()
    centered <- fit(.GSCA_approach_cf = "centered_qr")
    qr       <- fit(.GSCA_approach_cf = "qr")
    complete <- fit(.GSCA_approach_cf = "complete_qr")

    # The default is the centered method, and is stored resolved
    expect_identical(default$Information$Arguments$.GSCA_approach_cf, "centered_qr")
    expect_identical(qr$Information$Arguments$.GSCA_approach_cf, "qr")
    expect_equal(default$Estimates, centered$Estimates)

    for (r in list(centered, qr, complete)) {
      expect_true(r$Information$Weight_info$Convergence_status)
    }
    # "qr" and "complete_qr" are two implementations of the same method
    expect_equal(qr$Estimates$Path_estimates, complete$Estimates$Path_estimates,
                 tolerance = 1e-6)
    expect_equal(qr$Estimates$Loading_estimates, complete$Estimates$Loading_estimates,
                 tolerance = 1e-6)
    # Only the centered method forces the unique scores to have mean zero
    expect_true(all(abs(colMeans(centered$Estimates$Unique_scores)) < 1e-8))
  }
  expect_error(fit_m(.GSCA_approach_cf = "bogus"), "should be one of")
})

test_that("updateUD() refuses the uncentered methods when n_case <= n_constructs", {
  set.seed(1)
  Z <- matrix(rnorm(3 * 4), 3, 4)
  Eta <- matrix(rnorm(3 * 3), 3, 3)
  for (cf in c("qr", "complete_qr")) {
    expect_error(
      updateUD(D = diag(4), Eta_normed = Eta, .indicator_type = rep("Common factor", 4),
               n_constructs = 3, n_case = 3, n_indicators = 4, Z_normed = Z,
               .GSCA_approach_cf = cf),
      "requires more cases than constructs"
    )
  }
  # The full choice vector (an unresolved default) resolves to "centered_qr"
  expect_no_error(
    updateUD(D = diag(4), Eta_normed = Eta, .indicator_type = rep("Common factor", 4),
             n_constructs = 3, n_case = 3, n_indicators = 4, Z_normed = Z,
             .GSCA_approach_cf = c("centered_qr", "qr", "complete_qr"))
  )
})

test_that("GSCA_M and IGSCA warn once when there are too few cases for orthonormal unique scores", {
  few <- "Too few cases for the unique scores"

  # 6 common factor indicators + 2 constructs (+ 1 intercept if centered)
  expect_warning(warnFewCasesUD(8, 2, 6, "centered_qr"), few)
  expect_no_warning(warnFewCasesUD(9, 2, 6, "centered_qr"))
  for (cf in c("qr", "complete_qr")) {
    expect_warning(warnFewCasesUD(7, 2, 6, cf), few)
    expect_no_warning(warnFewCasesUD(8, 2, 6, cf))
  }
  # Unique scores are not used for composites
  expect_no_warning(warnFewCasesUD(5, 2, 0, "centered_qr"))

  models <- list(
    GSCA_M = "
      EXPE ~ IMAG
      IMAG =~ imag1 + imag2 + imag3
      EXPE =~ expe1 + expe2 + expe3",
    IGSCA = "
      EXPE ~ IMAG
      IMAG <~ imag1 + imag2 + imag3
      EXPE =~ expe1 + expe2 + expe3"
  )
  # Smallest sample sizes that do not warn: 6 + 2 + 1 and 3 + 2 + 1
  n_min <- c(GSCA_M = 9, IGSCA = 6)

  count_warnings <- function(model, n) {
    count <- 0
    withCallingHandlers(
      try(csem(satisfaction[seq_len(n), ], model, .approach_weights = "GSCA"), silent = TRUE),
      warning = function(w) {
        count <<- count + grepl(few, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    count
  }
  for (type in names(models)) {
    expect_equal(count_warnings(models[[type]], n_min[[type]] - 1), 1)
    expect_equal(count_warnings(models[[type]], n_min[[type]]), 0)
  }
})
