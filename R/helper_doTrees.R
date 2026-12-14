#' Block-diagonalized model-implied correlation matrices
#'
#' Make it easy to compare the matrix distance between the model-implied
#' correlation matrix of a single-group model and the model-implied matrices
#' of a multigroup model: the single-group model's implied matrix is
#' duplicated block-diagonally a user-chosen number of times, while for a
#' multigroup model each group's implied matrix is placed along the block
#' diagonal. The block-diagonal matrices of a single-group model (repeated
#' as many times as the multigroup model has groups) and of the multigroup
#' model then have identical dimensions and can be compared with any matrix
#' distance.
#'
#' Each block's rows and columns are suffixed with a block label. The two
#' branches take that label from different places -- the group name for a
#' multigroup object, the block's position for a replicated single-group one --
#' because a pooled object has no groups to take names from. `.block_names`
#' overrides either default, which is what makes the two comparable by name.
#' [doTrees()] relies on that: it asserts a pooled and a multigroup matrix
#' carry identical dimnames before measuring the distance between them.
#'
#' @usage bdiagFit(
#'   .object      = NULL,
#'   .n_blocks    = args_default()$.n_blocks,
#'   .type_vcv    = args_default()$.type_vcv,
#'   .saturated   = args_default()$.saturated,
#'   .block_names = args_default()$.block_names
#'   )
#'
#' @inheritParams csem_arguments
#'
#' @return A block-diagonal `matrix`.
#' @seealso [fit()], [csem()]
#' @export
#' @importFrom Matrix bdiag
bdiagFit <- function(.object      = NULL,
                     .n_blocks    = args_default()$.n_blocks,
                     .type_vcv    = args_default()$.type_vcv,
                     .saturated   = args_default()$.saturated,
                     .block_names = args_default()$.block_names) {

## Warning Checks ----------------------------------------------------------
  stopifnot(
    '`.n_blocks` must be a single positive whole number' =
      length(.n_blocks) == 1 && is.numeric(.n_blocks) &&
      !is.na(.n_blocks) && .n_blocks > 0 && .n_blocks == round(.n_blocks)
  )

## Multigroup objects -------------------------------------------------------
  if(inherits(.object, "cSEMResults_multi")) {

    if(.n_blocks != 1) {
      warning(paste0(".n_blocks is ignored for multigroup objects: the ",
                     "number of blocks is set to the number of groups."))
    }

    Sigma_list <- fit(.object, .saturated = .saturated, .type_vcv = .type_vcv)

    Sigma_bdiag <- Matrix::bdiag(Sigma_list) |>
      as.matrix()

    block_names <- resolve_block_names(.block_names, names(Sigma_list))

    new_names <- unlist(lapply(seq_along(Sigma_list), function(i) {
      paste0(rownames(Sigma_list[[i]]), "_", block_names[i])
    }))

    dimnames(Sigma_bdiag) <- list(new_names, new_names)

    return(Sigma_bdiag)
  }

## Single-group objects (including 2nd-order objects) -----------------------
  Sigma <- fit(.object, .saturated = .saturated, .type_vcv = .type_vcv)

  Sigma_bdiag <- Matrix::bdiag(replicate(.n_blocks, Sigma, simplify = FALSE)) |>
    as.matrix()

  block_names <- resolve_block_names(.block_names, seq_len(.n_blocks))

  new_names <- unlist(lapply(block_names, function(b) {
    paste0(rownames(Sigma), "_", b)
  }))

  dimnames(Sigma_bdiag) <- list(new_names, new_names)

  return(Sigma_bdiag)
}


#' Resolve and check bdiagFit()'s block labels
#'
#' `NULL` takes `default`, which each branch of bdiagFit() supplies for itself.
#' The labels are pasted onto the block's variable names, so duplicates would
#' make the block-diagonal matrix ambiguous to index by name -- and the whole
#' point of supplying them is to be able to compare dimnames.
#' @noRd
resolve_block_names <- function(.block_names, default) {
  if (is.null(.block_names)) {
    .block_names <- default
  }
  stopifnot(
    "`.block_names` must give one label per block" =
      length(.block_names) == length(default),
    "`.block_names` must not be NA" = !anyNA(.block_names),
    "`.block_names` must be unique" = !anyDuplicated(.block_names)
  )
  as.character(.block_names)
}


#' Pull the csem() argument list out of the object doTrees() was given
#'
#' The tree replays these arguments at every node, so the object has to be one
#' whose arguments describe a single fit. A multigroup `cSEMResults_multi` keeps
#' its `Information` per group and has no top-level `Arguments` at all -- and
#' grouping is what the tree is for, so it is refused rather than unwrapped.
#' @noRd
csem_tree_args <- function(.object) {
  if (!inherits(.object, "cSEMResults")) {
    stop2(
      "`.object` must be a cSEMResults object as returned by csem(), not ",
      class(.object)[1], "."
    )
  }
  if (inherits(.object, "cSEMResults_multi")) {
    stop2(
      "`.object` must be a single-group fit: doTrees() finds the groups. ",
      "Refit without `.id` and pass the pooled result."
    )
  }
  args <- .object$Information$Arguments
  if (is.null(args)) {
    stop2("`.object` carries no $Information$Arguments to refit nodes with.")
  }
  args
}


#' Check the tree can be grown from this fit
#'
#' Catches, up front, what partykit and csem() would otherwise report from far
#' away. Each check records at its own site why the failure is hard to read.
#' @noRd
validate_tree_input <- function(data, indicators, covariates, influence,
                                splitter, args) {
  if (!length(covariates)) {
    stop2("`.covariates` must name at least one column to partition on.")
  }
  missing_cov <- setdiff(covariates, names(data))
  if (length(missing_cov)) {
    stop2(
      "The following covariates are not columns of the data `.object` was ",
      "fitted on: ", paste(missing_cov, collapse = ", "),
      ". Include them in the csem() call -- non-indicator columns are ignored ",
      "when fitting."
    )
  }
  overlap <- intersect(covariates, indicators)
  if (length(overlap)) {
    stop2(
      "The following covariates are also indicators of the model: ",
      paste(overlap, collapse = ", "), "."
    )
  }
  ## partykit scans numeric, ordered and unordered covariates and nothing else.
  ## A logical dies as "object 'X' not found" inside .ctree_test_1d() and a
  ## character as "cannot handle objects of class 'character'" inside inum(),
  ## both far from this call. A non-native kernel is quieter and worse:
  ## candidate_partitions() offers no candidate and the covariate goes unsplit
  ## with no diagnostic at all.
  bad <- covariates[!vapply(
    data[covariates],
    function(z) is.numeric(z) || is.factor(z),
    logical(1)
  )]
  if (length(bad)) {
    stop2(
      "`.covariates` must name numeric, ordered or unordered factor columns. ",
      "The following are neither: ", paste(bad, collapse = ", "),
      ". Convert them first -- a logical or character covariate is a factor."
    )
  }
  ## Note by Claude: Missing covariate values are refused rather than routed, because partykit
  ## cannot route them repeatably under this configuration and every way of
  ## making it do so is an imputation rule in disguise:
  ##
  ##   * With no surrogate splits -- doTrees() sets `maxsurrogate = 0L`, see the
  ##     `cc$svsplitfun` note in doTrees() for why -- kidids_node() assigns each
  ##     missing row by `sample(seq_along(prob), sum(nax), prob = prob)`, an
  ##     independent draw per call. It is drawn twice on different occasions:
  ##     once inside .extree_node(), fixing the rows the node's model was fitted
  ##     on, and again in ctree()'s closing fitted_node() call, fixing
  ##     `tree$fitted`. Nothing ties the two together, so at a near-even `prob`
  ##     roughly half the missing rows land in a different leaf on every
  ##     re-evaluation. attach_leaf_fits() reads `tree$fitted`, so a refitted
  ##     leaf and its siblings can end up describing different partitions, and
  ##     predict() can disagree with coef() on one object.
  ##   * `majority = TRUE` collapses `prob` to an indicator and makes the draw
  ##     deterministic, but the rule it commits to is "every missing row belongs
  ##     to the larger kid" -- deterministic is not the same as correct.
  ##   * Surrogate splits would route by an associated covariate, but this
  ##     package's splitfun refits IGSCA per candidate, so each surrogate
  ##     candidate would cost a two-group refit, and single-covariate trees have
  ##     nothing to surrogate with.
  ##   * MIA would let the split search place NA on a side, which is the most
  ##     defensible of the four, but candidate_partitions() emits no NA-left /
  ##     NA-right variants, so it would work for `.splitter = "native"` only.
  ##
  ## Refusing matches the package's existing stance: processData() errors on
  ## missing indicators rather than dropping rows. Imputing or subsetting is
  ## then the user's decision, made knowingly.
  has_na <- covariates[vapply(data[covariates], anyNA, logical(1))]
  if (length(has_na)) {
    stop2(
      "`.covariates` must be completely observed. The following contain ",
      "missing values: ", paste(has_na, collapse = ", "),
      ". partykit routes a missing row by an unrepeated random draw once ",
      "surrogate splits are off, which doTrees() cannot make reproducible; ",
      "impute or subset before fitting `.object`."
    )
  }
  ## The unordered-factor scan costs 2^(K - 1) - 1 two-group IGSCA fits, so
  ## candidate_partitions() refuses above 11 levels. That refusal fires from
  ## inside partykit's splitfun, i.e. after an arbitrary amount of tree growth
  ## and naming a model-frame column index rather than the user's covariate.
  ## Same limit, checked up front and by name.
  if (!identical(splitter, "native")) {
    too_many <- covariates[vapply(
      data[covariates],
      function(z) is.factor(z) && !is.ordered(z) && nlevels(droplevels(z)) > 11L,
      logical(1)
    )]
    if (length(too_many)) {
      stop2(
        "`.splitter = \"", splitter, "\"` scans every binary grouping of an ",
        "unordered factor, each costing a two-group IGSCA fit. The following ",
        "have more than 11 levels: ", paste(too_many, collapse = ", "),
        ". Collapse them, make them ordered factors, or use ",
        "`.splitter = \"native\"`."
      )
    }
  }
  ## Both surviving `.influence` values read calculateGSCAErrors(), which
  ## returns NA rather than erroring off a non-GSCA fit -- so without this the
  ## failure would surface deep inside the trafo as a node that would not fit.
  if (!identical(args$.approach_weights, "GSCA")) {
    stop2(
      "`.influence = \"", influence, "\"` needs a GSCA fit, but `.object` was ",
      "fitted with .approach_weights = \"", args$.approach_weights,
      "\". The casewise residual statistics are GSCA-specific."
    )
  }
  invisible(TRUE)
}


#' Tuning parameters for [doTrees()]
#'
#' `doTrees()` runs one algorithm --
#' conditional-inference variable selection from libcoin, followed by a
#' cutpoint rule chosen with `.splitter` -- so every parameter below applies to
#' every configuration.
#'
#' @param alpha Significance level a covariate must clear to split a node.
#' @param bonferroni Adjust the node's p-values for the number of covariates
#'   tested. The adjustment partykit applies is Šidák, \eqn{1 - (1 - p)^k}, which
#'   agrees with Bonferroni to first order. `k` is the number of covariates that
#'   returned a p-value at that node, not the number requested. The engine
#'   applies it to whatever the selector returns. Defaults to `TRUE`, matching
#'   [partykit::ctree_control()]: every node scans all covariates, so the
#'   unadjusted p-value is a multiple-comparison statistic reported as if it
#'   were a single test.
#'
#'   Note that "Šidák" is our name for it, not partykit's -- the word appears
#'   nowhere in that package's documentation, which calls the option
#'   "Bonferroni" throughout. `?partykit::ctree_control` documents only the
#'   choice ("`Bonferroni` and `Univariate` relate to p-values from the
#'   asymptotic distribution (adjusted or unadjusted)"), and
#'   `?partykit::ctree` only that the criterion is multiplicity adjusted. The
#'   exponential form is visible solely in the source of partykit's unexported
#'   `.extree_node()`, which multiplies the stored \eqn{\log(1 - p)} by `k` --
#'   i.e. \eqn{\log((1 - p)^k)}. The primary reference for the framework is
#'   Hothorn, Hornik and Zeileis (2006), listed under `?partykit::ctree`.
#' @param minbucket Minimum number of observations in a terminal node. With many
#'   indicators the default admits leaves the model may not fit; see the
#'   `n_fail_leaf` counter on the returned tree.
#' @param minsplit Minimum number of observations required to attempt a split.
#' @param minprob Minimum size of a terminal node as a proportion of its
#'   parent's. partykit raises `minbucket` per node rather than replacing it --
#'   `.extree_node()` computes \eqn{\max(\code{minbucket}, \lceil n_{node}
#'   \times \code{minprob} \rceil)} and hands the raised value to the variable
#'   selector and the cutpoint rule alike, so it constrains the non-native
#'   splitters through `candidate_partitions()` as well as partykit's own scan.
#'   Note that the proportion is of the *node*, not of the sample: at
#'   `minprob = 0.25` a depth-2 leaf can hold a sixteenth of the data. Defaults
#'   to `0.01`, matching [partykit::ctree_control()]; with the default
#'   `minbucket = 30L` it does not bind below n = 3000.
#' @param maxdepth Maximum depth of the tree, the root counting as 0.
#' @param R_test Number of permutations libcoin draws for the
#'   conditional-inference variable-selection test. Drawn only under
#'   `coin_distribution = "approximate"`; ignored entirely under
#'   `"asymptotic"`.
#'
#' @param coin_distribution How the null distribution of the permutation
#'   statistic is evaluated: `"approximate"` draws `R_test` permutation
#'   resamples, `"asymptotic"` uses its limiting distribution. See
#'   `?partykit::ctree_control()` and `?libcoin::LinStatExpCov`.
#' @param intersplit Where to report the break of a *numeric* covariate. `FALSE` is the default in partykit and `TRUE` is the default for semtree.
#'
#' @returns A named `list` of tuning parameters.
#' @seealso [doTrees()]
#' @export
igsca_tree_control <- function(alpha = 0.05,
                               bonferroni = TRUE,
                               minbucket = 30L,
                               minsplit = 2L * minbucket,
                               minprob = 0.01,
                               maxdepth = 3L,
                               R_test = 9999L,
                               coin_distribution = c("approximate", "asymptotic"),
                               intersplit = FALSE) {
  stopifnot(
    "`minprob` must be a single number in [0, 1]" =
      length(minprob) == 1 && is.numeric(minprob) && !is.na(minprob) &&
      minprob >= 0 && minprob <= 1,
    "`R_test` must be a single positive whole number" =
      length(R_test) == 1 && is.numeric(R_test) && !is.na(R_test) &&
      R_test >= 1 && R_test == round(R_test),
    "`intersplit` must be a single TRUE or FALSE" =
      length(intersplit) == 1 && is.logical(intersplit) && !is.na(intersplit)
  )
  list(
    alpha = alpha,
    bonferroni = bonferroni,
    minbucket = as.integer(minbucket),
    minsplit = as.integer(minsplit),
    minprob = minprob,
    maxdepth = as.integer(maxdepth),
    R_test = as.integer(R_test),
    coin_distribution = match.arg(coin_distribution),
    intersplit = intersplit
  )
}


#' Casewise sum of squared GSCA residuals (n x 1) -- the "vec" influence.
#'
#' Not wired up: see the commented switch arm in doTrees(), which is the
#' extension point a second influence function would use.
#' @noRd
influence_vec <- function(E) {
  matrix(rowSums(E^2), ncol = 1L)
}



#' Casewise GSCA squared-residual matrix (N x (J + P), multivariate) -- COIN_mat.
#'
#' Elementwise square of matrix of N cases by (J indicators + P constructs) residuals.
#'
#' @noRd
influence_mat <- function(E) {
  E^2
}


#' Casewise GSCA residual matrix (N x (J + P), multivariate) -- the "resid" influence.
#'
#' The signed residuals of N cases by (J indicators + P constructs)
#' Whereas `influence_mat()` responds to covariates associated with the
#' magnitude of the residuals, this is sensitive to covariates
#' associated with their location (sign/mean shifts).
#'
#' @noRd
influence_resid <- function(E) {
  E
}


#' Refit the tree's model on a subset of the data
#'
#' Replays the argument list of the [csem()] call [doTrees()] was given, with
#' `.data` swapped for the node's rows, so that every node in the tree is
#' estimated exactly the way its root was -- estimator, modes, convergence
#' criterion and all. `.args` is `.object$Information$Arguments`; its `.model`
#' entry is the parsed `cSEMModel`, which [csem()] accepts unchanged.
#'
#' `.id = NULL` yields the pooled single-group fit; `.id = "group"` the MGA fit;
#' assigning `NULL` drops the entry, so the pooled case falls back to [csem()]'s
#' own default.
#'
#' Do NOT reach for `modifyList()` here. It recurses whenever the old and new
#' values are both lists, and a `data.frame` is a list -- so it merges the node's
#' columns into the stored data instead of replacing it, and `[[<-.data.frame`
#' *recycles* rather than errors whenever the node size divides the original.
#' A node of n/2 then fits happily on a duplicated copy of itself.
#'
#' @param .data Data for this node.
#' @param .args Argument list of the original [csem()] call.
#' @param .id Grouping column, or `NULL` for a pooled fit.
#'
#' @returns A `cSEMResults` object.
#' @noRd
fit_csem <- function(.data, .args, .id = NULL) {
  ## Not paranoia: `$<-` coerces an atomic to a list, so passing a model string
  ## here (as every call site used to) yields a list whose unnamed first element
  ## matches csem()'s `.model` by position -- a fit that runs, converges, and
  ## silently uses csem()'s default estimator instead of the object's.
  if (!is.list(.args)) {
    stop2(
      "`.args` must be the argument list of a csem() call, not ",
      class(.args)[1], "."
    )
  }
  .args$.data <- .data
  .args$.id <- .id
  do.call(csem, .args)
}

#' Fit that reports failure instead of throwing
#'
#' @param .data Data for this node.
#' @param .args Argument list of the original [csem()] call.
#' @param .id Grouping column, or `NULL` for a pooled fit.
#'
#' @returns List of the fit (`NULL` on failure) and whether it converged.
#' @noRd
try_fit <- function(.data, .args, .id = NULL) {
  fit <- suppressWarnings(tryCatch(
    fit_csem(.data, .args, .id),
    error = function(e) NULL
  ))
  ok <- !is.null(fit) &&
    isTRUE(tryCatch(csem_converged(fit), error = function(e) FALSE)) 
  list(fit = fit, ok = ok)
}

#' Did every group of this fit pass verify()?
#' @noRd
csem_converged <- function(fit) {
  if (inherits(fit, "cSEMResults_multi")) {
    all(vapply(fit, function(x) sum(verify(x)) == 0, logical(1)))
  } else {
    sum(verify(fit)) == 0
  }
}



#' Best cutpoint for a (list of) covariate(s) based on the type of splitter statistic
#'
#' 'Best' is the candidate partition maximizing whatever `splitter` returns;
#' see partition_stat() for what the shipped kernels score.
#'
#' This function is based off of `partykit:::.split()`.
#' @noRd
argmax_split <- function(
  splitter,
  collector,
  model,
  trafo,
  mf,
  subset,
  whichvar,
  ctrl,
  weights = integer(0)
) {
  ret <- NULL
  if (length(whichvar) == 0) return(ret) 
  for (j in whichvar) { # Presumably whichvar is given in the order of the statistically significant covariates
    z <- mf[[j]]
    if ( # same idiom as in partykit:::.split
      isTRUE(ctrl$multiway) && is.factor(z) && !is.ordered(z) &&
        identical(as.numeric(ctrl$maxsurrogate), 0) &&
        nlevels(droplevels(z[subset])) > 1L
    ) {
      # Placeholder for multiway_split funcitonality (not currently supported)
      ret <- multiway_split(j, z, z[subset], ctrl$minbucket)
    } else {
      sub_j <- subset[!is.na(z[subset])] # Further subset the covariate data on only the non-missing covariate values
      cands <- candidate_partitions(
        j = j,
        z = z,
        zs = z[sub_j],
        minbucket = ctrl$minbucket,
        intersplit = isTRUE(ctrl$intersplit)
      )
      if (!length(cands)) {
        next
      }
      stats <- vapply(
        cands, # tryCatch is within vapply, so we take the best split of those associated with convergence success.
        function(cc) {
          tryCatch(
            splitter(
              model = model,
              mf = mf,
              subset = sub_j,
              goes_left = cc$goes_left,
              ctrl = ctrl
            ),
            error = function(e) NA_real_
          )
        },
        numeric(1)
      )
      ## Counted per covariate, not per node: a kernel that dies on one
      ## covariate but works on the next has to stay visible to
      ## warn_dead_splitter(), which compares the two counters.
      collector$n_split_scan <- collector$n_split_scan + 1L
      if (!any(is.finite(stats))) {
        collector$n_fail_split <- collector$n_fail_split + 1L
        next
      }
      ret <- cands[[which.max(stats)]]$split
    }
    if (!is.null(ret)) {
      break
    }
  }
  return(ret)
}

#' One kid per level of an unordered factor (incomplete)
#'
#' partykit's multiway rule, transcribed from `partykit:::.split()`: levels
#' absent from the node get no kid (`NA`), levels present but smaller than
#' `minbucket` are lumped together into one extra kid rather than dropped, and
#' the resulting ids are re-coded to be consecutive. `NULL` when that leaves a
#' single kid, which is no split at all.
#' @noRd
multiway_split <- function(j, z, zs, minbucket) {
  K <- nlevels(z)
  index <- seq_len(K)
  xt <- tabulate(zs, nbins = K)
  index[xt == 0L] <- NA_integer_
  index[xt > 0L & xt < minbucket] <- K + 1L
  if (length(unique(index)) == 1L) {
    return(NULL)
  }
  partykit::partysplit(
    as.integer(j),
    index = as.integer(unclass(factor(index)))
  )
}

#' Warn when a requested split kernel never produced a usable statistic
#'
#' A kernel that throws is caught inside `argmax_split()` and turned into `NA`,
#' which partykit reads as "no admissible split" -- indistinguishable from a
#' genuinely unsplittable node unless the failed scans are counted. Warn when
#' every scan the kernel was asked for came back empty.
#' @noRd
warn_dead_splitter <- function(collector, splitter) {
  n <- collector$n_split_scan
  if (splitter == "native" || n == 0L || collector$n_fail_split < n) {
    return(invisible(NULL))
  }
  ## n_fail_candidate separates the two ways this happens: > 0 means the kernel
  ## ran and the two-group refits it scores did not converge, which is a
  ## property of the data, not of the kernel.
  cause <- if (collector$n_fail_candidate > 0L) {
    paste0(
      "All ", collector$n_fail_candidate, " candidate partition(s) failed to ",
      "produce a usable two-group fit, so this is most likely the data (or ",
      "`minbucket`) rather than the kernel."
    )
  } else {
    "Check that the kernel runs standalone via partition_stat()."
  }
  warning2(paste0(
    "The '", splitter, "' split kernel produced no usable statistic in any of ",
    "the ", n, " covariate scan(s) it was asked for, so no split point could ",
    "be chosen from it and the tree was grown as if no split were admissible. ",
    cause
  ))
  invisible(NULL)
}


#' Warn that a refit-based splitter compares differently standardized fits
#'
#' The FIT/DLi/DGi kernels compare a statistic from a two-group (multigroup)
#' refit against the pooled fit. csem() standardizes each group's data
#' separately, so the two fits are on different scales and the comparison may
#' not be meaningful. Fires on every non-native call, whether or not a split
#' was made.
#' @noRd
warn_standardized_splitter <- function(splitter) {
  if (splitter %in% c("FIT", "DLi", "DGi")) {
    warning2(
      "The selected splitter may be invalid due to groupwise standardization ",
      "of the data making comparisons between the selected statistic computed ",
      "on the multigroup versus pooled data invalid."
    )
  }
  invisible(NULL)
}


#' Admissible binary partitions of one covariate
#'
#'
#' @param j Column index of the covariate in the model frame.
#' @param z The covariate over all rows, which fixes the factor levels and
#'   level order the emitted `partysplit` is expressed in.
#' @param zs The covariate over this node's non-missing rows.
#' @param minbucket Smallest child either kid may be left with.
#' @param intersplit Report a numeric break at the observed value below the gap
#'   (`FALSE`) or at the midpoint of it (`TRUE`); see [igsca_tree_control()].
#'   Moves `$split` only, never `$goes_left`, so the partition scored is the
#'   same either way. Ignored for ordered and unordered factors, as partykit
#'   ignores it for ordered ones.
#' @return A list of candidate partitions, one per admissible split, each a
#'   list with `$split` (a `partysplit`) and `$goes_left` (the logical vector
#'   over `zs` saying which of the node's rows go to the first kid). Empty when
#'   the covariate is constant in the node or every cut violates `minbucket`.
#'
#' @examples
#' ## Numeric: one cut per distinct value except the largest, `zs <= ct`.
#' zn <- c(1, 2, 2, 3, 5, 8)
#' candidate_partitions(1L, zn, zn, minbucket = 1L)
#'
#' ## Same partitions, breaks reported at the midpoints instead.
#' candidate_partitions(1L, zn, zn, minbucket = 1L, intersplit = TRUE)
#'
#' ## Ordered: K - 1 cumulative level sets; the break is an index into
#' ## levels(z), so it stays comparable across nodes.
#' zo <- factor(c("lo", "lo", "mid", "hi", "hi"),
#'              levels = c("lo", "mid", "hi"), ordered = TRUE)
#' candidate_partitions(2L, zo, zo, minbucket = 1L)
#'
#' ## Unordered: all 2^(K - 1) - 1 bipartitions, carried in `index` rather
#' ## than `breaks`; 1 = first kid, 2 = second.
#' zf <- factor(c("a", "a", "b", "b", "c", "c"))
#' candidate_partitions(3L, zf, zf, minbucket = 1L)
#'
#' ## Nothing to split on.
#' candidate_partitions(1L, zn, rep(2, 4), minbucket = 1L)
#' @noRd
candidate_partitions <- function(j, z, zs, minbucket, intersplit = FALSE) {

  # Returns only candidate partitions whose child nodes would have a sample size that is greater than or equal to the minbucket.
  keep_min <- function(cands) {
    Filter( 
      function(cc) {
        nl <- sum(cc$goes_left)
        nl >= minbucket && (length(zs) - nl) >= minbucket
      },
      cands
    )
  }

  if (is.numeric(z) && !is.factor(z)) {
    uz <- sort(unique(zs))

    if (length(uz) < 2L) {
      return(list())
    }
    # Vector of cut points in uz
    cuts <- uz[-length(uz)] # Equivalent to uz[1:(length(uz)-1)]

    # Where the break is *reported*. `cuts` stays on the observed value under
    # either setting, because it is what goes_left below is built from, and
    # moving that would move the partition the kernels are scoring.
    #
    # As done in score-based semtree  for continuous covariates using the sctest_continuous() function https://github.com/brandmaier/semtree/blob/e1b95f65b271867f42a516d4e3cf09eca6efc253/R/sctest_continuous.R#L72-L74,
    # called through the ScoreSplit function https://github.com/brandmaier/semtree/blob/e1b95f65b271867f42a516d4e3cf09eca6efc253/R/scoreSplit.R#L108-L114.
    #
    # ctree does not do cutpoints by default (cf. the Wind cut in below)
    # plot(ctree(Ozone ~ ., subset(airquality, !is.na(Ozone))))
    brks <- if (intersplit) {
      # cuts is the low-point. uz[-1L] is the upper point
      mid <- (cuts + uz[-1L]) / 2
      # In the rare case that two doubles are adjacent, then the above midpoint operation is inappropriate. This ifelse should correct things. That's because the midpoint would round up.
      # a <- 1 - .Machine$double.eps/2 
      # b <- 1
      # ab <- (a + b)/2
      # identical(ab, b)
      # identical(ab, a)
      ifelse(mid < uz[-1L], yes = mid, no = cuts)
    } else {
      cuts
    }

    cands <- lapply(seq_along(cuts), function(i) {
      list(
        goes_left = zs <= cuts[i],
        split = partykit::partysplit(
          varid = as.integer(j),
          breaks = as.double(brks[i]), # Where to cut
          index = 1L:2L, # How to number the different parts
          right = TRUE # So cut is (-Inf, brks[i]] and zs <= cuts[i] goes left
        )
      )
    }) |>
      keep_min()

    return(cands)
  } else if (is.ordered(z)) {
    levs <- levels(droplevels(zs))
    K <- length(levs)
    if (K < 2L) {
      return(list())
    }
    cands <- lapply(1L:(K - 1L), function(i) {
      list(
        goes_left = zs %in% levs[1L:i], 
        split = partykit::partysplit(
          varid = as.integer(j),
          breaks = as.integer(match(levs[i], levels(z))),
          index = 1L:2L,
          right = TRUE 
        )
      )
    }) |>
      keep_min()

    return(cands)
  } else if (is.factor(z)) {
    
    zs <- droplevels(zs)
    levs <- levels(zs)
    K <- length(levs)

    if (K < 2L) {
      return(list())
    }

    # Maximum number of levels in a nominal covariate.
    # 11 levels is 1023 fits for one covariate at one node.
    if (K > 11L) {
      stop2(
        "Scanning the unordered factor in column ", j, " would take 2^", K - 1L,
        " - 1 candidate partitions, each costing a two-group IGSCA fit. ",
        "Collapse it to 11 levels or fewer, make it an ordered factor, or use ",
        "`.splitter = \"native\"`."
      )
    }
    # The covariate's FULL level set, including levels absent from this node --
    # the partysplit's index has to be expressed over it, not over levs.
    observed_levs <- levels(z)
    # boomer::boom(match(levs, observed_levs))
    pos <- match(levs, observed_levs) # Gives the mapping of zs (levs) to z (observed_levs)

    # Taken from partykit:::mob_grow_getlevels(), GPL-2 and GPL-3 License
    ## Stirling number of the second kind S(K, n = 2)
    mi <- 2L^(K - 1L) - 1L
    indx <- matrix(0L, nrow = mi, ncol = K, dimnames = list(NULL, levs))
    for (i in 1L:mi) {
        ii <- i
        for (l in 1L:K) {
            indx[i, l] <- ii%%2L
            ii <- ii%/%2L
        }
    }
    storage.mode(indx) <- "logical"
    
    cands <- lapply(seq_len(mi), function(m) {
      sel <- unname(indx[m, ]) 
      idx <- rep(NA_integer_, length(observed_levs)) 
      idx[pos] <- ifelse(sel, 1L, 2L) # goes_left is 1L, the rest is 2L or NA_integer_
      list(
        # Uses vector recycling to get the corresponding true/false values
        goes_left = sel[as.integer(zs)],
        split = partykit::partysplit(
          varid = as.integer(j),
          index = idx
        )
      )
    }) |>
      keep_min()

    return(cands)
  } else {
    warning2("Covariate ", j, " is of an invalid data type. Please see candidate_partitions() for what is supported.")
    return(list())
  }
}

#' Counters for the failures hit while growing one tree
#' @noRd
new_collector <- function() {
  e <- new.env(parent = emptyenv())
  e$root_seen <- FALSE      # first trafo call = root fit (full vs node fail)
  e$n_fail_full <- 0L
  e$n_fail_node <- 0L
  e$n_fail_candidate <- 0L
  e$n_split_scan <- 0L
  e$n_fail_split <- 0L
  e$n_fail_leaf <- 0L
  e$failed_subsets <- list()  # row sets whose trafo fit already failed
  e
}




#' Remember / recall a node whose trafo fit already failed
#'
#' partykit drops a node's info entirely when the trafo fails there
#' (`updatetrafo()` returns `NULL`, so `.extree_node()` returns a bare
#' `partynode`), which makes such a leaf indistinguishable from one the trafo
#' never visited. Fingerprinting the row set is what lets `attach_leaf_fits()`
#' tell them apart.
#' @noRd
record_failed_subset <- function(collector, subset) {
  collector$failed_subsets[[length(collector$failed_subsets) + 1L]] <-
    as.integer(subset)
  invisible(NULL)
}

#' @noRd
subset_failed <- function(collector, rows) {
  rows <- as.integer(rows)
  any(vapply(collector$failed_subsets, identical, logical(1), rows))
}


#' Fit the IGSCA model at every terminal node and attach it to the tree
#'
#' partykit only calls the trafo at nodes it *attempts to split*, so leaves come
#' back with `info = NULL` and every leaf-reading method sees nothing.
#'
#' Costs one IGSCA fit per leaf that does not already have one. Failures are
#' counted into `collector$n_fail_leaf` and leave `converged = FALSE` on that
#' node.
#'
#' Not every leaf has `info = NULL` to begin with: a node partykit attempted to
#' split and then left terminal keeps the criteria of that test. The fits are
#' therefore merged into whatever is already there rather than replacing it, so
#' those criteria survive for [root_criteria()] and for node inspection.
#' @noRd
attach_leaf_fits <- function(tree, mf, args, indicators, collector) {
  ids <- partykit::nodeids(tree, terminal = TRUE)
  
  leaf <- tree$fitted[["(fitted)"]]

  ## as.list()/as.partynode() is partykit's own round-trip and is identity-
  ## preserving when the info is left alone, so only the leaves change.
  nd <- as.list(partykit::node_party(tree))
  names(nd) <- vapply(nd, function(n) as.character(n$id), character(1))

  fits <- lapply(ids, function(id) {
    
    have <- nd[[as.character(id)]]$info
    if (isTRUE(have$converged) && !is.null(have$object)) {
      return(NULL)
    }
    rows <- which(leaf == id)
    ## Already failed in the trafo: the refit is deterministic, so it would fail
    ## again and book one event into n_fail_leaf on top of n_fail_full/n_fail_node.
    if (subset_failed(collector, rows)) {
      return(list(
        nobs = length(rows),
        converged = FALSE,
        objfun = NA_real_,
        object = NULL
      ))
    }
    ft <- try_fit(mf[rows, indicators, drop = FALSE], args)
    if (!ft$ok) {
      collector$n_fail_leaf <- collector$n_fail_leaf + 1L
      return(list(
        nobs = length(rows),
        converged = FALSE,
        objfun = NA_real_,
        object = NULL
      ))
    }
    E <- tryCatch(calculateGSCAErrors(ft$fit), error = function(e) NULL)
    list(
      nobs = length(rows),
      converged = TRUE,
      objfun = if (is.null(E)) NA_real_ else sum(E^2),
      object = ft$fit
    )
  })
  
  names(fits) <- as.character(ids)

  for (i in seq_along(nd)) {
    key <- as.character(nd[[i]]$id)
    if (is.null(nd[[i]]$kids) && !is.null(fits[[key]])) { # Makes sure that we're not over-writing already fitted models or inner nodes
      info <- as.list(nd[[i]]$info)
      info[names(fits[[key]])] <- fits[[key]] # merge, don't replace: the node's criteria must survive
      nd[[i]]$info <- info
    }
  }
  tree$node <- partykit::as.partynode(nd)
  tree
}

#' Strip the fitted cSEMResults objects from a grown tree's inner nodes
#'
#' Every inner node's info carries a full `cSEMResults` object, because
#' `saveinfo = TRUE` persists whatever the trafo returned and the trafo must
#' return it (`saveinfo = TRUE` in doTrees()'s ctree_control() call persists
#' whatever the trafo returned). A `maxdepth = 3` tree can therefore
#' retain up to seven of them. This drops those payloads after growing, leaving
#' the criteria, `nobs` and `objfun` intact. Terminal nodes are untouched, so
#' the leaf fits attached by `attach_leaf_fits()` survive.
#'
#' @noRd
drop_inner_node_objects <- function(tree) {
  nd <- as.list(partykit::node_party(tree))
  for (i in seq_along(nd)) {
    if (!is.null(nd[[i]]$kids) && !is.null(nd[[i]]$info$object)) {
      nd[[i]]$info$object <- NULL
    }
  }
  tree$node <- partykit::as.partynode(nd)
  tree
}

#' Get root-node criteria of igsca tree
#'
#' Root-node criteria matrix as stored by extree/ctree (saveinfo = TRUE):
#' columns = tested covariates (all-NA columns dropped by extree), rows
#' "statistic" / "p.value" (both raw scale) / "criterion" (log(1 - p) with
#' extree's own statistic-rank tie-break already added). Under
#' `bonferroni = TRUE` the reported p-values are the Šidák-adjusted ones -- the
#' engine adjusts before it stores, so this is the quantity that was actually
#' compared against `alpha`, not the per-covariate p-value.
#'
#' Present whether or not the root went on to split: a root that tested every
#' covariate and rejected none still reports the criteria that made it stop.
#'
#' `NULL` whenever no test ran, which is *not* the same as a failed fit.
#' `partykit:::.extree_node()` returns a bare node carrying no info on four
#' paths: the root trafo failed (`n_fail_full` is 1), `maxdepth` is 0,
#' fewer rows than `minsplit`, or every covariate returned an NA criterion
#' (e.g. all of them constant). Only the first sets `n_fail_full`, so `NULL`
#' criteria on their own do not imply a failure.
#'
#' @param tree A tree returned by [doTrees()].
#' @returns The root node's criteria `matrix`, or `NULL` if no test ran.
#' @seealso [doTrees()]
#' @importFrom partykit info_node node_party
#' @export
root_criteria <- function(tree) {
  info <- partykit::info_node(partykit::node_party(tree))
  if (is.null(info)) {
    return(NULL)
  }
  info$criterion
}

#' Per-node parameter estimates of an igsca tree
#'
#' Reports the number of observations and the parameter estimates of each
#' node's fit, one column per estimate. The estimates are those of [tidy()]
#' applied to the node's `cSEMResults`, named by that node's `term`. 
#'
#'
#' @param object A tree returned by [doTrees()].
#' @param node Node ids to report. Defaults to the terminal nodes.
#' @param parameters Which parameter estimates to report. Passed on to
#'   [tidy()], which validates it. Defaults to `"all"`. The effect estimates
#'   are not available here; see below.
#' @param drop If `TRUE` (the default), a single-node result is simplified from
#'   a one-row matrix to a named vector.
#' @param ... Ignored.
#'
#' @returns A `matrix` whose first column is `nobs` and whose remaining columns
#'   are one parameter estimate each, one row per node, row names being the
#'   node ids; a named vector when one node is requested and `drop = TRUE`.
#' @seealso [doTrees()], [tidy()]
#' @export
#' @importFrom partykit nodeids info_node nodeapply
coef.igsca_tree <- function(object, node = NULL, parameters = "all",
                            drop = TRUE, ...) {
  if (identical(parameters, "Effect_estimates")) {
    stop2(
      "`parameters = \"Effect_estimates\"` is not supported by coef(): an ",
      "indirect or total effect carries the same term as the path of the ",
      "same name, so its estimates cannot be told apart by column name. ",
      "Use tidy() on a node's fit for those."
    )
  }
  if (is.null(node)) {
    node <- partykit::nodeids(object, terminal = TRUE)
  }
  rows <- partykit::nodeapply(object, ids = node, FUN = function(n) {
    i <- partykit::info_node(n)
    nobs <- if (is.null(i$nobs)) NA_real_ else as.numeric(i$nobs)
    
    if (is.null(i$object)) {
      return(c(nobs = nobs))
    }
    est <- tidy(i$object, parameters = parameters)
    
    est <- est[!est$op %in% c("Indirect_effect", "Total_effect"), ]
    c(
      nobs = nobs,
      stats::setNames(as.numeric(est$estimate), est$term)
    )
  })
  
  cols <- unique(unlist(lapply(rows, names), use.names = FALSE))
  cf <- do.call(
    "rbind",
    lapply(rows, function(r) {
      out <- stats::setNames(rep(NA_real_, length(cols)), cols)
      out[names(r)] <- r
      out
    })
  )
  rownames(cf) <- as.character(node)
  ## Not drop(): that also collapses a single-column result, so a tree whose
  ## every leaf refit failed (nobs the only column) would come back as a vector.
  if (drop && nrow(cf) == 1L) {
    cf[1L, ]
  } else {
    cf
  }
}

#' Plot an igsca tree
#'
#' Draws the tree with a terminal panel reporting each leaf's `nobs` and
#' `objfun`. A leaf whose fit failed prints `?` rather than an empty box.
#'
#' @param x A tree returned by [doTrees()].
#' @param terminal_panel Panel function for the terminal nodes. Defaults to the
#'   `nobs`/`objfun` panel described above.
#' @param FUN Formatting function applied to each leaf's info before printing.
#' @param tp_args Arguments passed on to `terminal_panel`.
#' @param ... Passed to [partykit::plot.party()].
#'
#' @returns Called for the plot it draws. The return value is
#'   [partykit::plot.party()]'s and is not meaningful.
#' @seealso [doTrees()]
#' @export
plot.igsca_tree <- function(x, terminal_panel = NULL, FUN = NULL, tp_args = NULL, ...) {
  if (is.null(terminal_panel)) {
    if (is.null(FUN)) {
      FUN <- function(info) {
        ## info is NULL for a node the trafo never reached and objfun is NA
        ## when the leaf refit failed; sprintf() on NULL yields character(0),
        ## which silently draws an empty box, so both are shown explicitly.
        c(
          sprintf("n = %s", if (is.null(info$nobs)) "?" else info$nobs),
          sprintf(
            "SSR = %s",
            if (is.null(info$objfun)) "?" else format(info$objfun, digits = 4L)
          )
        )
      }
    }
    terminal_panel <- do.call(
      partykit::node_terminal,
      c(list(obj = x, FUN = FUN), tp_args)
    )
    tp_args <- NULL
  }
  partykit::plot.party(x, terminal_panel = terminal_panel, tp_args = tp_args, ...)
}

#' Grouping column partition_stat() adds to a node's data and passes csem() as
#' `.id`. See doTrees(), which refuses data already carrying this name.
#' @noRd
TREE_GROUP_COL <- "TREETEMPGROUP"

#' Observed statistic for one candidate partition
#'
#' `stat_kind` is "FITdiff" or one of ndt_dists()'s distance names. Only the
#' indicator-level distances have split kernels; DGc/DLc are reachable by
#' calling this directly.
#' @noRd
partition_stat <- function(stat_kind, model, mf, subset, goes_left, ctrl) {
  
  stat_kinds <- c("FITdiff", "DGc", "DGi", "DLc", "DLi")
  if (
    !(length(stat_kind) == 1L && is.character(stat_kind) &&
        stat_kind %in% stat_kinds)
  ) {
    stop2(
      "The following error occured in the partition_stat() function:\n",
      "`stat_kind` must be one of ", paste(stat_kinds, collapse = ", "), "."
    )
  }
  coll <- ctrl$collector
  ## Two groups, always: the statistic is a pooled-vs-2-group comparison
  d <- mf[subset, ctrl$indicators, drop = FALSE]
  d[[TREE_GROUP_COL]] <- factor(ifelse(goes_left, 1L, 2L), levels = c(1L, 2L))
  mga <- try_fit(d, ctrl$args, .id = TREE_GROUP_COL)
  if (!mga$ok) {
    coll$n_fail_candidate <- coll$n_fail_candidate + 1L
    return(NA_real_)
  }
  if (stat_kind == "FITdiff") {
    if (is.null(model$object)) {
      return(NA_real_)
    }
    val <- tryCatch(
      calculateFIT(mga$fit) - calculateFIT(model$object), # model$object is the parent
      error = function(e) NULL
    )
    ## Mirrors the distance branch below: FIT is 1 - SS_unexplained/SS_total, so
    ## a degenerate node yields NaN/Inf with no error, and an Inf would win
    ## which.max() in argmax_split() outright.
    if (is.null(val) || !is.finite(val)) {
      coll$n_fail_candidate <- coll$n_fail_candidate + 1L
      return(NA_real_)
    }
    return(val)
  }
  
  ds <- tryCatch(
    {
      if (is.null(model$object)) {
        return(NA_real_)
      } else {
        ## The pooled blocks are labelled with the group names the multigroup
        ## blocks will carry, so ndt_dists()' dimname assertion has something to
        ## check. Here that is c("1", "2") -- the levels of TREE_GROUP_COL --
        ## which is what the replication branch would have used anyway.
        ndt_dists(
          Sc_pool = bdiagFit(model$object, .n_blocks = 2L, .type_vcv = "construct",
                             .block_names = names(mga$fit)),
          Si_pool = bdiagFit(model$object, .n_blocks = 2L, .type_vcv = "indicator",
                             .block_names = names(mga$fit)),
          mga_fit = mga$fit,
          dists = stat_kind
        )
      }
    },
    error = function(e) NULL
  )
  if (is.null(ds)) {
    coll$n_fail_candidate <- coll$n_fail_candidate + 1L
    return(NA_real_)
  }
  val <- unname(ds[stat_kind])
  ## A non-finite value here means this candidate's statistic could not be computed.
  if (!is.finite(val)) {
    coll$n_fail_candidate <- coll$n_fail_candidate + 1L
    return(NA_real_)
  }
  val
}

#' Split kernel: FIT difference at one candidate partition.
#' @noRd
split_max_fitdiff <- function(model, mf, subset, goes_left, ctrl) {
  partition_stat("FITdiff", model, mf, subset, goes_left, ctrl)
}

#' Split kernel: geodesic indicator-VCV distance at one candidate partition.
#' @noRd
split_max_dgi <- function(model, mf, subset, goes_left, ctrl) {
  partition_stat("DGi", model, mf, subset, goes_left, ctrl)
}

#' Split kernel: squared-Euclidean indicator-VCV distance at one candidate partition.
#' @noRd
split_max_dli <- function(model, mf, subset, goes_left, ctrl) {
  partition_stat("DLi", model, mf, subset, goes_left, ctrl)
}


#' The pooled-vs-MGA distances for one MGA fit, given the precomputed
#' replicated-block pooled VCVs.
#'
#' `dists` names the distances actually wanted.
#' @noRd
ndt_dists <- function(Sc_pool, Si_pool, mga_fit,
                      dists = c("DGc", "DGi", "DLc", "DLi")) {
  
  all_dists <- c("DGc", "DGi", "DLc", "DLi")
  stopifnot(
    "`dists` must be a non-empty subset of DGc/DGi/DLc/DLi" =
      length(dists) > 0L && is.character(dists) && all(dists %in% all_dists)
  )

  out <- c(DGc = NA_real_, DGi = NA_real_, DLc = NA_real_, DLi = NA_real_)

  Sc_mga <- if (any(c("DGc", "DLc") %in% dists)) {
    bdiagFit(mga_fit, .type_vcv = "construct")
  }
  Si_mga <- if (any(c("DGi", "DLi") %in% dists)) {
    bdiagFit(mga_fit, .type_vcv = "indicator")
  }

  ## calculateDG()/calculateDL() index positionally and never read dimnames, so
  ## they return a number for a wrong `.n_blocks`, a group whose model carries a
  ## different indicator set, a construct-versus-indicator mix-up and a flipped
  ## group order alike. Matching dimnames is the only thing that ties the pooled
  ## matrix -- built by the caller -- to the multigroup one built here; callers
  ## align them by passing bdiagFit()'s `.block_names`.
  if (!is.null(Sc_mga)) {
    stopifnot(
      "`Sc_pool` and the multigroup construct VCV must have identical dimnames" =
        identical(dimnames(Sc_pool), dimnames(Sc_mga))
    )
  }
  if (!is.null(Si_mga)) {
    stopifnot(
      "`Si_pool` and the multigroup indicator VCV must have identical dimnames" =
        identical(dimnames(Si_pool), dimnames(Si_mga))
    )
  }

  ## real_scalar() forces a plain double. This is necessary because calculateDG() can
  ## return a complex scalar, which would silently convert the type of data of every other 
  ## distance. 
  ##
  ## This happens because calculateDG() eigen-decomposes solve(S) %*% Sigma_hat, a NON-symmetric
  ## product, so its eigenvalues are not guaranteed real: it can return a COMPLEX
  ## scalar with no error and no warning, and log() of a negative eigenvalue returns NaN.
  real_scalar <- function(x) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x)) {
    return(NA_real_)
  }
    as.double(x)
  }
  if ("DGc" %in% dists) { # geodesic,  construct
    out[["DGc"]] <- calculateDG(.matrix1 = Sc_pool, .matrix2 = Sc_mga) |> 
      real_scalar()
  }
  if ("DGi" %in% dists) { # geodesic,  indicator
    out[["DGi"]] <- calculateDG(.matrix1 = Si_pool, .matrix2 = Si_mga) |> 
      real_scalar()
  }
  if ("DLc" %in% dists) { # sq-Euclid, construct
    out[["DLc"]] <- calculateDL(.matrix1 = Sc_pool, .matrix2 = Sc_mga) |> 
      real_scalar()
  }
  if ("DLi" %in% dists) { # sq-Euclid, indicator
    out[["DLi"]] <- calculateDL(.matrix1 = Si_pool, .matrix2 = Si_mga) |> 
      real_scalar()
  }

  return(out)
}