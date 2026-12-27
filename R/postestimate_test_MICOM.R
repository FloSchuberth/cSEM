#' Test measurement invariance of composites
#' 
#' \lifecycle{stable}
#'
#' The function performs the permutation-based test for measurement invariance 
#' of composites across groups proposed by \insertCite{Henseler2016;textual}{cSEM}. 
#' According to the authors assessing measurement invariance in composite 
#' models can be assessed by a three-step procedure. The first two steps 
#' involve an assessment of configural and compositional invariance. 
#' The third step involves mean and variance comparisons across groups. 
#' Assessment of configural invariance is qualitative in nature and hence 
#' not assessed by the [testMICOM()] function. 
#' 
#' In Step 2, composite scores are computed from the standardized pooled 
#' indicator data, as the weights refer to standardized indicators. Hence, the 
#' test statistic is invariant to linear transformations of an indicator that 
#' are applied identically in all groups. In Step 3, two-sided p-values are 
#' computed from the equal-tailed permutation distribution, which corresponds 
#' to the percentile interval used by \insertCite{Henseler2016;textual}{cSEM}.
#' 
#' All p-values are computed with the correction of 
#' \insertCite{Phipson2010;textual}{cSEM}, i.e., (number of permutation values 
#' at least as extreme as the observed one + 1) / (number of permutation runs + 1), 
#' so that they never equal 0.
#' 
#' The significance level(s) are set by `.alpha`. For each level, the 
#' corresponding quantile of the Step 2 permutation distribution, the 
#' corresponding percentile interval of the Step 3 permutation distributions, 
#' and the test decisions are returned. `.alpha` does not affect the test 
#' statistics or the p-values.
#' 
#' As [testMICOM()] requires at least two groups, `.object` must be of 
#' class `cSEMResults_multi`. As of version 0.2.0 of the package, [testMICOM()] 
#' does not support models containing second-order constructs. [testMICOM()] is 
#' not applicable if categorical indicators are involved, i.e., 
#' if polychoric or polyserial correlations are used (e.g., OrdPLS), as the 
#' weights then refer to the latent response variables underlying the 
#' categorical indicators.
#'  
#' It is possible to compare more than two groups, however, multiple-testing 
#' issues arise in this case. To adjust p-values in this case several p-value 
#' adjustments are available via the `.approach_p_adjust` argument. 
#' 
#' The remaining arguments set the number of permutation runs to conduct 
#' (`.R`), the random number seed (`.seed`), 
#' instructions how inadmissible results are to be handled (`.handle_inadmissibles`),
#' and whether the function should be verbose in a sense that progress is printed
#' to the console.
#'
#' The number of permutation runs defaults to `args_default()$.R` for 
#' performance reasons. According to \insertCite{Henseler2016;textual}{cSEM} 
#' the number of permutations should be at least 5000 for assessment to be 
#' sufficiently reliable.
#'
#' @usage testMICOM(
#'  .object               = NULL,
#'  .alpha                = 0.05,
#'  .approach_p_adjust    = "none",
#'  .handle_inadmissibles = c("drop", "ignore", "replace"), 
#'  .R                    = 499,
#'  .seed                 = NULL,
#'  .verbose              = TRUE
#'  )
#'
#' @inheritParams csem_arguments
#'
#' @return 
#' A named list of class `cSEMTestMICOM` containing the following list elements:
#' \describe{
#' \item{`$Step2`}{A list containing the results of the test for compositional 
#'   invariance (Step 2): the test statistic c (`Test_statistic`), the lower 
#'   `.alpha`-quantiles of its permutation distribution (`Critical_value`, one row 
#'   per significance level, not adjusted for multiple comparisons; computed as 
#'   order statistics so that c below the quantile is equivalent to an unadjusted 
#'   p-value of at most `.alpha`; `-Inf` if too few permutation runs are available 
#'   to reject at that level), the p-values (`P_value`), the test decisions 
#'   (`Decision`, `TRUE` if the null hypothesis is not rejected), and the 
#'   permutation values (`Bootstrap_values`).}
#' \item{`$Step3`}{A list containing the results of the test for mean and variance 
#'   equality (Step 3). For both `$Mean` and `$Var`: the test statistic 
#'   (`Test_statistic`), the p-values (`P_value`), the test decisions 
#'   (`Decision`, `TRUE` if the null hypothesis is not rejected), and the 
#'   percentile intervals of the permutation distribution at `.alpha/2` and 
#'   `1 - .alpha/2` (`Permutation_interval`, not adjusted for multiple comparisons).}
#' \item{`$Information`}{A list of additional information on the test.}
#' }
#'
#' @references
#'   \insertAllCited{}
#'
#' @example inst/examples/example_testMICOM.R
#' 
#' @seealso [csem()], [cSEMResults], [testOMF()], [testMGD()]
#' 
#' @export
#'

testMICOM <- function(
  .object               = NULL,
  .alpha                = 0.05,
  .approach_p_adjust    = "none",
  .handle_inadmissibles = c("drop", "ignore", "replace"),
  .R                    = 499,
  .seed                 = NULL,
  .verbose              = TRUE
) {
  
  # Match arguments
  .handle_inadmissibles <- match.arg(.handle_inadmissibles)
  # Implementation is based on:
  # Henseler et al. (2016) - Testing measurement invariance of composites using
  #                          partial least squares
  
  # Check and order significance levels
  if(!is.numeric(.alpha) || length(.alpha) == 0 || anyNA(.alpha) || 
     any(.alpha <= 0 | .alpha >= 1)) {
    stop2(
      "The following error occured in the `testMICOM()` function:\n",
      "`.alpha` must be a numeric vector with values strictly between 0 and 1.")
  }
  .alpha <- sort(unique(.alpha))
  
  
  # Check number of permutation runs
  if(!is.numeric(.R) || length(.R) != 1 || is.na(.R) || .R < 1 || .R %% 1 != 0) {
    stop2(
      "The following error occured in the `testMICOM()` function:\n",
      "`.R` must be a positive integer.")
  }
  
  # Check p-value adjustment(s)
  if(!all(.approach_p_adjust %in% stats::p.adjust.methods)) {
    stop2(
      "The following error occured in the `testMICOM()` function:\n",
      "Unknown p-value adjustment: ", 
      paste0(setdiff(.approach_p_adjust, stats::p.adjust.methods), collapse = ", "), ".")
  }
  
  if(.verbose) {
    cat(rule(center = "Test for measurement invariance based on Henseler et al (2016)",
             line = "bar3"), "\n\n")
  }
  
  ## If second-order
  if(inherits(.object, "cSEMResults_2ndorder")) {
    
    stop2("Currently, second-order models are not supported by `testMICOM()`.")
    
  } else {
    ### Checks and errors ========================================================
    ## Check if at least two groups are present
    if(!inherits(.object, "cSEMResults_multi")) {
      stop2(
        "The following error occured in the `testMICOM()` function:\n",
        "At least two groups required."
      )
    } 
    
    # MICOM is not applicable if categorical indicators are involved (e.g., OrdPLS)
    cor_types <- unique(unlist(lapply(.object, function(x) {
      x$Information$Type_of_indicator_correlation
    })))
    if(any(tolower(cor_types) %in% c("polychoric", "polyserial"))) {
      stop2(
        "The following error occured in the `testMICOM()` function:\n",
        "`testMICOM()` is not applicable if polychoric or polyserial correlations are used\n",
        "(e.g., OrdPLS). The weights refer to the latent response variables underlying\n",
        "the categorical indicators, not to the observed indicators.")
    }
    
    if(sum(unlist(verify(.object))) != 0) {
      stop2(
        "The following error occured in the `testMICOM()` function:\n",
        "Initial estimation results for at least one group are inadmissible.\n", 
        "See `verify(.object)` for details.")
    }
    
    
    if(.verbose & all(.object[[1]]$Information$Model$construct_type == "Common factor")) {
      warning2(
        "The following warning occured in the `testMICOM()` function:\n",
        "All constructs are modelled as common factors.\n",
        "Test results are only meaningful for composite models!")
    }
    
    if(.verbose && length(.object) > 2 && any(.approach_p_adjust == "none")) {
      warning2(
        "The following warning occured in the `testMICOM()` function:\n",
        "Comparing more than two groups inflates the familywise error rate.\n",
        "Consider adjusting p-values via `.approach_p_adjust`, e.g., \"bonferroni\".")
    }
    
    # if(.approach_p_adjust != 'none'){
    #   stop2("P-value adjustment to control the familywise error rate not supported yet.")
    # }
    
    ### Preparation ==============================================================
    # Collect initial arguments (from the first object, but could be any other)
    arguments <- .object[[1]]$Information$Arguments
    
    # Collect the original (unstandardized) dataset that are supplied by the user from the individual cSEM objects
    X_list <- lapply(.object, function(x) x$Information$Arguments$.data)
    
    # Clean the individual datasets using processData()
    X_list_processed <- lapply(X_list, processData,
                               .model = .object[[1]]$Information$Model,
                               .instruments = NULL)
    
    # Put individual datasets together
    X_pooled <- do.call(rbind, X_list_processed)
    
    # Keep a data.frame (as.matrix() would turn factor columns into characters).
    X <- X_pooled
    
    # Weights refer to standardized indicators (see foreman()). Hence, the 
    # composite scores for Step 2 are computed from the standardized pooled data.
    # This makes c invariant to rescaling an indicator identically in all groups.
    X_pooled_std <- scale(data.matrix(X_pooled))
    
    
    # Create a vector "id" to be used to randomly select groups (permutate) and
    # set id as an argument in order to identify the groups.
    # X_list <- lapply(.object, function(x) x$Information$Arguments$.data)
    id <- rep(1:length(X_list), sapply(X_list, nrow))
    arguments[[".id"]] <- "id"
    
    ### Step 1 - Configural invariance ===========================================
    
    # Has to be assessed by the user prior to using the testMICOM function. See
    # the original paper for details.
    
    ### Step 2 - Compositional invariance ========================================
    # Procedure: see page 414 and 415 of the paper
    ## Compute proxies/scores using the standardized pooled data 
    
    H <- lapply(.object, function(x) X_pooled_std %*% t(x$Estimates$Weight_estimates))
    
    ## Compute the correlation of the scores for all group combinations
    # Get the scores for all group combinations
    H_combn <- utils::combn(H, 2, simplify = FALSE)
    
    # Compute the correlation c for each group combination
    c <- lapply(H_combn, function(x) diag(cor(x[[1]], x[[2]])))
    
    # Set the names for each group combination
    names(c) <- utils::combn(names(.object), 2, FUN = paste0, 
                             collapse = "_", simplify = FALSE)
    
    ## Permutation ---------------------------------------------------------------
    # Start progress bar
    # if(.verbose){
    #   pb <- txtProgressBar(min = 0, max = .R, style = 3)
    # }
    
    # Save old seed (if it exists) and restore on exit!
    # This is important since users may have
    # set a seed before, in which case the global seed would be
    # overwritten if not explicitly restored.
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      on.exit(assign(".Random.seed", old_seed, envir = .GlobalEnv), add = TRUE)
    }
    
    ## Create seed if not already set
    if(is.null(.seed)) {
      set.seed(seed = NULL)
      # Note (08.12.2019): Its crucial to call set.seed(seed = NULL) before
      # drawing a random seed out of .Random.seed. If set.seed(seed = NULL) is not
      # called sample(.Random.seed, 1) would result in the same random seed as
      # long as .Random.seed remains unchanged. By resetting the seed we make 
      # sure that sample draws a different element everytime it is called.
      .seed <- sample(.Random.seed, 1)
    }
    ## Set seed
    set.seed(.seed)
    
    ## Calculate reference distribution
    ref_dist         <- list()
    n_inadmissibles  <- 0
    n_errors         <- 0
    first_error      <- NULL
    counter <- 0
    progressr::with_progress({
      progress_bar_csem <- progressr::progressor(along = 1:.R)
      repeat{
        # Counter
        counter <- counter + 1
        progress_bar_csem(message = sprintf("Permutation run = %g", counter))
        
        # Permutate data
        X_temp    <- X
        X_temp$id <- sample(id)
        
        # Replace the old dataset by the new permutated dataset
        arguments[[".data"]] <- X_temp
        
        # Estimate model, check admissibility, and compute test statistic.
        # Catch errors (e.g., singular subsamples) so permutation continues.
        run_res <- tryCatch({
          Est_temp <- do.call(csem, arguments)   
          
          # Check status
          status_code <- sum(unlist(verify(Est_temp)))
          if(is.na(status_code)) {
            status_code <- 1
          }
          
          # Distinguish depending on how inadmissibles should be handled
          if(status_code == 0 | (status_code != 0 & .handle_inadmissibles == "ignore")) {
            # Compute if status is ok or .handle inadmissibles = "ignore" AND the status is 
            # not ok
            
            ## Compute weights for each group and use these to compute proxies/scores using
            # the standardized pooled data.
            H_temp <- lapply(Est_temp, function(x) X_pooled_std %*% t(x$Estimates$Weight_estimates))
            
            ## Compute the correlation of the scores for all group combinations
            # Get the scores for all group combinations
            H_combn_temp <- utils::combn(H_temp, 2, simplify = FALSE)
            
            # Compute the correlation c for each group combination
            c_temp <- lapply(H_combn_temp, function(x) diag(cor(x[[1]], x[[2]])))
            
            # Set the names for each group combination
            names(c_temp) <- utils::combn(names(H_temp), 2, FUN = paste0, 
                                          collapse = "_", simplify = FALSE)
            
            list("status" = "ok", "value" = c_temp)
          } else {
            list("status" = "inadmissible")
          }
        }, error = function(e) e)
        
        if(inherits(run_res, "error")) {
          n_errors <- n_errors + 1
          if(is.null(first_error)) {
            first_error <- conditionMessage(run_res)
          }
          if(.handle_inadmissibles == "replace") {
            counter <- counter - 1
            n_inadmissibles <- n_inadmissibles + 1
          } else {
            ref_dist[[counter]] <- NA
          }
        } else if(run_res$status == "ok") {
          ref_dist[[counter]] <- run_res$value
        } else if(.handle_inadmissibles == "drop") {
          # Set list element to NA if status is not okay and .handle_inadmissibles == "drop"
          ref_dist[[counter]] <- NA
        } else {# status is not ok and .handle_inadmissibles == "replace"
          # Reset counter and raise number of inadmissibles by 1
          counter <- counter - 1
          n_inadmissibles <- n_inadmissibles + 1
        }
        
        # Update progress bar
        # if(.verbose){
        #   setTxtProgressBar(pb, counter)
        # }
        
        # Break repeat loop if .R results have been created.
        if(length(ref_dist) == .R) {
          break
        } else if(counter + n_inadmissibles >= max(10000, 2*.R)) { 
          if(n_errors > 0) {
            warnResampleErrors("testMICOM()", n_errors, first_error,
                               .handle_inadmissibles, "permutation")
          }
          # Stop if too many runs were inadmissible
          stop("Not enough admissible result.", call. = FALSE)
        }
      } # END repeat 
    }) # END with_progress
    
    if(n_errors > 0) {
      warnResampleErrors("testMICOM()", n_errors, first_error,
                         .handle_inadmissibles, "permutation")
    }
    
    # close progress bar
    # if(.verbose){
    #   close(pb)
    # }
    
    # Delete potential NA's
    ref_dist <- Filter(Negate(anyNA), ref_dist)
    
    if(length(ref_dist) == 0) {
      stop2(
        "The following error occured in the `testMICOM()` function:\n",
        "All permutation runs resulted in inadmissible estimates.")
    }
    
    # Bind 
    temp <- do.call(rbind, lapply(ref_dist, function(x) do.call(rbind, x)))
    temp <- split(as.data.frame(temp), 
                  factor(rownames(temp), levels = unique(rownames(temp))))


    # Calculate the p-value for the second step of MICOM
    pvalue_step2 <- lapply(seq_along(temp), function(x) {
      # One-sided (lower tail) permutation p-value. The correction (+1) ensures 
      # that the p-value never equals 0 (Phipson & Smyth, 2010), as in testMGD().
      R <- nrow(temp[[x]])
      (rowSums(t(temp[[x]]) <= c[[x]]) + 1) / (R + 1)
    })
    names(pvalue_step2) <- names(c)
    
    # Lower .alpha-quantile of the permutation distribution of c (Henseler et al., 
    # 2016, p. 415), computed as the order statistic c_(m) with 
    # m = max{j : j / (R + 1) <= alpha}. Hence, c < Critical_value exactly when 
    # the (unadjusted) p-value is at most alpha. If m = 0, no rejection is possible 
    # at this alpha and the critical value is -Inf. One row per significance level.
    critical_value_step2 <- lapply(temp, function(x) {
      x <- as.matrix(x)
      R <- nrow(x)
      m <- sapply(.alpha, function(a) sum(seq_len(R + 1) / (R + 1) <= a))
      q <- apply(x, 2, function(v) c(-Inf, sort(v))[m + 1])
      matrix(q, nrow = length(.alpha), 
             dimnames = list(paste0(.alpha * 100, "%"), colnames(x)))
    })
    names(critical_value_step2) <- names(c)
    
    padjusted_step2 <- lapply(as.list(.approach_p_adjust), function(x){
      # Select p_values per composite and only adjust those
      temp <- purrr::transpose(pvalue_step2)
      temp1 <- lapply(temp,function(comp){
        stats::p.adjust(unlist(comp),method = x)
      })
      # sort them back
      lapply(purrr::transpose(temp1),unlist)
    })
    names(padjusted_step2) <- .approach_p_adjust

    
    # Decision: TRUE = p-value > alpha --> do not reject; FALSE --> reject
    decision_step2 <- lapply(padjusted_step2, function(p_adjust) {  # over p-value adjustments
      temp <- lapply(.alpha, function(alpha) {                       # over significance levels
        lapply(p_adjust, function(group_comp) group_comp > alpha)    # over group comparisons
      })
      names(temp) <- paste0(.alpha * 100, "%")
      temp
    })

    ### Step 3 - Equal mean values and variances==================================
    # Update arguments
    arguments[[".data"]] <- X
    arguments[[".id"]]   <- NULL
    
    # Estimate model using pooled data set
    Est <- do.call(csem, arguments)
    
    if(sum(unlist(verify(Est))) != 0) {
      warning2(
        "The following warning occured in the `testMICOM()` function:\n",
        "Estimation results based on the pooled data are inadmissible.\n",
        "Interpret Step 3 results with caution.")
    }
    
    
    # Procedure below:
    # 1. Create list of original group id's + .R permutated id's
    # 2. Extract construct scores, attach ids and convert to data.frame (for split)
    # 3. Split construct scores by its id column
    # --- Now the structure is a list of length 1 + .R each containing a list
    #     of the same length as there are numbers of groups (often just 2).
    # 4. Convert group data set to a matrix and delete id column
    # 5. Compute the mean and the variance for each replication (+ the original data of course)
    #    and data set for each group.
    # 6. Transpose list
    # --- Now we have a list of length 1 + .R containing two list elements
    #     "Mean" and "Var" which in turn contain as many list elements as there are
    #     groups
    meanvar <- c(list(id), replicate(.R, sample(id), simplify = FALSE)) %>% 
      lapply(function(x) as.data.frame(cbind(Est$Estimates$Construct_scores, id = x))) %>% 
      lapply(function(x) split(x, f = x$id)) %>% 
      lapply(function(x) lapply(x, function(y) as.matrix(y[, -ncol(y), drop = FALSE]))) %>% 
      lapply(function(x) lapply(x, function(y) list(
        "Mean" = colMeans(y), 
        "Var"  = {tt <- matrixStats::colVars(y); names(tt) <- colnames(y); tt})
      )) %>% 
      lapply(function(x) purrr::transpose(x))
    
    # Compute the difference of the means for each possible group combination 
    # and attach a name
    m <- meanvar %>% 
      lapply(function(x) {
        tt <- utils::combn(x[["Mean"]], m = 2, 
                           FUN = function(y) y[[1]] - y[[2]], 
                           simplify = FALSE)
        names(tt) <- utils::combn(names(.object), m = 2, FUN = paste0, 
                                  collapse = "_", simplify = FALSE)
        tt
      })
    
    # Compute the log difference of the variances for each possible group combination
    # and attach a name
    v <- meanvar %>% 
      lapply(function(x) {
        tt <- utils::combn(x[["Var"]], m = 2, 
                           FUN = function(y) log(y[[1]]) - log(y[[2]]), 
                           simplify = FALSE)
        names(tt) <- utils::combn(names(.object), m = 2, FUN = paste0, 
                                  collapse = "_", simplify = FALSE)
        tt
      })
    
    # Combine in a list and bind (log) differences for each replication in a list
    mv <- list("Mean" = m, "Var"= v) %>% 
      lapply(function(x) lapply(x, function(y) do.call(rbind, y))) %>% 
      lapply(function(x) cbind(as.data.frame(do.call(rbind, x), row.names = FALSE), 
                               id = rownames(do.call(rbind, x)))) %>% 
      lapply(function(x) split(x, f = factor(x$id, levels = unique(x$id))))  %>% 
      lapply(function(x) lapply(x, function(y) as.matrix(y[, -ncol(y), drop = FALSE])))
    
    # Extract the original group differences. This is the first row of each group
    # dataset
    mv_o <- lapply(mv, function(x) lapply(x, function(y) y[1, ]))
    
    # Test the means
    teststat_mean <- mv_o$Mean
    
    # Collect reference distribution
    ref_dist_mean <- lapply(mv$Mean,function(x){x[-1,,drop=FALSE]}) 
    # Calculate p-value
    pvalue_mean <- lapply(seq_along(ref_dist_mean), function(x) {
      # Two-sided p-value from the equal-tailed permutation distribution: twice 
      # the smaller tail share, capped at 1, with the +1 correction (Phipson & 
      # Smyth, 2010). p <= alpha exactly when the observed statistic lies outside 
      # the percentile interval (Henseler et al., 2016, p. 416, Table IV).
      # Note: pmin() takes the names from its first argument.
      R <- nrow(ref_dist_mean[[x]])
      p_upper <- (rowSums(t(ref_dist_mean[[x]]) >= teststat_mean[[x]]) + 1) / (R + 1)
      p_lower <- (rowSums(t(ref_dist_mean[[x]]) <= teststat_mean[[x]]) + 1) / (R + 1)
      pmin(2 * pmin(p_upper, p_lower), 1)
    })
    names(pvalue_mean) <- names(ref_dist_mean)
    # Adjust p-values across group pairs, separately for each construct
    padjusted_mean <- lapply(as.list(.approach_p_adjust), function(x){
      # Select p_values per composite and only adjust those
      temp <- purrr::transpose(pvalue_mean)
      # pAdjust needs to now how many p-values there are to do a proper adjustment
      temp1 <- lapply(temp,function(comp){
        stats::p.adjust(unlist(comp),method = x)
      })
      # sort them back
      lapply(purrr::transpose(temp1),unlist)
    })
    names(padjusted_mean) <- .approach_p_adjust
    
    # Percentile intervals [T_(k), T_(R + 1 - k)] with k = max{j : 2 * j / (R + 1) <= alpha},
    # for each significance level (cf. Table IV). The statistic lies outside the
    # interval exactly when the (unadjusted) equal-tailed p-value is at most alpha.
    # If k = 0, no rejection is possible and the interval is (-Inf, Inf).
    makeInterval <- function(x) {
      R <- nrow(x)
      k <- sapply(.alpha, function(a) sum(2 * (seq_len(R + 1) / (R + 1)) <= a))
      q <- apply(x, 2, function(v) {
        v <- sort(v)
        c(c(-Inf, v)[k + 1], rev(c(v, Inf)[R + 1 - k]))
      })
      matrix(q, nrow = 2 * length(.alpha),
             dimnames = list(c(paste0(.alpha / 2 * 100, "%"), 
                               rev(paste0((1 - .alpha / 2) * 100, "%"))), 
                             colnames(x)))
    }
    
    interval_mean <- lapply(ref_dist_mean, makeInterval)
    
    # Decision: TRUE = p-value > alpha --> do not reject; FALSE --> reject
    decision_mean <- lapply(padjusted_mean, function(p_adjust) {
      temp <- lapply(.alpha, function(alpha) {
        lapply(p_adjust, function(group_comp) group_comp > alpha)
      })
      names(temp) <- paste0(.alpha * 100, "%")
      temp
    })
    
    # Test the variance
    teststat_var <- mv_o$Var
    # Collect reference distribution
    ref_dist_var <-  lapply(mv$Var,function(x){x[-1,,drop=FALSE]})
    # Calculate p-value
    pvalue_var <- lapply(seq_along(ref_dist_var), function(x) {
      # Two-sided p-value from the equal-tailed permutation distribution
      # (see Step 3 means above)
      R <- nrow(ref_dist_var[[x]])
      p_upper <- (rowSums(t(ref_dist_var[[x]]) >= teststat_var[[x]]) + 1) / (R + 1)
      p_lower <- (rowSums(t(ref_dist_var[[x]]) <= teststat_var[[x]]) + 1) / (R + 1)
      pmin(2 * pmin(p_upper, p_lower), 1)
    })
    
    names(pvalue_var) <- names(ref_dist_var)
    
    # Adjust p-values, e.g., Bonferroni: Multiply all p-values by the number of comparisons
    padjusted_var <- lapply(as.list(.approach_p_adjust), function(x){
      # Select p_values per composite and only adjust those
      temp <- purrr::transpose(pvalue_var)
      # pAdjust needs to now how many p-values there are to do a proper adjustment
      temp1 <- lapply(temp,function(comp){
        stats::p.adjust(unlist(comp),method = x)
      })
      # sort them back
      lapply(purrr::transpose(temp1),unlist)
    })
    
    names(padjusted_var) <- .approach_p_adjust
    
    interval_var <- lapply(ref_dist_var, makeInterval)
    
    decision_var <- lapply(padjusted_var, function(p_adjust) {
      temp <- lapply(.alpha, function(alpha) {
        lapply(p_adjust, function(group_comp) group_comp > alpha)
      })
      names(temp) <- paste0(.alpha * 100, "%")
      temp
    })
    

    ### Return output ==========================================================
    out <- list(
      "Step2" = list(
        "Test_statistic"     = c,
        "Critical_value"     = critical_value_step2,
        "P_value"            = padjusted_step2, 
        "Decision"           = decision_step2,
        "Bootstrap_values"   = ref_dist
      ),
      "Step3" = list(
        "Mean" = list(
          "Test_statistic"     = teststat_mean,
          "P_value"            = padjusted_mean,
          "Decision"           = decision_mean,
          "Permutation_interval" = interval_mean
        ),
        "Var" = list(
          "Test_statistic"     = teststat_var,
          "P_value"            = padjusted_var,
          "Decision"           = decision_var,
          "Permutation_interval" = interval_var
        )
      ),
      "Information" = list(
        "Group_names"            = names(.object),
        "Alpha"                  = .alpha,
        "Number_admissibles"     = length(ref_dist),
        "Number_of_observations" = sapply(X_list, nrow),
        "Total_runs"             = counter + n_inadmissibles,
        "Seed"                   = .seed
      ) 
    ) 
  }
  
  class(out) <- "cSEMTestMICOM"
  return(out)
}
