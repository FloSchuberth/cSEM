#' `cSEMTestMICOM` method for `print()`
#'
#' The `cSEMTestMICOM` method for the generic function [print()]. 
#'
#' @inheritParams csem_arguments
#'
#' @seealso [csem()], [cSEMResults], [testMICOM()]
#'
#' @export
#' @keywords internal
print.cSEMTestMICOM <- function(x, ...) {
  
  cat2(
    rule2(type = 2), "\n",
    rule2("Test for measurement invariance based on Henseler et al (2016)"),
    "\n"
  )
  
  x2 <- x$Step2
  x3 <- x$Step3
  
  construct_names <- names(x2$Test_statistic[[1]])
  no_groups       <- length(x2$Test_statistic)
  l_names <- max(nchar(c("Construct", construct_names)))
  alpha_names     <- rownames(x2$Critical_value[[1]])
  
  ### Step 1 ===================================================================
  cat2(
    rule2("Step 1 - Configural invariance", type = 3), "\n\n",
    "\tConfigural invariance is a precondition for step 2 and 3.\n",
    "\tDo not proceed to interpret results unless\n",
    "\tconfigural invariance has been established.\n\n"
  )
  ### Step 2 ===================================================================
  cat2(rule2("Step 2 - Compositional invariance", type = 3))
  
  ## Null hypothesis -----------------------------------------------------------
  cat2(
    "\n\nNull hypothesis:\n\n",
    boxx("H0: Compositional measurement invariance of the constructs.", 
         float = "center",width=80)
  )
  
  ## Test statistic, quantile(s) and p-value -----------------------------------
  cat2("\n\nTest statistic, quantile(s) of its permutation distribution, and p-value: \n\n")
  
  for(i in 1:no_groups) {
    
    cat2("  Compared groups: ", names(x2$Test_statistic)[i], "\n\t")
    cat2(col_align("", width = l_names), "\t", col_align("", width = 14), "\t")
    for(a in alpha_names) cat2(col_align("", width = 14), "\t")
    cat2(
      col_align("p-value by adjustment", width = max(sum(nchar(names(x2$P_value))) + 2, 22), 
                align = "center")
    )
    cat2(
      "\n\t",
      col_align("Construct", width = l_names),
      "\t",
      col_align("Test statistic", width = 14), 
      "\t"
    )
    for(a in alpha_names) cat2(col_align(paste(a, "quantile"), width = 14), "\t")
    
    for(j in names(x2$P_value)) {
      cat2(col_align(j, width = max(6, nchar(j)) + 2, align = "right"))
    }
    
    cat("\n\t")
    
    for(j in construct_names) {
      cat2(
        col_align(j, width = l_names), 
        "\t",
        col_align(sprintf("%.4f", x2$Test_statistic[[i]][j]), width = 14,
                  align = "center"),
        "\t"
      )
      for(a in alpha_names) {
        cat2(col_align(sprintf("%.4f", x2$Critical_value[[i]][a, j]), width = 14,
                       align = "center"), "\t")
      }
      
      for(k in names(x2$P_value)) {
        cat2(col_align(sprintf("%.4f", x2$P_value[[k]][[i]][j]), 
                       width = max(6, nchar(k)) + 2, align = "right"))
      } # END for k (each p-value adjustment)
      cat("\n\t")
    } # END for j (each construct)
    cat("\n\n")
  } # END for i (each group comparison)
  
  cat2(
    "\tQuantile: lower quantile of the permutation distribution of c.\n",
    "\tReject H0 if the test statistic is below the quantile.\n"
  )
  if(any(names(x2$P_value) != "none")) {
    cat2(
      "\tQuantiles are not adjusted for multiple comparisons. If p-values are\n",
      "\tadjusted, base the decision on the adjusted p-values.\n"
    )
  }
  cat("\n")
  
 
  ### Step 3 ===================================================================
  cat2(rule2("Step 3 - Equality of the means and variances", type = 3))
  
  ## Null hypothesis -----------------------------------------------------------
  cat2(
    "\n\nNull hypothesis:\n\n",
    boxx(c("1. H0: Difference between group means is zero",
           "2. H0: Log of the ratio of the group variances is zero"),
         float = "center",width=80)
  )
  
  ## Test statistic and p-value --------------------------------------------
  cat2(
    "\n\n\tOnly interpret Step 3 for constructs for which compositional\n",
    "\tinvariance (Step 2) has not been rejected (Henseler et al., 2016, Fig. 2).\n",
    "\n\nTest statistic and p-value: \n\n"
  )
  
  for(i in 1:no_groups) {
    
    cat2("  Compared groups: ", names(x2$Test_statistic)[i], "\n\n\t")
    for(type in names(x3)) {
      x3_type <- x3[[type]]
      cat2(type, "\n\t")
      cat2(
        col_align("", width = l_names),
        "\t",
        col_align("", width = 14), 
        "\t",
        col_align("p-value by adjustment", width = max(sum(nchar(names(x3_type$P_value))) + 2, 22), 
                  align = "center")
      )
      cat2(
        "\n\t",
        col_align("Construct", width = l_names),
        "\t",
        col_align("Test statistic", width = 14), 
        "\t"
      )

      for(j in names(x3_type$P_value)) {
        cat2(col_align(j, width = max(6, nchar(j)) + 2, align = "right"))
      }
      
      cat("\n\t")
      
      for(j in construct_names) {
        cat2(
          col_align(j, width = l_names), 
          "\t",
          col_align(sprintf("%.4f", x3_type$Test_statistic[[i]][j]), width = 14,
                    align = "center"),
          "\t"
        )
        
        for(k in names(x3_type$P_value)) {
          cat2(col_align(sprintf("%.4f", x3_type$P_value[[k]][[i]][j]), 
                         width = max(6, nchar(k)) + 2, align = "right"))
        } # END for k (each p-value adjustment)
        cat("\n\t")
      } # END for j (each construct)
      cat("\n\t")
    } # END for type (one of "Mean" and "Var")
    cat("\n")
  } # END for i (each group comparison)
  

  ## Additional information ----------------------------------------------------
  cat("Additional information:")
  cat2(
    "\n\n\tOut of ", x$Information$Total_runs , " permutation runs, ", 
    x$Information$Number_admissibles, " were admissible.\n\t",
    "See ", yellow("?"), magenta("verify"), "()",
    " for what constitutes an inadmissible result.\n\n\t",
    "The seed used was: ", x$Information$Seed, "\n"
  )
  
  cat("\n\tNumber of observations per group:")
  
  l <- max(nchar(c(x$Information$Group_names, "Group")))
  
  cat("\n\n\t",
      col_align("Group", width = l + 6),
      col_align("No. observations", width = 15),
      sep = ""
  )
  for(i in seq_along(x$Information$Group_names)) {
    cat(
      "\n\t",
      col_align(x$Information$Group_names[i], width = l + 6), 
      col_align(x$Information$Number_of_observations[i], width = 15),
      sep = ""
    )
  }
  
  cat2("\n", rule2(type = 2), "\n")
}