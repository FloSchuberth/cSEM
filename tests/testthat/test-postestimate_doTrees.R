# doTrees ----------------------------------------------------------------
load(testthat::test_path("data/igscaTrees.Rdata")) # Creates dat

dat$noise_1 <- round(dat$noise_1)
dat$noise_2 <- cut(
  dat$noise_2,
  breaks = stats::quantile(dat$noise_2, probs = seq(0, 1, length.out = 21L)),
  include.lowest = TRUE,
  ordered_result = TRUE
)
covs <- c("z_true", grep("^noise_", names(dat), value = TRUE))

model <- "# Latent variable model
 eta1 =~ x11 + x12 + x13
 eta2 =~ x21 + x22 + x23

 # Composite model
 eta3 <~ x31 + x32 + x33
 eta4 <~ x41 + x42 + x43 + x44

 # Structural model
 eta4 ~ eta3 + eta1
 eta2 ~ eta1 + eta4 + eta3
 "

# doTrees() reads its data, model and estimator settings off this fit and
# replays them at every node, so the covariates ride along in the csem() call --
# non-indicator columns are ignored when fitting.
res <- csem(
  .data = dat,
  .model = model,
  .approach_weights = "GSCA",
  .disattenuate = TRUE,
  .conv_criterion = "sum_diff_absolute",
  .iter_max = 100,
  .GSCA_modes = "CCMP",
  .tolerance = 0.0001
)

# Controls ---------------------------------------------------------------
ctl_mixed <- igsca_tree_control(R_test = 9999L, maxdepth = 2L)

grow_tree <- function(influence, splitter, control, object = res,
                      covariates = covs) {
  # FIT/DLi/DGi always warn about groupwise standardization (pinned by its own
  # test below). Muffle only that warning so the other tests still see, and can
  # assert on, every other warning doTrees() raises.
  withCallingHandlers(
    doTrees(
      .object = object,
      .covariates = covariates,
      .influence = influence,
      .splitter = splitter,
      .control = control
    ),
    warning = function(w) {
      if (grepl("groupwise standardization", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

expect_grew <- function(tree) {
  expect_s3_class(tree, "igsca_tree")
  info <- attr(tree, "igsca_info")
  expect_identical(info$n_fail_full, 0L) # the root fit converged
  expect_identical(info$n_fail_split, 0L)
  # The width of the grown tree should be greater than 1 (there should be more than a stub)
  expect_gt(partykit::width(partykit::node_party(tree)), 1)
}

# Matrix of Residuals ----------------------------------------------------
test_that("IGSCA Trees Conditional Test on Matrix of Residuals Runs as expected", {
  set.seed(12353)
  trees_mx <- grow_tree(influence = "mat", splitter = "native", control = igsca_tree_control())
  expect_grew(trees_mx)
  expect_snapshot(trees_mx)
})

## Variable selection on matrix of residuals and split point selection on different criteria
for (sp in c("FIT", "DLi", "DGi")) {
  test_that(paste0("Matrix of Residuals selection splits on ", sp), {
    set.seed(12353)
    expect_grew(grow_tree(influence = "mat", splitter = sp, control = ctl_mixed))
  })
}

# Splitfun contract ------------------------------------------------------
test_that("doTrees() installs its splitfun into partykit's split search", {
  calls <- new.env(parent = emptyenv())
  calls$n <- 0L
  # Capturing the real kernel first is what stops the mock recursing into itself.
  real_fn <- split_max_fitdiff
  local_mocked_bindings(
    split_max_fitdiff = function(model, mf, subset, goes_left, ctrl) {
      # an environment, so no <<- needed (unlike `calls` in the leaf-refit test below)
      calls$n <- calls$n + 1L
      real_fn(model, mf, subset, goes_left, ctrl)
    }
  )
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "FIT", control = ctl_mixed)
  expect_gt(calls$n, 0L)
  # ... and the tree that came back is one the kernel actually shaped.
  expect_grew(tr)
})

# Dead split kernel ------------------------------------------------------
# A throwing kernel becomes NA becomes a clean-looking stump (see
# ?warn_dead_splitter). These pin the diagnostic that tells that apart from a
# genuinely unsplittable node.
test_that("a dead split kernel is reported, not silently a stump", {
  local_mocked_bindings(
    split_max_dli = function(model, mf, subset, goes_left, ctrl) {
      stop("kernel is broken")
    }
  )
  set.seed(11)
  expect_warning(
    tr <- grow_tree(influence = "mat", splitter = "DLi", control = ctl_mixed),
    "produced no usable statistic"
  )
  info <- attr(tr, "igsca_info")
  expect_gt(info$n_fail_split, 0L)
  # The mock throws on every candidate, so every covariate scan fails.
  expect_identical(info$n_fail_split, info$n_split_scan)
  # The tree really is the stump the diagnostic is warning about
  expect_equal(partykit::width(partykit::node_party(tr)), 1)
})

test_that("FIT/DLi/DGi warn about groupwise standardization; native does not", {
  for (sp in c("FIT", "DLi", "DGi")) {
    expect_warning(
      warn_standardized_splitter(sp),
      "The selected splitter may be invalid due to groupwise standardization",
      fixed = TRUE
    )
  }
  expect_no_warning(warn_standardized_splitter("native"))
  # And doTrees() itself raises it at the end of a non-native run
  set.seed(11)
  expect_warning(
    doTrees(res, covs, .influence = "mat", .splitter = "DLi", .control = ctl_mixed),
    "groupwise standardization",
    fixed = TRUE
  )
})

test_that("the raw-residual influence grows a tree", {
  set.seed(12353)
  tr <- grow_tree(influence = "resid", splitter = "native", control = ctl_mixed)
  expect_s3_class(tr, "igsca_tree")
  expect_identical(attr(tr, "igsca_info")$n_fail_full, 0L)
})

test_that("a working split kernel records scans but no failures", {
  set.seed(11)
  tr <- expect_no_warning(grow_tree(influence = "mat", splitter = "DLi", control = ctl_mixed))
  info <- attr(tr, "igsca_info")
  expect_gt(info$n_split_scan, 0L)
  expect_grew(tr)
})

test_that("the native split path never touches the kernel counters", {
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "native", control = ctl_mixed)
  info <- attr(tr, "igsca_info")
  expect_identical(info$n_split_scan, 0L)
  expect_identical(info$n_fail_split, 0L)
})

# minprob ----------------------------------------------------------------
# minprob is raised into minbucket before both the selector and the splitter see
# it (see ?igsca_tree_control), so a minprob no split can satisfy must stump both
# cutpoint routes -- the only way to see it reached the non-native ones at all.
test_that("minprob raises the effective minbucket on every cutpoint route", {
  for (sp in c("native", "DLi")) {
    set.seed(11)
    binding <- grow_tree(
      influence = "mat",
      splitter = sp,
      control = igsca_tree_control(minprob = 0.9, maxdepth = 1L)
    )
    # n = 1000, so minbucket is raised to 900 at the root and no binary split
    # can leave both children that large.
    expect_equal(
      partykit::width(partykit::node_party(binding)), 1,
      info = paste0("binding, splitter = ", sp)
    )

    set.seed(11)
    slack <- grow_tree(
      influence = "mat",
      splitter = sp,
      control = igsca_tree_control(minprob = 0.01, maxdepth = 1L)
    )
    # ... and the same configuration splits once minprob no longer binds, so
    # the stump above is minprob's doing and not the fixture's.
    expect_gt(
      partykit::width(partykit::node_party(slack)), 1,
      label = paste0("width(slack, splitter = ", sp, ")")
    )
  }
})

# Permutation invariant --------------------------------------------------
# coin_distribution is the only thing that decides whether a run permutes, and
# it decides it for every .splitter alike: the cutpoint search never permutes.
# partykit hard-zeroes nresample in .ctree_test_internal()'s SPLITONLY branch,
# and the FIT/DLi/DGi kernels take a deterministic argmax over candidates. A
# csem() GSCA fit is bit-identical across seeds, so any seed dependence left in
# a grown tree is libcoin's and nothing else's.
test_that("coin_distribution alone decides whether a run permutes", {
  noise_p <- function(splitter, dist, seed) {
    set.seed(seed)
    tr <- grow_tree(
      influence = "mat",
      splitter = splitter,
      control = igsca_tree_control(
        coin_distribution = dist, R_test = 500L, maxdepth = 1L
      )
    )
    # The noise covariates, not z_true: a libcoin Monte Carlo p-value is k/R
    # exactly, and z_true is strong enough on this fixture that no permutation
    # beats it, so it sits at 0 under every seed and could never differ.
    attr(tr, "igsca_info")$root_criteria["p.value", c("noise_1", "noise_2")]
  }

  for (sp in c("native", "DLi")) {
    # Nothing is drawn, so the p-values cannot depend on the seed.
    expect_identical(
      noise_p(sp, "asymptotic", 1L),
      noise_p(sp, "asymptotic", 2L),
      info = sp
    )
    # ... and under Monte Carlo they must, which is what makes the equality
    # above evidence of no permutations rather than merely of reproducibility.
    expect_false(
      identical(noise_p(sp, "approximate", 1L), noise_p(sp, "approximate", 2L)),
      label = paste0("approximate p-values differ across seeds, splitter = ", sp)
    )
  }
})

test_that("R_test reaches libcoin as nresample, not merely the control list", {
  for (sp in c("native", "DLi")) {
    set.seed(1L)
    rc <- attr(
      grow_tree(
        influence = "mat",
        splitter = sp,
        control = igsca_tree_control(
          coin_distribution = "approximate", R_test = 500L, maxdepth = 1L
        )
      ),
      "igsca_info"
    )$root_criteria

    # R_test must reach libcoin as nresample, not merely be stored in the control
    # list: hardcoding `nresample = 9999L` in doTrees() leaves every other test in
    # this file green. A Monte Carlo p-value from libcoin is k/R exactly, so at
    # R_test = 500L the raw p-values are multiples of 1/500 -- but root_criteria()
    # reports them Sidak-adjusted, so the adjustment has to be inverted first.
    k <- sum(!is.na(rc["p.value", ]))
    praw <- 1 - (1 - rc["p.value", ])^(1 / k)
    expect_equal(praw * 500, round(praw * 500), info = sp)
  }
})

test_that("igsca_tree_control() defaults to Monte Carlo p-values", {
  ctl <- igsca_tree_control()
  expect_identical(ctl$coin_distribution, "approximate")
  expect_identical(ctl$R_test, 9999L)
  # ctree_control()'s own default, so a tree reports the break ctree would.
  expect_false(ctl$intersplit)
  expect_true(igsca_tree_control(intersplit = TRUE)$intersplit)
  expect_error(
    igsca_tree_control(R_test = 0L),
    "positive whole number",
    fixed = TRUE
  )
  expect_error(
    igsca_tree_control(minprob = 2),
    "must be a single number",
    fixed = TRUE
  )
  expect_error(
    igsca_tree_control(intersplit = NA),
    "single TRUE or FALSE",
    fixed = TRUE
  )
})

# intersplit -------------------------------------------------------------
# Where a numeric break is reported is one setting for both cutpoint routes:
# partykit's .ctree_test_internal() interpolates it on the native one,
# candidate_partitions() on the refitting ones. Neither moves the partition, so
# the reported break is the whole of what there is to check -- and checking the
# partition stayed put is what makes it a reporting change rather than a
# modelling one.
test_that("intersplit moves the reported numeric break on every cutpoint route", {
  # noise_1 alone, because at the root z_true wins and a two-level factor has no
  # break to move. `alpha = 1` accepts the split that leaves, and the asymptotic
  # null keeps this off the permutation path, which cutpoints never touch.
  split_at <- function(splitter, isp) {
    set.seed(11)
    tr <- grow_tree(
      influence = "mat",
      splitter = splitter,
      covariates = "noise_1",
      control = igsca_tree_control(
        alpha = 1, maxdepth = 1L, coin_distribution = "asymptotic",
        intersplit = isp
      )
    )
    list(
      brk = partykit::breaks_split(
        partykit::split_node(partykit::node_party(tr))
      ),
      leaves = tr$fitted[["(fitted)"]]
    )
  }
  for (sp in c("native", "DLi")) {
    obs <- split_at(sp, FALSE)
    mid <- split_at(sp, TRUE)
    # noise_1 is rounded to whole numbers, so the observed break is an integer
    # and the gap above it is exactly 1 wide.
    expect_identical(obs$brk, round(obs$brk), info = sp)
    expect_identical(mid$brk, obs$brk + 0.5, info = sp)
    expect_identical(obs$leaves, mid$leaves, info = sp)
  }
})

# Input contract ---------------------------------------------------------
# doTrees() takes a fitted object rather than data + model, so everything it
# needs is either derivable from that fit or a mistake worth naming.

test_that("doTrees() refits nodes with the estimator the fit used", {
  # One trafo now, but two cutpoint routes: the native scan and a kernel that
  # re-fits candidate partitions of its own. Both must reach csem() with the
  # object's argument list.
  for (fam in list(c("mat", "native"), c("mat", "DLi"))) {
    set.seed(11)
    tr <- grow_tree(
      influence = fam[1],
      splitter = fam[2],
      control = ctl_mixed
    )
    # Leaf refits can legitimately fail on a small node (see n_fail_leaf), so
    # take the first leaf that produced a fit rather than the first leaf.
    fits <- Filter(Negate(is.null), partykit::nodeapply(
      tr,
      ids = partykit::nodeids(tr, terminal = TRUE),
      FUN = function(n) partykit::info_node(n)$object
    ))
    expect_gt(length(fits), 0L)
    used <- fits[[1]]$Information$Arguments
    for (a in c(
      ".approach_weights", ".GSCA_modes", ".conv_criterion",
      ".disattenuate", ".iter_max", ".tolerance"
    )) {
      expect_identical(
        used[[a]], res$Information$Arguments[[a]],
        info = paste(fam[1], fam[2], a)
      )
    }
  }
})

test_that("fit_csem() refuses inappropriate arguments", {
  # The failure this prevents is silent: a model string coerces to a list whose
  # unnamed element matches .model by position, so the fit runs under csem()'s
  # default estimator instead of the object's.
  expect_error(fit_csem(dat, model), "argument list")
})

test_that("doTrees() rejects input it cannot grow a tree from", {
  expect_error(doTrees(dat, covs), "cSEMResults")

  # Grouping is what the tree is for, so a multigroup fit is refused rather
  # than unwrapped.
  res_multi <- csem(
    .data = dat,
    .model = model,
    .id = "z_true",
    .approach_weights = "GSCA",
    .disattenuate = TRUE,
    .conv_criterion = "sum_diff_absolute",
    .iter_max = 100,
    .GSCA_modes = "CCMP",
    .tolerance = 0.0001
  )
  expect_error(doTrees(res_multi, covs), "single-group")

  expect_error(doTrees(res, c("z_true", "nope")), "nope")
  expect_error(doTrees(res, character(0)), "at least one")
  expect_error(doTrees(res, c("z_true", "x11")), "also indicators")

  # A real column of this name would be silently overwritten, not partitioned on.
  res_clash <- res
  res_clash$Information$Arguments$.data <-
    cbind(as.data.frame(res$Information$Arguments$.data), TREETEMPGROUP = 1)
  expect_error(doTrees(res_clash, covs), "TREETEMPGROUP", fixed = TRUE)
})

test_that("every configuration refuses a non-GSCA fit", {
  res_pls <- csem(.data = dat, .model = model)
  # calculateGSCAErrors() returns NA rather than erroring off a non-GSCA fit,
  # so the node statistic would otherwise fail deep inside the trafo.
  expect_error(
    doTrees(res_pls, covs, .influence = "mat", .control = ctl_mixed),
    "needs a GSCA fit",
    fixed = TRUE
  )
})

# Collector diagnostics --------------------------------------------------
# The counters on attr(tr, "igsca_info") are the port's only window into partial
# failure: every one of them is reached by a path that still returns a
# well-formed tree, so nothing else in the suite would notice them go wrong.

test_that("a root fit failure is a full failure, not a node failure", {
  local_mocked_bindings(
    try_fit = function(.data, .args, .id = NULL) list(fit = NULL, ok = FALSE)
  )
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "native", control = ctl_mixed)
  info <- attr(tr, "igsca_info")
  expect_identical(info$n_fail_full, 1L)
  # The root is counted once and never as a node, which is the whole job of the
  # collector's root_seen flag.
  expect_identical(info$n_fail_node, 0L)
  # No fit means no test ran, so there is nothing to split on and no criteria.
  expect_null(info$root_criteria)
  expect_equal(partykit::width(partykit::node_party(tr)), 1)
})

test_that("a root fit failure is booked once, not again as a leaf failure", {
  # partykit drops the info of a node whose trafo failed, so attach_leaf_fits()
  # cannot tell it from a leaf that was never visited. Unguarded it repeats the
  # identical (deterministic) failing fit and counts one event twice.
  calls <- 0L
  local_mocked_bindings(
    try_fit = function(.data, .args, .id = NULL) {
      calls <<- calls + 1L
      list(fit = NULL, ok = FALSE)
    }
  )
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "native", control = ctl_mixed)
  info <- attr(tr, "igsca_info")
  expect_identical(info$n_fail_full, 1L)
  expect_identical(info$n_fail_leaf, 0L)
  expect_identical(calls, 1L)
})

test_that("root_criteria() is NULL whenever no test ran, not only on failure", {
  # The documented contract used to be "NULL implies the root trafo failed".
  # partykit returns an info-less root on three further paths that never reach
  # the trafo at all, so NULL on its own says nothing about n_fail_full.
  for (ctl in list(
    igsca_tree_control(maxdepth = 0L),
    igsca_tree_control(minsplit = nrow(dat) + 10L)
  )) {
    set.seed(11)
    info <- attr(grow_tree("mat", "native", control = ctl), "igsca_info")
    expect_identical(info$n_fail_full, 0L)
    expect_null(info$root_criteria)
  }
})

test_that("a fit failure below the root is a node failure", {
  # Fail on anything smaller than the full sample: the root fit succeeds and
  # every child fit fails. Capturing try_fit first is what avoids recursion.
  real_try_fit <- try_fit
  local_mocked_bindings(
    try_fit = function(.data, .args, .id = NULL) {
      if (nrow(.data) < nrow(dat)) {
        list(fit = NULL, ok = FALSE)
      } else {
        real_try_fit(.data, .args, .id)
      }
    }
  )
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "native", control = ctl_mixed)
  info <- attr(tr, "igsca_info")
  expect_identical(info$n_fail_full, 0L)
  expect_gt(info$n_fail_node, 0L)
  # The root test still ran, so the tree split before the children failed.
  expect_gt(partykit::width(partykit::node_party(tr)), 1)
})

test_that("root_criteria records the test that chose the root split", {
  set.seed(11)
  rc <- attr(
    grow_tree(influence = "mat", splitter = "native", control = ctl_mixed),
    "igsca_info"
  )$root_criteria
  expect_identical(colnames(rc), covs)
  expect_true(all(c("statistic", "p.value", "criterion") %in% rownames(rc)))
  # z_true is the fixture's true grouping variable, so it must win the root
  # test outright and the noise covariates must not clear alpha.
  expect_identical(colnames(rc)[which.max(rc["criterion", ])], "z_true")
  expect_lt(rc["p.value", "z_true"], 0.05)
  expect_true(all(rc["p.value", c("noise_1", "noise_2")] > 0.05))
})

test_that("root_criteria survives a tree that never splits", {
  # Drop the true grouping variable: the root test still runs and converges,
  # but nothing clears alpha, so the root stays terminal. A terminal root is
  # still a leaf, and attach_leaf_fits() used to replace every leaf's info
  # wholesale -- taking the criteria of the test that had just run with it.
  set.seed(11)
  tr <- grow_tree(
    influence = "mat",
    splitter = "native",
    control = ctl_mixed,
    covariates = setdiff(covs, "z_true")
  )
  info <- attr(tr, "igsca_info")
  expect_equal(partykit::width(partykit::node_party(tr)), 1)
  # n_fail_full = 0 means the root test ran, so NULL criteria here would claim
  # a failure that did not happen -- the one thing root_criteria() must not do.
  expect_identical(info$n_fail_full, 0L)
  rc <- info$root_criteria
  expect_identical(colnames(rc), setdiff(covs, "z_true"))
  expect_true(all(rc["p.value", ] > 0.05))
  # The leaf refit must still be there: keeping the criteria cannot come at the
  # cost of the fit fields attach_leaf_fits() exists to write.
  cf <- coef(tr, drop = FALSE)
  expect_false(anyNA(cf[, "nobs"]))
  # The estimate columns exist and are filled, which is only true if the leaf
  # kept the fitted object coef() tidies.
  expect_gt(ncol(cf), 1L)
  expect_false(anyNA(cf[, -1L, drop = FALSE]))
})

test_that("a leaf that already carries a fit is not refitted", {
  # The trafo fits every node it tests and stores that fit. Refitting such a
  # leaf recomputes numbers the tree already holds -- on a stump, a second
  # full-sample IGSCA fit -- and lets a redundant refit of an already
  # converged node count into n_fail_leaf.
  calls <- 0L
  real_try_fit <- try_fit
  local_mocked_bindings(
    try_fit = function(.data, .args, .id = NULL) {
      calls <<- calls + 1L
      real_try_fit(.data, .args, .id)
    }
  )
  set.seed(11)
  tr <- grow_tree(
    influence = "mat",
    splitter = "native",
    control = ctl_mixed,
    covariates = setdiff(covs, "z_true")
  )
  expect_equal(partykit::width(partykit::node_party(tr)), 1)
  # The root is the only node, it was tested once, and it is not fitted again.
  expect_identical(calls, 1L)
  expect_identical(attr(tr, "igsca_info")$n_fail_leaf, 0L)
})

test_that("a failed leaf refit is counted and surfaces in coef()", {
  # `alpha = 1` accepts every split partykit can make, which is how leaves too
  # small to fit are manufactured here: with 13 indicators a leaf of a few dozen
  # rows fails, and that failure has to stay visible rather than be dropped. The
  # binned covariates stop the default control at three leaves of ~90 rows, none
  # of which fail, so the setting is doing the work the fixture used to.
  set.seed(12353)
  tr <- grow_tree(
    influence = "mat",
    splitter = "native",
    control = igsca_tree_control(alpha = 1, maxdepth = 3L, minbucket = 20L)
  )
  n_fail <- attr(tr, "igsca_info")$n_fail_leaf
  expect_gt(n_fail, 0L)

  cf <- coef(tr)
  # One row per leaf, named by node id: rbind() drops NULLs, which is how this
  # method used to collapse a whole tree to NULL.
  expect_identical(
    rownames(cf),
    as.character(partykit::nodeids(tr, terminal = TRUE))
  )
  # Every failed leaf is a row of NA estimates, not a dropped row -- and still
  # reports nobs. Counting them rather than pinning a number keeps this about
  # coef() surfacing the failures, not about how many this fixture produces.
  expect_identical(sum(apply(is.na(cf[, -1L, drop = FALSE]), 1L, all)), n_fail)
  expect_false(anyNA(cf[, "nobs"]))
})

test_that("coef() keeps its matrix shape when every leaf refit failed", {
  # drop() collapses a single-column result too, so a multi-leaf tree whose
  # leaves all failed (nobs the only column) came back as a bare named vector,
  # losing the row-per-node contract coef() documents. Fail every fit below the
  # root: the root splits, then every leaf is objectless.
  real_try_fit <- try_fit
  local_mocked_bindings(
    try_fit = function(.data, .args, .id = NULL) {
      if (nrow(.data) < nrow(dat)) {
        list(fit = NULL, ok = FALSE)
      } else {
        real_try_fit(.data, .args, .id)
      }
    }
  )
  set.seed(11)
  tr <- grow_tree(influence = "mat", splitter = "native", control = ctl_mixed)
  ids <- partykit::nodeids(tr, terminal = TRUE)
  expect_gt(length(ids), 1L)

  cf <- coef(tr)
  expect_true(is.matrix(cf))
  expect_identical(rownames(cf), as.character(ids))
  expect_identical(colnames(cf), "nobs")
  expect_false(anyNA(cf[, "nobs"]))
  # drop = TRUE still simplifies the case it documents: exactly one node.
  expect_false(is.matrix(coef(tr, node = ids[1L])))
})

test_that("csem_tree_args passes raw data and not standardized data", {
  expect_equal(csem_tree_args(res)$.data, dat)
  local_mocked_bindings(
    csem_tree_args = function(.object) {
      stop("This function uses csem_tree_args")
    }
  )
  expect_error(grow_tree(influence = "mat", splitter = "native", control = igsca_tree_control()), "This function uses csem_tree_args")
})
