# Tests for R/print.cSEMTestMICOM.R: print.cSEMTestMICOM()
#
# The fixtures are the same as in test-postestimate_test_MICOM.R.

## Composite model (MICOM is meant for composites) -----------------------------
model_composite <- "
eta2 ~ eta1
eta3 ~ eta1 + eta2

eta1 <~ y11 + y12 + y13
eta2 <~ y21 + y22 + y23
eta3 <~ y31 + y32 + y33
"

## Three groups ----------------------------------------------------------------
# Group names are chosen so that alphabetical order differs from combn() order
d_org <- as.data.frame(threecommonfactors_org)
grp   <- cut(seq_len(nrow(d_org)), 3, labels = c("Young", "Middle", "Old"))
dl    <- split(d_org, grp)          # list in the order Young, Middle, Old
res_3 <- csem(dl, model_composite)
out_3 <- testMICOM(res_3, .R = 40, .seed = 1,
                   .handle_inadmissibles = "replace", .verbose = FALSE)

test_that("print.cSEMTestMICOM() shows the Step 2 quantile and the Step 3 note", {
  expect_output(print(out_3), "5% quantile")
  expect_output(print(out_3), "Only interpret Step 3")
  expect_output(print(out_3), "Young_Middle")
})
