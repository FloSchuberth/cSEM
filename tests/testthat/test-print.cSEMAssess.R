# Tests for R/print.cSEMAssess.R: print.cSEMAssess()

test_that("print() works without an HTMT, i.e. with less than two common factors", {
  models <- list(
    # no common factor
    "eta2 ~ eta1
     eta1 <~ y11 + y12 + y13
     eta2 <~ y21 + y22 + y23",
    # one common factor
    "eta2 ~ eta1
     eta1 <~ y11 + y12 + y13
     eta2 =~ y21 + y22 + y23"
  )
  for(model in models) {
    out <- assess(csem(threecommonfactors, model))
    expect_null(out$HTMT$htmts)
    expect_null(out$HTMT2$htmts)
    # An error in print() fails the test at this line
    printed <- capture.output(print(out))
    expect_false(any(grepl("HTMT matrix|HTMT2 matrix", printed)))
    expect_true(any(grepl("HTMT and HTMT2 could not be computed", printed)))
  }
})

test_that("print() still shows the HTMT with at least two common factors", {
  model <- "
  eta2 ~ eta1
  eta1 =~ y11 + y12 + y13
  eta2 =~ y21 + y22 + y23
  "
  printed <- capture.output(print(assess(csem(threecommonfactors, model))))
  expect_true(any(grepl("HTMT matrix", printed)))
  expect_true(any(grepl("HTMT2 matrix", printed)))
  expect_false(any(grepl("could not be computed", printed)))
})
