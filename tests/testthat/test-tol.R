test_that("cta_tol() returns the defaults and checks its values", {
  tol <- cta_tol()
  expect_s3_class(tol, "cta_tol")
  expect_equal(unclass(tol)[c("vanish", "rank")], list(vanish = 1e-9, rank = 1e-9))
  expect_error(cta_tol(vanish = 1), "vanish")
  expect_error(cta_tol(rank_check = c(1e-7, NA)), "rank_check")
  expect_error(cta_tol(gap = 0.5), "gap")
  expect_error(cta_tol(ambiguous = 1e-7), "ambiguous")
  expect_error(cta(m2, data = HS6, tol = list(vanish = 1e-9)), "cta_tol")
})

test_that("tolerances outside the recommended range warn once", {
  expect_warning(tol <- cta_tol(rank = 1e-12), "recommended range")
  expect_silent(r <- cta(m2, data = HS6, tol = tol, seed = 1))
  tol2 <- cta_tol(); tol2$vanish <- 1e-3
  expect_warning(cta(m2, data = HS6, tol = tol2, seed = 1), "vanish = 0.001")
  ## the default tolerances leave the test unchanged when moved within range
  a <- cta(m2, data = HS6, seed = 1)
  b <- cta(m2, data = HS6, seed = 1, tol = cta_tol(vanish = 1e-8, rank = 1e-8))
  expect_equal(a$chisq, b$chisq)
  expect_equal(r$settings$tol$rank, 1e-12)
})

test_that("a large vanish tolerance counts non-vanishing tetrads as vanishing", {
  r <- suppressWarnings(cta(m2, data = HS6, seed = 1, tol = cta_tol(vanish = 0.999)))
  expect_gt(r$df, 8)
})

test_that("print() of the tolerances says whether they are the defaults", {
  expect_output(print(cta_tol()), "the defaults")
  expect_output(print(cta_tol(gap = 10)), "not the defaults")
  expect_output(print(cta_tol(gap = 10)), "gap 10")
})
