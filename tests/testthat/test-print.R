test_that("print() and summary() output", {
  local_reproducible_output(width = 80)
  r <- cta(onefactor4, sample.cov = mcardle_S, sample.nobs = 204, seed = 1, reps = 3)
  n <- cta_nested(onefactor4, simplex_model, sample.cov = mcardle_S, sample.nobs = 204, seed = 1)
  pw <- cta_power(bb5_h, bb5_a, N = c(100, 200), type = "cor", seed = 1)
  it <- implied_tetrads("xi =~ x2 + x3 + x4\n xi ~ x1", seed = 1)
  b <- suppressWarnings(cta_boot(cta(m10b, data = PD, seed = 1), B = 50, seed = 2))
  expect_snapshot({
    r
    summary(r)
    n
    summary(n)
    pw
    it
    summary(it, all = TRUE)
    b
    cta_tol()
  })
})

test_that("printed lines fit 80 columns and print() returns its argument", {
  local_reproducible_output(width = 80)
  X <- HS6; X[3, 2] <- NA
  objs <- list(quiet(cta(m2, data = X, seed = 1, reps = 3)),
               quiet(cta(m_ref, data = media_form(), seed = 1)),
               quiet(cta_nested(m_ref, m_form, data = media_form(), seed = 1)),
               tetrad_test(c("t(x1,x2,x3,x4)", "t(x1,x3,x4,x2)"), data = HS6))
  for (o in objs) {
    out <- c(capture.output(p <- print(o)), capture.output(summary(o)),
             capture.output(summary(o, all = TRUE)))
    expect_identical(p, o)
    expect_lte(max(nchar(out)), 80)
  }
})

test_that("notes about the analysis are flagged by print() and listed by summary()", {
  local_reproducible_output(width = 80)
  X <- HS6; X[3, 2] <- NA
  r <- quiet(cta(m2, data = X, seed = 1))
  expect_true(any(grepl("^Note: listwise deletion: 1 of 301 cases removed$", capture.output(r))))
  expect_true(any(grepl("Listwise deletion", capture.output(summary(r)))))
  ## routine notes stay in the result only
  a <- quiet(cta(m2, data = HS6, seed = 1, dist = "adf"))
  expect_true(any(startsWith(a$settings$notes, "ADF: moments with divisor N")))
  expect_false(any(grepl("divisor", c(capture.output(a), capture.output(summary(a))))))
  ## trivial tetrads
  s <- quiet(cta("F =~ health + work + finance + family", sample.cov = stress_S,
                 sample.nobs = 381, seed = 1))
  expect_true(any(grepl("possibly trivial", capture.output(s))))
  expect_true(any(grepl("possibly trivial", capture.output(summary(s)), fixed = TRUE)))
})

test_that("summaries of the bootstrap, power and tetrad tests", {
  local_reproducible_output(width = 80)
  b <- suppressWarnings(cta_boot(cta_nested(m10a, m10b, data = PD, seed = 1, reps = 2), B = 40,
                                 seed = 3))
  pw <- cta_power(m2, cov(HS6), N = 300, seed = 1, reps = 3)
  tt <- tetrad_test(c("t(x1,x2,x3,x4)", "t(x1,x3,x4,x2)"), data = HS6, type = "cor")
  expect_snapshot({
    summary(b)
    summary(pw)
    tt
    summary(tt)
  })
})
