test_that("tetrad_test() gives the T of cta() for the same set", {
  r <- cta(m2, data = HS6, seed = 1)
  for (src in list(list(data = HS6), list(fit = lavaan::cfa(m2, data = HS6)),
                   list(sample.cov = cov(HS6), sample.nobs = 301))) {
    t <- do.call(tetrad_test, c(list(tetrads = r$tetrads$tetrad), src))
    expect_equal(t$chisq, r$chisq, tolerance = 1e-10)
    expect_equal(t$df, r$df)
  }
  a <- cta(m2, data = HS6, seed = 1, dist = "adf", type = "cor")
  b <- tetrad_test(a$tetrads$tetrad, data = HS6, dist = "adf", type = "cor")
  expect_equal(b$chisq, a$chisq, tolerance = 1e-10)
})

test_that("tetrads can be given as labels, names or positions", {
  labs <- c("t(x1,x2,x3,x4)", "t(x1,x3,x4,x2)")
  a <- tetrad_test(labs, data = HS6)
  b <- tetrad_test(rbind(c("x1", "x2", "x3", "x4"), c("x1", "x3", "x4", "x2")), data = HS6)
  c <- tetrad_test(rbind(1:4, c(1, 3, 4, 2)), data = HS6)
  d <- tetrad_test(c("x1,x2,x3,x4", "x1, x3, x4, x2"), data = HS6)
  expect_equal(c(b$chisq, c$chisq, d$chisq), rep(a$chisq, 3), tolerance = 1e-12)
  expect_equal(a$table$tetrad, labs)
  ## only the variables in the tetrads are used by default
  expect_equal(a$settings$vars, paste0("x", 1:4))
  ## positions refer to 'vars'
  e <- tetrad_test(rbind(1:4), data = HS6, vars = c("x4", "x3", "x2", "x1"))
  expect_equal(e$table$tetrad, "t(x4,x3,x2,x1)")
})

test_that("the sign and the order of a tetrad do not change T", {
  a <- tetrad_test("t(x1,x2,x3,x4)", data = HS6)
  b <- tetrad_test("t(x2,x1,x4,x3)", data = HS6)
  expect_equal(a$chisq, b$chisq, tolerance = 1e-12)
  expect_equal(a$tetrads$value, b$tetrads$value)
})

test_that("tetrad_test() refuses invalid tetrads", {
  expect_error(tetrad_test("t(x1,x2,x3)", data = HS6), "t\\(y1,y2,y3,y4\\)")
  expect_error(tetrad_test("t(x1,x2,x3,x9)", data = HS6), "not found")
  expect_error(tetrad_test("t(x1,x1,x3,x4)", data = HS6), "four distinct")
  expect_error(tetrad_test(rbind(c(1, 2, 3, 9)), data = HS6), "Positions")
  expect_error(tetrad_test(list(1), data = HS6), "4-column")
  ## two dependent tetrads cannot be tested together
  expect_error(tetrad_test(c("t(x1,x2,x3,x4)", "t(x1,x3,x4,x2)", "t(x1,x4,x2,x3)"),
                           data = HS6), "positive definite")
})

test_that("tetrad_test() returns values, standard errors and flags", {
  r <- tetrad_test(c("t(x1,x2,x3,x4)", "t(x1,x3,x4,x2)"), data = HS6)
  S <- cov(HS6)
  expect_equal(r$tetrads$value[1], S[1, 2] * S[3, 4] - S[1, 3] * S[2, 4])
  V <- semCTA:::.sigma_tt(S[1:4, 1:4], tetrad_pos(r$tetrads$tetrad, paste0("x", 1:4)),
                          semCTA:::.gamma_normal_cov(S[1:4, 1:4]))
  expect_equal(r$tetrads$se, sqrt(diag(V) / 301))
  expect_named(r$table, c("tetrad", "value", "se", "z", "p", "trivial", "trivial_all"))
  expect_true(is.na(r$n_vanishing))
  expect_equal(r$settings$model_input, "tetrads")
  expect_warning(tetrad_test(c("t(health,work,finance,family)", "t(health,family,work,finance)"),
                             sample.cov = stress_S, sample.nobs = 381), "supplied")
})
