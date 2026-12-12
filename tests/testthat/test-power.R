test_that("the noncentrality is T computed at the alternative with N = 1", {
  fit <- lavaan::cfa(m2, data = HS6)
  Sa <- cov(HS6)
  pw <- cta_power(m2, Sa, N = c(100, 301), seed = 1)
  r <- tetrad_test(pw$tetrads$tetrad, sample.cov = Sa, sample.nobs = 301)
  expect_equal(pw$ncp_per_obs * 301, r$chisq, tolerance = 1e-10)
  expect_equal(pw$power$ncp, pw$ncp_per_obs * c(100, 301))
  expect_equal(pw$power$power,
               pchisq(qchisq(.95, 8), 8, ncp = pw$power$ncp, lower.tail = FALSE))
  expect_equal(pw$tetrads$tetrad, cta(m2, data = HS6, seed = 1)$tetrads$tetrad)
  ## Sigma_a from a fitted model
  pf <- cta_power(m2, lavaan::cfa("g =~ x1 + x2 + x3 + x4 + x5 + x6", data = HS6), N = 200,
                  seed = 1)
  expect_gt(pf$power$power, .05)
})

test_that("an alternative that satisfies the model has power alpha", {
  Sa <- lavaan::lavInspect(lavaan::cfa(m2, data = HS6), "implied")$cov
  pw <- cta_power(m2, Sa, N = 500, alpha = .01, seed = 1)
  expect_lt(pw$ncp_per_obs, 1e-20)
  expect_equal(pw$power$power, .01, tolerance = 1e-8)
})

test_that("power depends on the set; reps shows the range", {
  pw <- cta_power(bb5_h, bb5_a, N = 100, type = "cor", reps = 10, seed = 1)
  expect_equal(nrow(pw$reps), 10)
  expect_equal(pw$reps$ncp[1], pw$power$ncp)
  expect_gt(diff(range(pw$reps$ncp)), 0)
})

test_that("cta_power() checks its arguments", {
  expect_error(cta_power(m2, cov(HS6), N = 1.5), "'N'")
  expect_error(cta_power(m2, cov(HS6), N = 100, alpha = 1), "'alpha'")
  expect_error(cta_power(m2, cov(HS6)[1:5, 1:5], N = 100), "not found")
  S <- cov(HS6); S[1, 2] <- S[2, 1] <- 10
  expect_error(cta_power(m2, S, N = 100, seed = 1), "positive definite")
  expect_error(cta_power("xi =~ x4\n xi ~ x1 + x2 + x3", cov(HS6), N = 100), "no vanishing")
})

test_that("power grows with N and alpha; the result is documented", {
  pw <- cta_power(bb5_h, bb5_a, N = c(50, 100, 400), type = "cor", seed = 1)
  expect_true(all(diff(pw$power$power) > 0))
  p01 <- cta_power(bb5_h, bb5_a, N = 100, alpha = .01, type = "cor", seed = 1)
  expect_lt(p01$power$power, pw$power$power[2])
  expect_s3_class(pw, "cta_power")
  expect_named(pw, c("power", "ncp_per_obs", "alpha", "tetrads", "reps", "settings", "call"))
  expect_equal(pw$settings$type, "cor")
  expect_equal(pw$tetrads$value_alt,
               semCTA:::.tet_values(cov2cor(bb5_a), tetrad_pos(pw$tetrads$tetrad, bb5_vars)))
  pc <- cta_power(bb5_h, bb5_a, N = 100, type = "cov", seed = 1)
  expect_equal(round(pc$power$ncp, 3), 8.096)
  expect_true(any(startsWith(pc$settings$notes, "Asymptotic power")))
})
