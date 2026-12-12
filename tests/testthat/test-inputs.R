test_that("model input is checked", {
  expect_error(cta(42, data = HS6), "lavaan syntax")
  expect_error(cta("", data = HS6), "lavaan syntax")
  expect_error(cta(NA_character_, data = HS6), "lavaan syntax")
  expect_error(cta(matrix("a", 4, 4), data = HS6), "lavaan syntax")
  expect_error(cta(matrix(1, 4, 4), data = HS6), "variable names")
  expect_error(cta("f =~ x1 + x2 + x3", data = HS6), "four")
  expect_error(cta("eta <~ x1 + x2 + x3 + x4", data = HS6), "<~")
  expect_error(cta(m2, data = HS6, vars = c("x1", "x2", "x3", "x9")), "x9")
  expect_error(cta(m2, data = HS6, vars = factor(paste0("x", 1:6))), "'vars'")
  expect_error(cta(m2, data = HS6, vars = c("x1", "x1", "x2", "x3")), "'vars'")
})

test_that("multiple groups, clusters and weights are refused", {
  HS <- lavaan::HolzingerSwineford1939
  expect_error(cta(lavaan::cfa(m2, data = HS, group = "school")), "Multiple-group")
  expect_error(cta(quiet(lavaan::cfa(m2, data = HS, cluster = "school"))), "clusters")
  HS$w <- runif(nrow(HS))
  expect_error(cta(lavaan::cfa(m2, data = HS, sampling.weights = "w")), "weights")
  expect_error(cta(m2, data = HS, group = "school"), "group")
  expect_error(cta(m2, data = HS, missing = "ml"), "missing")
  expect_error(implied_tetrads(m2, NULL, 5, cta_tol(), NULL, 1), "named")
})

test_that("incomplete data in a fitted model are refused", {
  X <- HS6; X[c(3, 50), 2] <- NA
  expect_error(cta(lavaan::cfa(m2, data = X, missing = "ml")), "missing data")
  expect_equal(cta(lavaan::cfa(m2, data = X), seed = 1)$N, 299)
})

test_that("sample information is checked", {
  S <- cov(HS6)
  expect_error(cta(m2, seed = 1), "No sample information")
  expect_error(cta(m2, sample.cov = S, seed = 1), "together")
  expect_error(cta(m2, data = HS6, sample.nobs = 301), "together")
  expect_error(cta(m2, data = HS6, sample.cov = S, sample.nobs = 301), "only one")
  expect_error(cta(lavaan::cfa(m2, data = HS6), sample.nobs = 301), "together")
  expect_error(cta(m2, sample.cov = S, sample.nobs = 1.5), "sample.nobs")
  S2 <- S; S2[1, 2] <- S2[2, 1] <- 5
  expect_error(cta(m2, sample.cov = S2, sample.nobs = 301), "positive definite")
  expect_error(cta(m2, sample.cov = unname(S), sample.nobs = 301), "variable names")
  S3 <- S; S3[1, 2] <- S3[1, 2] + 1
  expect_error(cta(m2, sample.cov = S3, sample.nobs = 301), "symmetric")
  expect_error(cta(m2, sample.cov = S, sample.nobs = 301, dist = "adf"), "raw data")
  X <- HS6; X$x3 <- X$x1 + X$x2
  expect_error(cta(m2, data = X), "positive definite")
  X <- HS6; X$x1 <- as.character(X$x1)
  expect_error(cta(m2, data = X), "Non-numeric")
  expect_error(cta(m2, data = HS6, type = "co"), "'type'")
  expect_error(cta(m2, data = HS6, dist = "x"), "'dist'")
  expect_error(cta(m2, data = HS6, reps = 0), "'reps'")
  expect_error(cta(m2, data = HS6, draws = 2), "'draws'")
  expect_error(cta(m2, data = HS6, seed = 1.5), "'seed'")
})

test_that("ordinal input and a user gamma are checked", {
  D <- make_ordinal()
  m <- "F =~ u1 + u2 + u3 + u4 + u5"
  fit <- lavaan::cfa(m, data = D, ordered = names(D))
  R <- unclass(lavaan::lavInspect(fit, "sampstat")$cov)
  G <- lavaan::lavInspect(fit, "gamma")
  expect_error(cta(m, sample.cov = R, sample.nobs = 600, ordered = TRUE), "'ordered'")
  expect_error(cta(fit, ordered = TRUE), "'ordered'")
  expect_error(cta(m, data = D, ordered = TRUE, dist = "adf"), "ordinal")
  expect_error(cta(fit, data = D), "ordinal variables")
  expect_error(cta(m, sample.cov = R * 2, sample.nobs = 600, gamma = G), "threshold")
  expect_error(cta(m, sample.cov = R, gamma = G), "together")
  expect_error(cta(m, sample.cov = R, sample.nobs = 600, gamma = G, dist = "normal"), "'gamma'")
  expect_error(cta(m, sample.cov = R, sample.nobs = 600, gamma = unname(G)), "gamma")
  expect_error(cta(lavaan::cfa(m, data = D, ordered = names(D), gamma.n.minus.one = TRUE)),
               "gamma.n.minus.one")
  ## gamma of covariances with a correlation matrix
  Gc <- lavaan::lavInspect(lavaan::cfa(m2, data = HS6), "gamma")
  expect_error(cta(m2, sample.cov = cor(HS6), sample.nobs = 301, gamma = Gc, type = "cor"),
               "both")
})

test_that("ADF with few cases warns", {
  X <- HS6[1:12, ]
  expect_match(capture_warnings(cta(m2, data = X, dist = "adf", seed = 1)), "complete cases",
               all = FALSE)
})

test_that("arguments of the other functions are checked", {
  r <- cta(m10b, data = PD, seed = 1)
  expect_error(cta_boot(r, B = 0), "'B'")
  expect_error(cta_boot(r, stat = "T2"), "'stat'")
  expect_error(cta_boot(r, B = 10, seed = "a"), "'seed'")
  expect_error(tetrad_test("t(x1,x2,x3,x4)", fit = HS6), "'fit'")
  expect_error(tetrad_test("t(x1,x2,x3,x4)"), "No sample information")
  expect_error(tetrad_test("t(x1,x2,x3,x4)", data = HS6, vars = c("x1", "x2")), "'vars'")
  n <- cta_nested(m10a, m10b, data = PD, seed = 1)
  expect_error(cta_boot(n, sets = list(list(more = n$tetrads_more$tetrad))), "'fewer'")
  expect_error(cta_boot(n, sets = list(more = n$tetrads_more$tetrad,
                                  fewer = rev(n$tetrads_more$tetrad)[1:13])),
               "Set 1")
  expect_error(implied_tetrads(m2, draws = 1.5), "'draws'")
  expect_error(implied_tetrads(m2, tol = cta_tol()[1:3]), "cta_tol")
  expect_error(cta_power(m2, lavaan::cfa(m2, data = lavaan::HolzingerSwineford1939,
                                         group = "school"), N = 100), "multiple-group")
  expect_error(cta_nested(m10a, m10b, data = PD, sample.nobs = 75), "together")
})

test_that("further invalid input", {
  expect_error(cta(m2, data = HS6, vars = c(paste0("x", 1:5), NA)), "'vars'")
  expect_error(tetrad_test(character(0), data = HS6), "t(y1", fixed = TRUE)
  expect_error(cta(m2, sample.cov = cov(HS6)[, 1:5], sample.nobs = 301), "symmetric")
  expect_error(cta(m2, data = HS6, gamma = diag(15)), "'gamma'")
  tol <- cta_tol(); tol$gap <- NULL
  expect_error(cta(m2, data = HS6, tol = tol), "cta_tol")
})
