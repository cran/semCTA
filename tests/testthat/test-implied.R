test_that("implied_tetrads() lists the vanishing tetrads and a nonredundant subset", {
  it <- implied_tetrads(m2, seed = 1)
  expect_s3_class(it, "cta_implied")
  expect_equal(c(it$n_tetrads, it$n_vanishing, it$df), c(45, 27, 8))
  expect_equal(sum(it$vanishing$nonredundant), it$df)
  expect_equal(it$vars, paste0("x", 1:6))
  ## the same from a fitted object and from its implied matrix
  fit <- lavaan::cfa(m2, data = HS6)
  expect_identical(implied_tetrads(fit, seed = 1)$vanishing, it$vanishing)
  im <- quiet(implied_tetrads(unclass(lavaan::lavInspect(fit, "implied")$cov)))
  expect_identical(im$vanishing$tetrad, it$vanishing$tetrad)
  expect_true(any(grepl("supplied implied matrix", im$settings$notes)))
})

test_that("the model need not be identified", {
  it <- implied_tetrads("xi =~ x1 + x2\n xi ~ x3 + x4 + x5", seed = 1)
  expect_gt(it$n_vanishing, 0)
})

test_that("the number of draws and the seed do not change the result", {
  a <- implied_tetrads(m10b, seed = 1)
  b <- implied_tetrads(m10b, seed = 2, draws = 8)
  expect_identical(a$vanishing$tetrad, b$vanishing$tetrad)
  expect_equal(a$df, b$df)
  expect_equal(b$settings$draws, 8L)
})

test_that("zero-variance tetrads are reported", {
  it <- implied_tetrads("f1 =~ x1 + x2 + x3\n f2 =~ x4 + x5 + x6\n f1 ~~ 0*f2", seed = 1)
  expect_gt(length(it$diagnostics$zero_variance), 0)
  expect_true(any(grepl("zero first-order", it$settings$notes)))
  expect_false(any(it$vanishing$tetrad[it$vanishing$nonredundant] %in% it$diagnostics$zero_variance))
})

test_that("rounded implied matrices are refused rather than misclassified", {
  fit <- lavaan::cfa(m2, data = HS6)
  imp <- unclass(lavaan::lavInspect(fit, "implied")$cov)
  expect_error(implied_tetrads(round(imp, 2)), "Ambiguous")
  expect_equal(quiet(implied_tetrads(round(imp, 8)))$df, 8)
  ## a correlation matrix with 7 digits works
  expect_equal(quiet(implied_tetrads(round(cov2cor(imp), 7)))$df, 8)
  ## a factor correlation near one makes the matrix ambiguous
  L <- cbind(rep(c(.7, 0), each = 3), rep(c(0, .7), each = 3))
  S <- L %*% matrix(c(1, .999, .999, 1), 2) %*% t(L) + diag(.51, 6)
  dimnames(S) <- list(paste0("x", 1:6), paste0("x", 1:6))
  expect_error(implied_tetrads(S), "Ambiguous")
})

test_that("summary(all = TRUE) lists every vanishing tetrad", {
  it <- implied_tetrads(m2, seed = 1)
  a <- capture.output(summary(it, all = TRUE))
  b <- capture.output(summary(it))
  expect_true(all(vapply(it$vanishing$tetrad, function(t) any(grepl(t, a, fixed = TRUE)), TRUE)))
  expect_false(any(grepl(it$vanishing$tetrad[!it$vanishing$nonredundant][1], b, fixed = TRUE)))
  ## union sentiment (Bollen & Ting, 1993): the single vanishing tetrad
  u <- implied_tetrads(union_model, vars = colnames(union_S), seed = 1)
  expect_equal(compact(u$vanishing$index), "1452")
})

test_that("the result has the documented components", {
  it <- implied_tetrads(m10b, seed = 1)
  expect_named(it, c("vanishing", "n_tetrads", "n_vanishing", "df", "vars", "diagnostics",
                     "settings"))
  expect_named(it$vanishing, c("tetrad", "index", "nonredundant"))
  expect_match(it$vanishing$index, "^[0-9]+-[0-9]+-[0-9]+-[0-9]+$")
  expect_equal(it$diagnostics$ranks[["main"]], it$df)
  expect_equal(it$settings$model_input, "syntax")
  expect_identical(implied_tetrads(m10b, seed = 1), it)
})
