test_that("T agrees with a direct computation (normal theory and ADF)", {
  X <- as.matrix(PD[, paste0("y", 1:8)])
  for (adf in c(FALSE, TRUE)) {
    r <- quiet(cta(m10b, data = PD, seed = 1, dist = if (adf) "adf" else "normal"))
    tt <- tetrad_pos(r$tetrads$tetrad, r$settings$vars)
    expect_equal(r$chisq, ref_T(X[, r$settings$vars], tt, adf = adf), tolerance = 1e-8)
    expect_equal(r$pvalue, pchisq(r$chisq, r$df, lower.tail = FALSE))
  }
})

test_that("syntax with data, a fitted object and a covariance matrix give the same test", {
  fit <- lavaan::cfa(m2, data = HS6)
  a <- cta(m2, data = HS6, seed = 1)
  b <- cta(fit, seed = 1)
  c <- cta(m2, sample.cov = cov(HS6), sample.nobs = nrow(HS6), seed = 1)
  expect_equal(b$chisq, a$chisq, tolerance = 1e-10)
  expect_equal(c$chisq, a$chisq, tolerance = 1e-10)
  expect_equal(c(a$df, a$n_vanishing, a$N), c(8, 27, 301))
  ## a lavaan model fitted to a covariance matrix
  fs <- lavaan::cfa(m2, sample.cov = cov(HS6), sample.nobs = nrow(HS6))
  expect_equal(cta(fs, seed = 1)$chisq, a$chisq, tolerance = 1e-10)
  ## the implied matrix as model input gives the same vanishing set
  imp <- lavaan::lavInspect(fit, "implied")$cov
  d <- quiet(cta(unclass(imp), data = HS6))
  expect_equal(c(d$df, d$n_vanishing), c(a$df, a$n_vanishing))
})

test_that("the correlation version is invariant to rescaling, the covariance version too", {
  X2 <- HS6; X2$x1 <- 10 * X2$x1
  for (type in c("cov", "cor")) {
    a <- cta(m2, data = HS6, type = type, seed = 1)
    b <- cta(m2, data = X2, type = type, seed = 1)
    expect_equal(a$chisq, b$chisq, tolerance = 1e-8)
  }
  expect_false(isTRUE(all.equal(cta(m2, data = HS6, seed = 1)$chisq,
                                cta(m2, data = HS6, type = "cor", seed = 1)$chisq)))
})

test_that("results are reproducible with a seed and the random state is restored", {
  set.seed(99); before <- .Random.seed
  a <- cta(m10b, data = PD, seed = 3, reps = 5)
  expect_identical(.Random.seed, before)
  b <- cta(m10b, data = PD, seed = 3, reps = 5)
  expect_identical(a$reps, b$reps)
  expect_equal(nrow(a$reps), 5)
  expect_equal(a$reps$chisq[1], a$chisq)
  expect_length(a$rep_sets, 5)
  expect_true(all(lengths(a$rep_sets) == a$df))
})

test_that("the vanishing set does not depend on the order of the variables", {
  for (pp in list(c(4, 3, 2, 1), c(2, 4, 1, 3))) {
    r <- cta(onefactor4, sample.cov = mcardle_S, sample.nobs = 204,
             vars = colnames(mcardle_S)[pp], seed = 1)
    expect_equal(round(r$chisq, 2), 5.42)
    expect_equal(r$settings$vars, colnames(mcardle_S)[pp])
  }
})

test_that("the table describes every tetrad", {
  r <- cta(lavaan::cfa(m2, data = HS6), seed = 1)
  expect_equal(nrow(r$table), 45)
  expect_equal(sum(r$table$vanishing), r$n_vanishing)
  expect_equal(sum(r$table$nonredundant), r$df)
  expect_setequal(r$table$tetrad[r$table$nonredundant], r$tetrads$tetrad)
  expect_equal(r$table$p, 2 * pnorm(-abs(r$table$z)))
  expect_true(all(abs(r$table$implied[r$table$vanishing]) < 1e-12))
})

test_that("missing values are deleted listwise", {
  X <- HS6; X[c(3, 50, 77), 2] <- NA
  expect_message(r <- cta(m2, data = X, seed = 1), "3 case")
  expect_equal(r$N, 298)
  expect_equal(r$chisq, cta(m2, data = na.omit(X), seed = 1)$chisq)
  expect_true(any(grepl("Listwise deletion: 3 of 301", r$settings$notes)))
})

test_that("a model without vanishing tetrads gives no test", {
  r <- cta("xi =~ x4\n xi ~ x1 + x2 + x3", data = HS6[, 1:4], seed = 1)
  expect_true(is.na(r$chisq))
  expect_equal(r$df, 0L)
})

test_that("a correlation matrix with type = 'cov' gives a message", {
  expect_message(cta(m2, sample.cov = cor(HS6), sample.nobs = 301, seed = 1), "unit diagonal")
  expect_silent(cta(m2, sample.cov = cor(HS6), sample.nobs = 301, type = "cor", seed = 1))
})

test_that("ordinal data use polychoric correlations", {
  D <- make_ordinal()
  m <- "F =~ u1 + u2 + u3 + u4 + u5"
  a <- cta(m, data = D, ordered = TRUE, seed = 1)
  fit <- lavaan::cfa(m, data = D, ordered = names(D))
  b <- cta(fit, seed = 1)
  expect_equal(a$chisq, b$chisq, tolerance = 1e-8)
  expect_equal(c(a$settings$type, a$settings$dist), c("cor", "ordinal"))
  ## the same through a user-supplied gamma
  R <- unclass(lavaan::lavInspect(fit, "sampstat")$cov)
  g <- cta(m, sample.cov = R, sample.nobs = nrow(D), gamma = lavaan::lavInspect(fit, "gamma"),
           seed = 1)
  expect_equal(g$chisq, a$chisq, tolerance = 1e-8)
  expect_error(cta(m, data = D, ordered = TRUE, type = "cov", seed = 1), "ordinal")
  D$u5 <- rnorm(nrow(D))
  expect_error(cta(m, data = D, ordered = paste0("u", 1:4), seed = 1), "all or none")
})

test_that("a user-supplied gamma of covariances reproduces the ADF test", {
  X <- as.matrix(HS6)
  fit <- lavaan::cfa(m2, data = HS6)
  G <- lavaan::lavInspect(fit, "gamma")
  Sn <- cov(X) * 300 / 301
  a <- cta(m2, data = HS6, dist = "adf", seed = 1)
  b <- cta(m2, sample.cov = Sn, sample.nobs = 301, gamma = G, seed = 1)
  expect_equal(b$chisq, a$chisq, tolerance = 1e-8)
  ## correlation version through the delta method
  a2 <- cta(m2, data = HS6, dist = "adf", type = "cor", seed = 1)
  b2 <- cta(m2, sample.cov = Sn, sample.nobs = 301, gamma = G, type = "cor", seed = 1)
  expect_equal(b2$chisq, a2$chisq, tolerance = 1e-8)
})

test_that("possibly trivial tetrads are flagged and warned about", {
  expect_warning(r <- cta("F =~ health + work + finance + family", sample.cov = stress_S,
                          sample.nobs = 381, seed = 1), "trivially vanishing")
  expect_true(any(r$table$trivial[r$table$vanishing]))
  expect_true(all(r$table$trivial[r$table$trivial_all]))
})

test_that("random draws are repeated when the rank check fails", {
  n <- 0
  local_mocked_bindings(.select_checked = function(struct, idx, tol) {
    n <<- n + 1
    if (n == 1) semCTA:::.stop_unstable("unstable")
    list(sel = semCTA:::.select_nonredundant(struct$R[[1]], struct$tets, idx, tol$rank),
         ranks = c(main = 8L))
  }, .package = "semCTA")
  r <- cta(m2, data = HS6, seed = 1)
  expect_equal(r$diagnostics$redraws, 1L)
  expect_equal(r$chisq, cta(m2, data = HS6, seed = 1)$chisq, tolerance = 1e-8)
  expect_true(any(grepl("fresh set", r$settings$notes)))
})

test_that("lavaan objects that did not converge or have constraints give warnings", {
  f0 <- lavaan::cfa(m2, data = HS6, do.fit = FALSE)
  expect_warning(cta(f0, seed = 1), "not fitted")
  fc <- lavaan::cfa("visual =~ x1 + a*x2 + b*x3\n textual =~ x4 + x5 + x6\n a == b^2", data = HS6)
  expect_warning(r <- cta(fc, seed = 1), "estimates only")
  expect_equal(r$settings$draws, 1L)
  expect_error(cta("visual =~ x1 + a*x2 + b*x3\n textual =~ x4 + x5 + x6\n a == b^2", data = HS6),
               "fitted lavaan objects")
})

test_that("equality constraints and fixed values are respected", {
  a <- implied_tetrads("f =~ 1*x1 + a*x2 + a*x3 + x4", seed = 1)
  b <- implied_tetrads("f =~ x1 + x2 + x3 + x4", seed = 1)
  expect_equal(c(a$n_vanishing, a$df), c(b$n_vanishing, b$df))
  ## a fixed cross-loading of zero is no loading; a free one removes tetrads
  c <- implied_tetrads("visual =~ x1 + x2 + x3 + 0*x4\n textual =~ x4 + x5 + x6", seed = 1)
  d <- implied_tetrads("visual =~ x1 + x2 + x3 + x4\n textual =~ x4 + x5 + x6", seed = 1)
  expect_identical(c$vanishing$tetrad, implied_tetrads(m2, seed = 1)$vanishing$tetrad)
  expect_lt(d$n_vanishing, c$n_vanishing)
})

test_that("arguments passed to lavaanify are used", {
  a <- implied_tetrads(m2, seed = 1, orthogonal = TRUE)
  b <- implied_tetrads("visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6\n visual ~~ 0*textual",
                       seed = 1)
  expect_identical(a$vanishing$tetrad, b$vanishing$tetrad)
  expect_warning(implied_tetrads(m2, seed = 1, foo = 1), "Ignored")
  expect_message(implied_tetrads(m2, seed = 1, fixed.x = TRUE), "fixed.x")
})

test_that("the random state is left alone when there was none", {
  if (exists(".Random.seed", envir = globalenv())) {
    old <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", old, envir = globalenv()))
    rm(".Random.seed", envir = globalenv())
  }
  cta(m2, data = HS6, seed = 1)
  expect_false(exists(".Random.seed", envir = globalenv()))
})

test_that("summary(all = TRUE) shows all vanishing tetrads with their test status", {
  r <- cta(m2, data = HS6, seed = 1)
  out <- capture.output(summary(r, all = TRUE))
  expect_true(any(grepl(sprintf("All model-implied vanishing tetrads (%d", r$n_vanishing), out,
                        fixed = TRUE)))
  expect_equal(sum(grepl("  yes", out)), r$df)
})

test_that("non-default tolerances are shown", {
  r <- cta(m2, data = HS6, seed = 1, tol = cta_tol(rank = 1e-8))
  expect_true(any(grepl("tolerances differ", capture.output(r))))
  expect_true(any(grepl("rank 1e-08", capture.output(summary(r)))))
})

test_that("the result has the documented components", {
  r <- cta(m2, data = HS6, seed = 1)
  expect_s3_class(r, "cta")
  expect_named(r, c("chisq", "df", "pvalue", "n_vanishing", "N", "tetrads", "table", "reps",
                    "rep_sets", "diagnostics", "settings", "call"))
  expect_named(r$tetrads, c("tetrad", "value", "se", "z"))
  expect_equal(r$settings[c("type", "dist", "N", "model_input", "draws", "seed", "reps")],
               list(type = "cov", dist = "normal", N = 301L, model_input = "syntax", draws = 5L,
                    seed = 1, reps = 1L))
  expect_equal(r$diagnostics$ranks[["main"]], r$df)
  expect_length(r$diagnostics$coincidences, 0)
  expect_null(r$diagnostics$implied_matrix)
  expect_equal(r$tetrads$z, r$tetrads$value / r$tetrads$se)
  expect_false(is.null(attr(r, "semCTA_boot")))
  im <- quiet(cta(unclass(lavaan::lavInspect(lavaan::cfa(m2, data = HS6), "implied")$cov),
                  data = HS6))
  expect_equal(im$settings$model_input, "matrix")
  expect_named(im$diagnostics$implied_matrix,
               c("decimals", "decimals_cor", "max_vanishing_rel", "min_nonvanishing_rel"))
})

test_that("a subset of the variables gives the test of the sub-model", {
  r <- cta(m2, data = HS6, seed = 1, vars = c("x1", "x2", "x3", "x4", "x5"))
  expect_equal(r$settings$vars, paste0("x", 1:5))
  expect_equal(nrow(r$table), 15)
  expect_equal(r$df, implied_tetrads(m2, vars = paste0("x", 1:5), seed = 1)$df)
})

test_that("the estimator of a fitted model does not change T", {
  a <- cta(lavaan::cfa(m2, data = HS6), seed = 1)
  b <- cta(lavaan::cfa(m2, data = HS6, estimator = "MLR"), seed = 1)
  c <- cta(lavaan::cfa(m2, data = HS6, std.lv = TRUE), seed = 1)
  expect_equal(b$chisq, a$chisq, tolerance = 1e-12)
  expect_equal(c$chisq, a$chisq, tolerance = 1e-12)
})

test_that("ordinal data with missing values are deleted listwise", {
  D <- make_ordinal(); D[c(2, 9), 1] <- NA
  expect_message(r <- cta("F =~ u1 + u2 + u3 + u4 + u5", data = D, ordered = TRUE, seed = 1),
                 "2 case")
  expect_equal(r$N, 598)
  expect_true(any(grepl("Listwise deletion: 2 of 600", r$settings$notes)))
})
