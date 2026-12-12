test_that("the bootstrap statistics agree with a direct computation", {
  r <- cta(m10b, data = PD, seed = 1)
  b <- quiet(cta_boot(r, B = 20, seed = 4, keep = TRUE))
  X <- as.matrix(PD[, r$settings$vars])
  Sig <- lavaan::lavInspect(lavaan::sem(m10b, data = PD), "implied")$cov[colnames(X), colnames(X)]
  Xc <- sweep(X, 2, colMeans(X))
  Z <- Xc %*% solve(chol(crossprod(Xc) / 74)) %*% chol(Sig)
  expect_equal(cov(Z), unname(Sig), tolerance = 1e-10, ignore_attr = TRUE)
  set.seed(4)
  i <- sample.int(75, 75, replace = TRUE)
  tt <- tetrad_pos(r$tetrads$tetrad, colnames(X))
  expect_equal(unname(b$T_star[1, 1]), ref_T(Z[i, ], tt), tolerance = 1e-8)
  expect_equal(b$test$statistic, r$chisq, tolerance = 1e-10)
  n <- sum(b$T_star[, 1] >= r$chisq)
  expect_equal(b$test$p_boot, n / 20)
  expect_equal(b$test$p_boot_plus1, (n + 1) / 21)
  expect_equal(b$test$mc_se, sqrt(n / 20 * (1 - n / 20) / 20))
  expect_equal(b$sigma$source, "maximum likelihood fit of the model syntax")
})

test_that("a fitted ML model is used as it is, and the run is reproducible", {
  fit <- lavaan::sem(m10b, data = PD)
  r <- cta(fit, seed = 1)
  a <- quiet(cta_boot(r, B = 30, seed = 7))
  expect_equal(a$sigma$source, "the fitted lavaan object (ML)")
  expect_identical(quiet(cta_boot(r, B = 30, seed = 7))$test, a$test)
  ## with seed = NULL the random state at the start is kept
  set.seed(11)
  b <- quiet(cta_boot(r, B = 30))
  assign(".Random.seed", b$rng_state, envir = globalenv())
  expect_identical(quiet(cta_boot(r, B = 30))$test, b$test)
  expect_warning(cta_boot(r, B = 30, seed = 1), "B = 30")
})

test_that("nested tests and several sets are bootstrapped with the same resamples", {
  n <- cta_nested(m10a, m10b, data = PD, seed = 1, reps = 3)
  b <- quiet(cta_boot(n, B = 25, seed = 2, keep = TRUE))
  expect_equal(b$test$statistic, n$test$chisq, tolerance = 1e-10)
  expect_equal(nrow(b$sets), 9)
  expect_equal(b$sets$statistic[b$sets$model == "difference (M - L)"], n$reps$T_diff,
               tolerance = 1e-10)
  expect_equal(b$test$p_boot[3], mean(b$T_star[, "M1"] - b$T_star[, "LonM1"] >= n$test$chisq[3]))
  expect_length(b$set_labels, 3)
})

test_that("T1 uses all testable vanishing tetrads", {
  r <- cta(m10b, data = PD, seed = 1)
  b <- quiet(cta_boot(r, B = 10, seed = 3, stat = "T1"))
  v <- r$table$tetrad[r$table$vanishing]
  X <- as.matrix(PD[, r$settings$vars])
  expect_equal(b$test$statistic, ref_T(X, tetrad_pos(v, colnames(X)), stat = "T1"),
               tolerance = 1e-8)
  expect_equal(b$test$tetrads, length(v))
  expect_true(is.na(b$test$p_asymptotic))
  n <- quiet(cta_boot(cta_nested(m10a, m10b, data = PD, seed = 1), stat = "T1", B = 10, seed = 4))
  expect_equal(round(n$test$statistic[1:2], 2), c(276.08, 40.87))
  expect_equal(n$test$tetrads, c(138L, 40L, 98L))
})

test_that("user-supplied sets", {
  r <- cta(m10b, data = PD, seed = 1, reps = 2)
  a <- quiet(cta_boot(r, B = 20, seed = 5, sets = r$rep_sets[[2]]))
  b <- quiet(cta_boot(r, B = 20, seed = 5))
  expect_equal(a$test$statistic, r$reps$chisq[2], tolerance = 1e-10)
  expect_equal(a$test$p_boot, b$sets$p_boot[2])
  expect_error(cta_boot(r, sets = r$rep_sets[[1]][-1]), "Set 1")
  expect_error(cta_boot(r, sets = c(r$rep_sets[[1]][-1], "t(y1,y2,y3,y4)")), "Set 1")
  expect_error(cta_boot(r, B = 20, stat = "T1", sets = r$rep_sets[[1]]), "T0")
})

test_that("the bootstrap is refused where it is not defined", {
  S <- cov(PD[, paste0("y", 1:8)])
  expect_error(cta_boot(cta(m10b, sample.cov = S, sample.nobs = 75, seed = 1)), "raw data")
  D <- make_ordinal()
  expect_error(cta_boot(cta("F =~ u1 + u2 + u3 + u4 + u5", data = D, ordered = TRUE, seed = 1)),
               "ordinal")
  expect_error(cta_boot(tetrad_test("t(y1,y2,y3,y4)", data = PD)), "cta_nested")
  expect_error(cta_boot(list()), "cta_nested")
  imp <- lavaan::lavInspect(lavaan::sem(m10b, data = PD), "implied")$cov
  expect_error(cta_boot(quiet(cta(unclass(imp), data = PD, seed = 1))), "syntax")
})

test_that("political democracy (Bollen & Ting, 1998): semCTA's seeded bootstrap p-values", {
  skip_on_cran()
  n <- cta_nested(m10a, m10b, data = PD, seed = 1)
  b <- cta_boot(n, seed = 1998201)
  ## Bollen & Ting (1998, p. 96) print .047, .377 and .019 from their own 1000
  ## replications; these values come from semCTA's seed and set
  expect_equal(b$test$p_boot, c(.054, .391, .024))
  expect_identical(b$B, 1000L)
})

test_that("the result records the settings of the run", {
  r <- cta(m10b, data = PD, seed = 1, reps = 2)
  b <- quiet(cta_boot(r, B = 20, seed = 6))
  expect_s3_class(b, "cta_boot")
  expect_equal(b[c("B", "stat", "seed", "type", "dist", "N", "nested", "root")],
               list(B = 20L, stat = "T0", seed = 6, type = "cov", dist = "normal", N = 75L,
                    nested = FALSE, root = "cholesky"))
  expect_equal(b$set_labels, lapply(r$rep_sets, list))
  expect_lt(b$transform_check, 1e-8)
  expect_identical(b$skipped, 0L)
  expect_null(b$T_star)
  expect_identical(b$rng_kind, RNGkind())
})

test_that("the ADF and correlation versions are bootstrapped in their own version", {
  a <- cta(m10b, data = PD, seed = 1, dist = "adf", type = "cor")
  b <- quiet(cta_boot(a, B = 20, seed = 8))
  expect_equal(b$test$statistic, a$chisq, tolerance = 1e-10)
  expect_equal(c(b$type, b$dist), c("cor", "adf"))
  expect_equal(b$test$p_asymptotic, a$pvalue)
})
