test_that("nested test: sets are subset-consistent and the difference is the difference", {
  n <- cta_nested(m10a, m10b, data = PD, seed = 1, reps = 4)
  expect_true(all(n$tetrads_fewer$tetrad %in% n$tetrads_more$tetrad))
  expect_equal(n$test$chisq[3], n$test$chisq[1] - n$test$chisq[2])
  expect_equal(n$test$pvalue[3], pchisq(n$test$chisq[3], 6, lower.tail = FALSE))
  expect_equal(nrow(n$reps), 4)
  expect_true(all(n$reps$T_diff >= 0))
  ## T of L equals tetrad_test() of its set
  t <- tetrad_test(n$tetrads_fewer$tetrad, data = PD)
  expect_equal(t$chisq, n$test$chisq[2], tolerance = 1e-10)
})

test_that("models in the wrong order are swapped", {
  expect_message(n <- cta_nested(simplex_model, onefactor4, sample.cov = mcardle_S,
                                 sample.nobs = 204, seed = 1), "swapped")
  expect_true(n$swapped)
  expect_equal(round(n$test$chisq[3], 2), 4.30)
})

test_that("models that are not nested, or equivalent, are refused", {
  x4 <- paste0("x", 1:4)
  d <- HS6[, 1:4]
  expect_error(cta_nested("xi =~ x1 + x4\n xi ~ x2 + x3", "xi =~ x1 + x3\n xi ~ x2 + x4",
                          data = d, seed = 1), "not tetrad-nested")
  expect_error(cta_nested("xi =~ x1 + x4\n xi ~ x2 + x3", "xi =~ x2 + x3\n xi ~ x1 + x4",
                          data = d, seed = 1), "same vanishing tetrads")
  expect_error(cta_nested(m2, "f =~ x1 + x2 + x3 + x4", data = HS6, seed = 1),
               "different observed variables")
})

test_that("fitted models supply the sample, which must be the same", {
  fa <- lavaan::cfa(m10a, data = PD); fb <- lavaan::cfa(m10b, data = PD)
  a <- cta_nested(fa, fb, seed = 1)
  b <- cta_nested(m10a, m10b, data = PD, seed = 1)
  expect_equal(a$test$chisq, b$test$chisq, tolerance = 1e-10)
  fc <- lavaan::cfa(m10b, data = PD[-1, ])
  expect_error(cta_nested(fa, fc, seed = 1), "different samples")
  expect_error(cta_nested(m10a, m10b, seed = 1), "No sample information")
})

test_that("a less restrictive model without vanishing tetrads tests M alone", {
  n <- quiet(cta_nested("F =~ tv + paper + web + social\n know ~ F",
                        "eta =~ know\n eta ~ tv + paper + web + social",
                        data = media_ref()[, 1:5], seed = 1))
  expect_equal(n$test$df[2], 0)
  expect_equal(n$test$chisq[3], n$test$chisq[1])
})

test_that("the subset-consistent search, and pairs for which no such set exists", {
  skip_on_cran()
  set.seed(12); n <- 500; f <- rnorm(n)
  v <- c(paste0("y1_", 1:4), paste0("y2_", 1:5))
  D <- as.data.frame(sapply(v, function(i) .7 * f + rnorm(n, sd = sqrt(.51))))
  M <- paste("G =~", paste(v, collapse = " + "))
  orth <- "F1 =~ y1_1 + y1_2 + y1_3 + y1_4\n F2 =~ y2_1 + y2_2 + y2_3 + y2_4 + y2_5\n F1 ~~ 0*F2"
  r <- quiet(cta_nested(M, paste0(orth, "\n y1_4 ~~ y1_3"), data = D, seed = 1))
  expect_true(r$diagnostics$consistent_search)
  expect_true(all(r$tetrads_fewer$tetrad %in% r$tetrads_more$tetrad))
  expect_true(any(grepl("semCTA chose", r$settings$notes)))
  expect_equal(quiet(cta_nested(M, orth, data = D, seed = 1))$test$df, c(27, 26, 1))
  ## every vanishing tetrad of the bifactor model has zero variance under M
  D6 <- setNames(D[, 1:6], c("a1", "a2", "a3", "b1", "b2", "b3"))
  mm <- "F1 =~ a1 + a2 + a3\n F2 =~ b1 + b2 + b3\n F1 ~~ 0*F2"
  bif <- paste("G =~ a1 + a2 + a3 + b1 + b2 + b3\n F1 =~ a1 + a2 + a3\n F2 =~ b1 + b2 + b3",
               "G ~~ 0*F1\n G ~~ 0*F2\n F1 ~~ 0*F2", sep = "\n ")
  expect_error(quiet(cta_nested(mm, bif, data = D6, seed = 1)), "No subset-consistent")
})

test_that("the media-use example separates the two models", {
  a <- quiet(cta_nested(m_ref, m_form, data = media_ref(), seed = 1))
  b <- quiet(cta_nested(m_ref, m_form, data = media_form(), seed = 1))
  expect_equal(a$test$df, c(8, 3, 5))
  expect_gt(a$test$pvalue[3], .05)
  expect_lt(b$test$pvalue[3], .001)
  expect_gt(b$test$pvalue[2], .05)
})

test_that("the order of the arguments fixes the order of the variables", {
  n <- cta_nested(m10a, m10b, data = PD, seed = 1, vars = paste0("y", 8:1))
  expect_equal(n$settings$vars, paste0("y", 8:1))
  expect_equal(n$test$df, c(19, 13, 6))
  expect_true(all(n$tetrads_fewer$tetrad %in% n$tetrads_more$tetrad))
})

test_that("the nested result has the documented components", {
  n <- cta_nested(m10a, m10b, data = PD, seed = 1)
  expect_s3_class(n, "cta_nested")
  expect_named(n, c("test", "tetrads_more", "tetrads_fewer", "n_vanishing", "reps", "swapped",
                    "N", "diagnostics", "settings", "call"))
  expect_equal(n$test$model, c("more restrictive (M)", "less restrictive (L)",
                               "difference (M - L)"))
  expect_equal(nrow(n$tetrads_more), 19)
  expect_false(n$swapped)
  expect_equal(n$diagnostics$ranks_more[["main"]], 19)
  expect_equal(n$reps$T_diff, n$test$chisq[3])
})

test_that("the correlation and ADF versions and implied-matrix input", {
  for (args in list(list(type = "cor"), list(dist = "adf"), list(type = "cor", dist = "adf"))) {
    n <- do.call(cta_nested, c(list(m10a, m10b, data = PD, seed = 1), args))
    expect_equal(n$test$chisq[3], n$test$chisq[1] - n$test$chisq[2])
    expect_gte(n$test$chisq[3], 0)
  }
  imp <- unclass(lavaan::lavInspect(lavaan::cfa(m10b, data = PD), "implied")$cov)
  n <- quiet(cta_nested(m10a, imp, data = PD, seed = 1))
  expect_equal(n$test$df, c(19, 13, 6))
  expect_true(any(grepl("^Vanishing tetrads of L were read", semCTA:::.nested_notes(n))))
})
