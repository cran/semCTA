test_that("normal-theory covariance version uses the plus sign", {
  G <- semCTA:::.gamma_normal_cov(bt2000_sim)
  full <- full_normal_gamma(bt2000_sim)
  off <- which(full$lo != full$hi)
  expect_equal(unname(G), full$G[off, off], tolerance = 1e-14)
})

test_that("closed-form correlation version equals the delta method", {
  for (S in list(bt2000_sim, union_S, poldem_S)) {
    G1 <- semCTA:::.gamma_normal_cor(cov2cor(S))
    expect_lt(max(abs(G1 - delta_cor(S, full_normal_gamma(S)))), 1e-12)
  }
})

test_that("ADF gamma equals lavaan's gamma", {
  D <- sim_nonnormal(300, 5)
  fit <- lavaan::cfa("f =~ v1 + v2 + v3 + v4 + v5", data = D)
  Gl <- lavaan::lavInspect(fit, "gamma")
  mine <- semCTA:::.gamma_adf_full(as.matrix(D))$G
  expect_equal(unname(mine), unname(Gl[rownames(mine), colnames(mine)]), tolerance = 1e-12)
  expect_equal(semCTA:::.gamma_by_label(Gl, names(D)), semCTA:::.gamma_adf_cov(as.matrix(D)),
               tolerance = 1e-12)
  ## correlation version: delta method applied to lavaan's gamma
  Sn <- cov(D) * (nrow(D) - 1) / nrow(D)
  lo <- rep(1:5, times = 5:1); hi <- unlist(lapply(1:5, function(k) k:5))
  lab <- paste0(names(D)[lo], "~~", names(D)[hi])
  G2 <- delta_cor(Sn, list(G = Gl[lab, lab], lo = lo, hi = hi))
  expect_lt(max(abs(semCTA:::.gamma_adf_cor(as.matrix(D)) - G2)), 1e-12)
})

test_that("gamma is matched by label in either order", {
  vars <- c("a", "b", "c", "d")
  pr <- semCTA:::.all_pairs(4)
  lab <- paste0(vars[pr[, 2]], "~~", vars[pr[, 1]])
  G <- diag(6) + 0.1; dimnames(G) <- list(lab, lab)
  expect_equal(semCTA:::.gamma_by_label(G, vars), unname(G))
  expect_error(semCTA:::.gamma_by_label(G[-1, -1], vars), "no element")
  expect_error(semCTA:::.gamma_by_label(unname(G), vars), "no element")
})

test_that("the ADF gamma approaches the normal-theory one for normal data", {
  set.seed(5)
  X <- matrix(rnorm(20000 * 4), 20000, 4) %*% chol(cov2cor(stress_S) + diag(.5, 4))
  colnames(X) <- paste0("v", 1:4)
  Gn <- semCTA:::.gamma_normal_cov(cov(X))
  expect_lt(max(abs(semCTA:::.gamma_adf_cov(X) - Gn)) / max(abs(Gn)), 0.05)
  G <- lavaan::lavInspect(lavaan::cfa("f =~ v1 + v2 + v3 + v4", data = as.data.frame(X)), "gamma")
  expect_true(semCTA:::.gamma_has_variances(G, colnames(X)))
  var <- vapply(strsplit(rownames(G), "~~"), function(z) z[1] == z[2], TRUE)
  expect_false(semCTA:::.gamma_has_variances(G[!var, !var], colnames(X)))
})
