test_that("tetrads are enumerated three per quadruple and sum to zero", {
  tt <- semCTA:::.all_tetrads(5)
  expect_equal(nrow(tt), 15)
  expect_equal(unname(tt[1:3, ]), rbind(c(1, 2, 3, 4), c(1, 3, 4, 2), c(1, 4, 2, 3)))
  S <- cov(HS6)
  v <- semCTA:::.tet_values(S, semCTA:::.all_tetrads(6))
  expect_lt(max(abs(colSums(matrix(v, 3)))), 1e-12)
})

test_that("labels and keys", {
  v <- c("a", "b", "c", "d")
  tt <- semCTA:::.parse_tetrads(c("t(a,b,c,d)", "a, c, d, b"), v)
  expect_equal(semCTA:::.tet_labels(tt, v), c("t(a,b,c,d)", "t(a,c,d,b)"))
  ## a tetrad and its negative have the same key
  k <- semCTA:::.tet_keys(semCTA:::.parse_tetrads(c("t(a,b,c,d)", "t(b,a,d,c)", "t(a,c,d,b)"), v), v)
  expect_equal(k[1], k[2])
  expect_false(k[1] == k[3])
  expect_equal(semCTA:::.parse_tetrads(matrix(1:4, 1), v), tt[1, , drop = FALSE])
})

test_that("the gradient matches the dense Jacobian of a direct computation", {
  S <- cov(HS6)
  tt <- semCTA:::.all_tetrads(6)[c(1, 5, 9, 40), ]
  G <- semCTA:::.gamma_normal_cov(S)
  V <- semCTA:::.sigma_tt(S, tt, G)
  expect_equal(diag(V), semCTA:::.sigma_tt_diag(S, tt, G), tolerance = 1e-12)
  eps <- 1e-6; pr <- semCTA:::.all_pairs(6)
  J <- sapply(seq_len(nrow(pr)), function(k) {
    E <- matrix(0, 6, 6); E[pr[k, 1], pr[k, 2]] <- E[pr[k, 2], pr[k, 1]] <- eps
    (semCTA:::.tet_values(S + E, tt) - semCTA:::.tet_values(S - E, tt)) / (2 * eps)
  })
  expect_equal(t(J), semCTA:::.dense_jac(semCTA:::.tet_grad(S, tt), nrow(pr)), tolerance = 1e-6)
})
