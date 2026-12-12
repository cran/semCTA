test_that("media_use_sim is reproduced by its generating code", {
  expect_equal(dim(media_use_sim), c(1000, 7))
  expect_equal(names(media_use_sim), c("truth", "tv", "paper", "web", "social", "know", "talk"))
  expect_equal(as.vector(table(media_use_sim$truth)), c(500, 500))
  v <- names(media_use_sim)[-1]
  sim <- function(S, seed) {
    set.seed(seed)
    X <- matrix(rnorm(500 * 6), 500) %*% chol(S)
    colnames(X) <- v
    as.data.frame(round(X, 6))
  }
  L <- c(.70, .60, .55, .50, .45, .40)
  Sr <- tcrossprod(L); diag(Sr) <- 1
  Phi <- matrix(c(1, .35, .15, .10, .35, 1, .30, .05, .15, .30, 1, .40, .10, .05, .40, 1), 4)
  g <- c(.35, .30, .25, .20); b <- c(.60, .50)
  Sf <- matrix(0, 6, 6)
  Sf[1:4, 1:4] <- Phi
  Sf[1:4, 5:6] <- outer(drop(Phi %*% g), b); Sf[5:6, 1:4] <- t(Sf[1:4, 5:6])
  Sf[5:6, 5:6] <- tcrossprod(b); diag(Sf)[5:6] <- 1
  expect_equal(sim(Sr, 20261107), media_ref(), ignore_attr = TRUE)
  expect_equal(sim(Sf, 20261108), media_form(), ignore_attr = TRUE)
})
