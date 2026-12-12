## Objects and functions shared by the tests.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

PD <- lavaan::PoliticalDemocracy
HS6 <- lavaan::HolzingerSwineford1939[, paste0("x", 1:6)]
m2 <- "visual =~ x1 + x2 + x3\n textual =~ x4 + x5 + x6"
m10a <- "f1 =~ y1 + y2 + y3 + y4\n f2 =~ y5 + y6 + y7 + y8"
m10b <- paste(m10a, "\n y1 ~~ y5\n y2 ~~ y6\n y3 ~~ y7\n y4 ~~ y8\n y2 ~~ y4\n y6 ~~ y8")

media_ref <- function() subset(media_use_sim, truth == "reflective", select = -truth)
media_form <- function() subset(media_use_sim, truth == "formative", select = -truth)
m_ref <- "F =~ tv + paper + web + social\n know ~ F\n talk ~ F\n know ~~ talk"
m_form <- "eta =~ know + talk\n eta ~ tv + paper + web + social"

## A tetrad up to sign: its sorted positions and the pair (g, j).
tetrad_key <- function(lab, v) {
  i <- match(strsplit(gsub("^t\\(|\\)$", "", lab), ",")[[1]], v)
  paste(paste(sort(i), collapse = ""), paste(sort(c(i[1], i[4])), collapse = ""), sep = "|")
}

## Vanishing tetrads as compact index strings ("1234"), df and their number.
vanish_idx <- function(model, vars, seed = 1, ...) {
  it <- implied_tetrads(model, vars = vars, seed = seed, ...)
  list(set = compact(it$vanishing$index), df = it$df, n = it$n_vanishing)
}

## Five ordinal items of one factor.
make_ordinal <- function(n = 600, seed = 21) {
  set.seed(seed)
  f <- rnorm(n)
  Y <- sapply(1:5, function(i) 0.7 * f + rnorm(n, sd = 0.7))
  D <- as.data.frame(Y); names(D) <- paste0("u", 1:5)
  for (j in 1:5) D[[j]] <- cut(Y[, j], c(-Inf, -0.5, 0.3, 1, Inf), labels = FALSE)
  D
}

## Independent implementation of T0 and T1 for raw data (tt: positions).
ref_T <- function(X, tt, adf = FALSE, stat = "T0") {
  N <- nrow(X)
  S <- if (adf) stats::cov(X) * (N - 1) / N else stats::cov(X)
  p <- nrow(S); pr <- t(utils::combn(p, 2)); id <- matrix(0L, p, p)
  id[pr] <- seq_len(nrow(pr)); id <- id + t(id)
  J <- matrix(0, nrow(pr), nrow(tt))
  for (k in seq_len(nrow(tt))) {
    r <- tt[k, ]
    J[id[r[1], r[2]], k] <- J[id[r[1], r[2]], k] + S[r[3], r[4]]
    J[id[r[3], r[4]], k] <- J[id[r[3], r[4]], k] + S[r[1], r[2]]
    J[id[r[1], r[3]], k] <- J[id[r[1], r[3]], k] - S[r[2], r[4]]
    J[id[r[2], r[4]], k] <- J[id[r[2], r[4]], k] - S[r[1], r[3]]
  }
  G <- if (!adf) S[pr[, 1], pr[, 1]] * S[pr[, 2], pr[, 2]] + S[pr[, 1], pr[, 2]] * S[pr[, 2], pr[, 1]] else {
    D <- sweep(X, 2, colMeans(X)); W <- D[, pr[, 1]] * D[, pr[, 2]]
    crossprod(W) / N - tcrossprod(colMeans(W)) }
  V <- crossprod(J, G %*% J)
  t0 <- S[tt[, 1:2, drop = FALSE]] * S[tt[, 3:4, drop = FALSE]] -
    S[tt[, c(1, 3), drop = FALSE]] * S[tt[, c(2, 4), drop = FALSE]]
  if (stat == "T0") N * drop(crossprod(t0, solve(V, t0))) else N * sum(t0^2 / diag(V))
}

tetrad_pos <- function(lab, vars) t(vapply(strsplit(gsub("t\\(|\\)", "", lab), ","),
                                        function(v) match(v, vars), integer(4)))

## Normal-theory covariance of all second moments, and the delta method to
## correlations.
full_normal_gamma <- function(S) {
  p <- nrow(S)
  lo <- rep(seq_len(p), times = p:1); hi <- unlist(lapply(seq_len(p), function(k) k:p))
  q <- length(lo); G <- matrix(0, q, q)
  for (u in 1:q) for (w in 1:q)
    G[u, w] <- S[lo[u], lo[w]] * S[hi[u], hi[w]] + S[lo[u], hi[w]] * S[hi[u], lo[w]]
  list(G = G, lo = lo, hi = hi)
}
delta_cor <- function(S, full) {
  p <- nrow(S); pr <- semCTA:::.all_pairs(p)
  pos <- matrix(0, p, p)
  pos[cbind(full$lo, full$hi)] <- seq_along(full$lo); pos[cbind(full$hi, full$lo)] <- seq_along(full$lo)
  K <- matrix(0, length(full$lo), nrow(pr))
  for (u in seq_len(nrow(pr))) {
    e <- pr[u, 1]; f <- pr[u, 2]; r <- S[e, f] / sqrt(S[e, e] * S[f, f])
    K[pos[e, f], u] <- 1 / sqrt(S[e, e] * S[f, f])
    K[pos[e, e], u] <- -r / (2 * S[e, e]); K[pos[f, f], u] <- -r / (2 * S[f, f])
  }
  t(K) %*% full$G %*% K
}

## Bollen & Ting (1993), Example 1 (N = 138) and Example 3 (N = 2000)
x6 <- paste0("x", 1:6)
S1 <- lower_rowwise(c(6.982,
                      4.686, 6.047,
                      4.335, 3.307, 5.037,
                      -2.294, -1.453, -1.979, 5.569,
                      -2.209, -1.262, -1.738, 3.931, 5.328,
                      -1.671, -1.401, -1.564, 3.915, 3.601, 4.977), x6)
m_sym_ang <- "sym =~ x1 + x2 + x3\n ang =~ x4 + x5 + x6"
pr8 <- c("t(x1,x2,x3,x4)", "t(x1,x2,x3,x5)", "t(x1,x2,x3,x6)", "t(x1,x4,x5,x6)",
         "t(x1,x4,x2,x3)", "t(x1,x5,x2,x3)", "t(x1,x6,x2,x3)", "t(x1,x6,x4,x5)")
xy_vars <- c("x1", "x2", "x3", "y1", "y2", "y3")
R3 <- lower_rowwise(c(1,
                      0.73218, 1,
                      0.71263, 0.61605, 1,
                      0.65140, 0.56910, 0.88900, 1,
                      0.75321, 0.65899, 0.64722, 0.82760, 1,
                      0.69263, 0.60523, 0.60106, 0.76872, 0.87026, 1), xy_vars)
m_xl <- local({
  base <- "xi =~ x1 + x2 + x3\n eta =~ y1 + y2 + y3\n eta ~ xi\n"
  list(a = paste0(base, "y1 ~ x3"), b = paste0(base, "x3 ~ y1"), c = paste0(base, "x3 ~~ y1"))
})
