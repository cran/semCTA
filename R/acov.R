## Asymptotic covariance matrices of the off-diagonal sample moments ------------
## Covariance of sqrt(N)(s - sigma) for the off-diagonal pairs in the order
## of .all_pairs(), scaled as lavaan's gamma.

## Normal theory, covariance version: s_eg s_fh + s_eh s_fg (Bollen & Ting
## 1993, eq. 17). Bollen & Ting (2000, eq. 15) print a minus sign; the plus
## sign reproduces their Table 1.
.gamma_normal_cov <- function(M) {
  pr <- .all_pairs(nrow(M)); E <- pr[, 1L]; F <- pr[, 2L]
  M[E, E, drop = FALSE] * M[F, F, drop = FALSE] + M[E, F, drop = FALSE] * M[F, E, drop = FALSE]
}

## Normal theory, correlation version (Bollen & Ting 1993, eq. 23):
## 1/2 r_ef r_gh (r_eg^2 + r_eh^2 + r_fg^2 + r_fh^2) + r_eg r_fh + r_eh r_fg
##   - r_ef (r_fg r_fh + r_eg r_eh) - r_gh (r_fg r_eg + r_fh r_eh).
.gamma_normal_cor <- function(R) {
  pr <- .all_pairs(nrow(R)); E <- pr[, 1L]; F <- pr[, 2L]; m <- nrow(pr)
  A <- R[E, E, drop = FALSE]   # r_eg
  B <- R[F, F, drop = FALSE]   # r_fh
  C <- R[E, F, drop = FALSE]   # r_eh
  D <- R[F, E, drop = FALSE]   # r_fg
  ref <- matrix(R[cbind(E, F)], m, m)            # r_ef (row)
  rgh <- matrix(R[cbind(E, F)], m, m, byrow = TRUE)  # r_gh (column)
  0.5 * ref * rgh * (A^2 + C^2 + D^2 + B^2) + A * B + C * D -
    ref * (D * B + A * C) - rgh * (D * A + B * C)
}

## ADF covariance of all second moments, m_efgh - s_ef s_gh (Bollen & Ting
## 2000, eq. 13), in lavaan's order. The fourth-order moments have divisor N
## as in their eq. 14; the covariances have divisor N too, as in lavaan's
## gamma.
.gamma_adf_full <- function(X) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  Xc <- sweep(X, 2L, colMeans(X), "-")
  lo <- rep(seq_len(p), times = p:1L)
  hi <- unlist(lapply(seq_len(p), function(k) k:p))
  Z <- Xc[, lo, drop = FALSE] * Xc[, hi, drop = FALSE]
  s <- colMeans(Z)
  G <- crossprod(Z) / n - tcrossprod(s)
  nm <- paste0(colnames(X)[lo], "~~", colnames(X)[hi])
  dimnames(G) <- list(nm, nm)
  list(G = G, lo = lo, hi = hi, s = s)
}

## ADF, covariance version: off-diagonal block of the full Gamma.
.gamma_adf_cov <- function(X) {
  full <- .gamma_adf_full(X)
  off <- which(full$lo != full$hi)
  G <- full$G[off, off, drop = FALSE]
  dimnames(G) <- NULL
  G
}

## ADF, correlation version (Bollen & Ting 1993, eq. 22) by the delta method.
.gamma_adf_cor <- function(X) {
  full <- .gamma_adf_full(X)
  p <- ncol(as.matrix(X))
  Sn <- matrix(0, p, p)
  Sn[cbind(full$lo, full$hi)] <- full$s
  Sn[cbind(full$hi, full$lo)] <- full$s
  .delta_cor(full$G, Sn, full$lo, full$hi)
}

## K' G K from all second moments (moment k is the pair lo[k], hi[k]) to the
## correlations, with derivatives at the covariance matrix S.
.delta_cor <- function(G, S, lo, hi) {
  p <- nrow(S); q <- length(lo)
  pr <- .all_pairs(p); m <- nrow(pr)
  pos <- matrix(0L, p, p)
  pos[cbind(lo, hi)] <- seq_len(q)
  pos[cbind(hi, lo)] <- seq_len(q)
  K <- matrix(0, q, m)
  for (u in seq_len(m)) {
    e <- pr[u, 1L]; f <- pr[u, 2L]
    see <- S[e, e]; sff <- S[f, f]; r <- S[e, f] / sqrt(see * sff)
    K[pos[e, f], u] <- 1 / sqrt(see * sff)
    K[pos[e, e], u] <- -r / (2 * see)
    K[pos[f, f], u] <- -r / (2 * sff)
  }
  crossprod(K, G %*% K)
}

## Row indices of the moments "a~~b" (either orientation) in a labelled Gamma.
.gamma_index <- function(rn, a, b) {
  i1 <- match(paste0(a, "~~", b), rn); i2 <- match(paste0(b, "~~", a), rn)
  ifelse(is.na(i1), i2, i1)
}

## non-zero variance rows "a~~a": a Gamma of covariances
.gamma_has_variances <- function(Gamma, vars) {
  rn <- gsub("[[:space:]]", "", rownames(Gamma))
  if (!length(rn)) return(FALSE)
  iv <- match(paste0(vars, "~~", vars), rn)
  iv <- iv[!is.na(iv)]
  length(iv) > 0L && any(Gamma[iv, ] != 0)
}

## Rows of the moments a~~b of a labelled Gamma (user or lavaan).
.gamma_idx <- function(Gamma, a, b) {
  rn <- gsub("[[:space:]]", "", rownames(Gamma))
  cn <- gsub("[[:space:]]", "", colnames(Gamma))
  idx <- if (length(rn) && identical(rn, cn)) .gamma_index(rn, a, b) else rep(NA_integer_, length(a))
  if (anyNA(idx))
    stop("The asymptotic covariance matrix has no element for ",
         paste(paste0(a, "~~", b)[is.na(idx)], collapse = ", "), call. = FALSE)
  idx
}

## Covariance-moment Gamma -> asymptotic covariance of the correlations by the
## delta method, evaluated at the covariance matrix S.
.gamma_delta_cor_by_label <- function(Gamma, S, vars) {
  p <- length(vars)
  lo <- rep(seq_len(p), times = p:1L)
  hi <- unlist(lapply(seq_len(p), function(k) k:p))
  idx <- .gamma_idx(Gamma, vars[lo], vars[hi])
  G <- Gamma[idx, idx, drop = FALSE]
  G <- (G + t(G)) / 2
  dimnames(G) <- NULL
  .delta_cor(G, S[vars, vars, drop = FALSE], lo, hi)
}

## Off-diagonal block picked by label ("a~~b" or "b~~a"), not rescaled: the
## input must be the covariance of sqrt(N)(s - sigma), as lavaan's "gamma".
.gamma_by_label <- function(Gamma, vars) {
  pr <- .all_pairs(length(vars))
  idx <- .gamma_idx(Gamma, vars[pr[, 1L]], vars[pr[, 2L]])
  G <- Gamma[idx, idx, drop = FALSE]
  dimnames(G) <- NULL
  (G + t(G)) / 2
}

## lavaan's gamma of an ordinal fit has threshold rows ("u1|t1").
.gamma_threshold_rows <- function(Gamma) {
  rn <- rownames(Gamma)
  if (is.null(rn)) return(character(0))
  rn[grepl("|", rn, fixed = TRUE)]
}
.gamma_is_ordinal <- function(Gamma) length(.gamma_threshold_rows(Gamma)) > 0L
