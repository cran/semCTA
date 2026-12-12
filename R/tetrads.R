## Tetrad algebra -------------------------------------------------------------
## A tetrad in Kelley's notation is tau_ghij = s_gh s_ij - s_gi s_hj
## (Bollen & Ting 2000, eq. 1). For each quadruple a < b < c < d the three
## tetrads are enumerated in the fixed order
##   tau_abcd = s_ab s_cd - s_ac s_bd
##   tau_acdb = s_ac s_db - s_ad s_cb
##   tau_adbc = s_ad s_bc - s_ab s_dc
## and they satisfy tau_abcd + tau_acdb + tau_adbc = 0 identically.

## All 3 * choose(p, 4) tetrads as an integer matrix with columns g, h, i, j.
.all_tetrads <- function(p) {
  p <- as.integer(p)
  cm <- utils::combn(p, 4L)
  a <- cm[1L, ]; b <- cm[2L, ]; c <- cm[3L, ]; d <- cm[4L, ]
  n <- ncol(cm)
  m <- rbind(cbind(a, b, c, d), cbind(a, c, d, b), cbind(a, d, b, c))
  idx <- as.vector(rbind(seq_len(n), n + seq_len(n), 2L * n + seq_len(n)))
  m <- m[idx, , drop = FALSE]
  storage.mode(m) <- "integer"
  dimnames(m) <- list(NULL, c("g", "h", "i", "j"))
  m
}

## Values of tetrads (rows of `tets`, integer indices) in matrix M.
.tet_values <- function(M, tets) {
  if (!nrow(tets)) return(numeric(0))
  M[tets[, c(1L, 2L), drop = FALSE]] * M[tets[, c(3L, 4L), drop = FALSE]] - M[tets[, c(1L, 3L), drop = FALSE]] * M[tets[, c(2L, 4L), drop = FALSE]]
}

## Labels in Kelley notation with variable names, e.g. "t(y1,y2,y3,y4)".
.tet_labels <- function(tets, vars) {
  if (!nrow(tets)) return(character(0))
  sprintf("t(%s,%s,%s,%s)", vars[tets[, 1L]], vars[tets[, 2L]], vars[tets[, 3L]], vars[tets[, 4L]])
}

## Key identifying a tetrad up to sign: its quadruple and the pairing it
## does not use.
.tet_keys <- function(tets, vars) {
  if (!nrow(tets)) return(character(0))
  nm <- matrix(vars[tets], ncol = 4L)
  vapply(seq_len(nrow(nm)), function(k) {
    g <- nm[k, 1L]; h <- nm[k, 2L]; i <- nm[k, 3L]; j <- nm[k, 4L]
    pr <- sort(c(paste(sort(c(g, j)), collapse = "~"), paste(sort(c(h, i)), collapse = "~")))
    paste0(paste(sort(c(g, h, i, j)), collapse = ","), "|", paste(pr, collapse = "+"))
  }, character(1))
}

## Tetrads given by the user: labels "t(g,h,i,j)" (or "g,h,i,j"), or a
## 4-column matrix of names or positions. Returns indices into `vars`.
.split_tet_labels <- function(tetrads) {
  s <- sub("^t\\((.*)\\)$", "\\1", gsub("[[:space:]]", "", tetrads))
  parts <- strsplit(s, ",", fixed = TRUE)
  bad <- is.na(tetrads) | grepl("[()]|^,|,,|,$", s) | lengths(parts) != 4L
  if (!length(tetrads) || any(bad))
    stop("Tetrad labels must look like \"t(y1,y2,y3,y4)\": ",
         paste0("\"", tetrads[bad], "\"", collapse = ", "), call. = FALSE)
  do.call(rbind, parts)
}

.parse_tetrads <- function(tetrads, vars, where = "'vars'") {
  if (is.character(tetrads) && is.null(dim(tetrads))) {
    nm <- .split_tet_labels(tetrads)
  } else {
    if (!is.matrix(tetrads) || ncol(tetrads) != 4L || !nrow(tetrads) || anyNA(tetrads) ||
        !(is.numeric(tetrads) || is.character(tetrads)))
      stop("'tetrads' must be a vector of labels or a 4-column matrix of names or positions.",
           call. = FALSE)
    nm <- tetrads
    if (is.numeric(nm)) {
      if (any(nm < 1 | nm > length(vars) | nm != round(nm)))
        stop(sprintf("Positions in 'tetrads' must be whole numbers from 1 to %d (%s).",
                     length(vars), where), call. = FALSE)
      nm <- matrix(vars[nm], ncol = 4L)
    }
  }
  idx <- matrix(match(nm, vars), ncol = 4L)
  if (anyNA(idx))
    stop("Unknown variable(s) in 'tetrads': ", paste(unique(nm[is.na(idx)]), collapse = ", "),
         call. = FALSE)
  if (any(apply(idx, 1L, function(r) length(unique(r)) != 4L)))
    stop("Each tetrad must involve four distinct variables.", call. = FALSE)
  storage.mode(idx) <- "integer"
  dimnames(idx) <- list(NULL, c("g", "h", "i", "j"))
  idx
}

## Off-diagonal pairs ---------------------------------------------------------
## Pairs (e, f) with e < f are numbered in column-wise lower-triangle order
## (s21, s31, ..., sp1, s32, ...), the order lavaan uses for "e~~f" labels.

.pair_index <- function(i, j, p) {
  lo <- pmin(i, j); hi <- pmax(i, j)
  as.integer((lo - 1L) * p - lo * (lo - 1L) / 2L + (hi - lo))
}

## Matrix (m x 2) of all pairs in that order.
.all_pairs <- function(p) {
  lo <- rep(seq_len(p - 1L), times = (p - 1L):1L)
  hi <- unlist(lapply(seq_len(p - 1L), function(k) (k + 1L):p))
  cbind(e = lo, f = hi)
}

## Sparse gradient of tau_ghij = s_gh s_ij - s_gi s_hj: d/d s_gh = s_ij,
## d/d s_ij = s_gh, d/d s_gi = -s_hj, d/d s_hj = -s_gi, the partial
## derivatives in eq. 16 of Bollen & Ting (2000), as written out by Johnson &
## Bodner (2007, p. 123).
## Returns pair indices P and coefficients C, both k x 4.
.tet_grad <- function(M, tets) {
  p <- nrow(M)
  g <- tets[, 1L]; h <- tets[, 2L]; i <- tets[, 3L]; j <- tets[, 4L]
  P <- cbind(.pair_index(g, h, p), .pair_index(i, j, p),
             .pair_index(g, i, p), .pair_index(h, j, p))
  C <- cbind(M[cbind(i, j)], M[cbind(g, h)], -M[cbind(h, j)], -M[cbind(g, i)])
  list(P = P, C = C)
}

## Dense Jacobian (m x k) from the sparse form.
.dense_jac <- function(gr, m) {
  k <- nrow(gr$P)
  J <- matrix(0, m, k)
  for (a in 1:4) J[cbind(gr$P[, a], seq_len(k))] <- J[cbind(gr$P[, a], seq_len(k))] + gr$C[, a]
  J
}

## Sigma_tt = J' Sigma_ss J (Bollen & Ting 2000, eq. 16) for a set of tetrads.
.sigma_tt <- function(M, tets, G) {
  gr <- .tet_grad(M, tets)
  J <- .dense_jac(gr, nrow(G))
  crossprod(J, G %*% J)
}

## Diagonal of Sigma_tt for many tetrads without forming J.
.sigma_tt_diag <- function(M, tets, G) {
  if (!nrow(tets)) return(numeric(0))
  gr <- .tet_grad(M, tets)
  out <- numeric(nrow(tets))
  for (a in 1:4) for (b in 1:4)
    out <- out + gr$C[, a] * gr$C[, b] * G[cbind(gr$P[, a], gr$P[, b])]
  out
}
