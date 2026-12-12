## Model-implied vanishing tetrads and their nonredundant subsets -------------

## lavaanify() with the defaults of lavaan::sem(), except fixed.x = FALSE, so
## that the covariances of exogenous covariates are drawn like other free
## parameters.
.partable_from_syntax <- function(model, ...) {
  args <- list(model = model, meanstructure = FALSE, int.ov.free = TRUE,
               int.lv.free = FALSE, auto.fix.first = TRUE, auto.fix.single = TRUE,
               auto.var = TRUE, auto.cov.lv.x = TRUE, auto.cov.y = TRUE,
               auto.th = TRUE, auto.delta = TRUE, auto.efa = TRUE, fixed.x = FALSE)
  extra <- list(...)
  norm <- .norm_opt
  if (length(extra) && (is.null(names(extra)) || any(!nzchar(names(extra)))))
    .check_dots(extra, TRUE)
  nx <- norm(names(extra))
  bad <- names(extra)[nx %in% .lavaan_data_opts]
  if (length(bad)) .stop_data_opts(bad)
  if (any(nx == "fixed_x")) { extra <- extra[nx != "fixed_x"]; nx <- nx[nx != "fixed_x"] }
  ok <- nx %in% setdiff(norm(names(formals(lavaan::lavaanify))), "...")
  if (any(!ok))
    warning("Ignored argument(s): ", paste(names(extra)[!ok], collapse = ", "), call. = FALSE)
  extra <- extra[ok]; nx <- nx[ok]
  ## as in lavaan::cfa(): std.lv = TRUE frees the first loadings
  if (any(nx == "std_lv") && isTRUE(extra[[which(nx == "std_lv")[1L]]]) &&
      !any(nx == "auto_fix_first"))
    args$auto.fix.first <- FALSE
  args <- args[!(norm(names(args)) %in% nx)]
  args <- c(args, extra)
  pt <- do.call(lavaan::lavaanify, args)
  as.data.frame(pt, stringsAsFactors = FALSE)
}

.check_partable <- function(pt) {
  multi <- function(g) !is.null(g) && length(unique(g[pt$op %in% c("=~", "~", "~~")])) > 1L
  if (multi(pt$group) || multi(pt$block))
    stop("Multiple-group and multilevel models are not supported.", call. = FALSE)
  ## lavaan's '<~' fixes the disturbance of the composite to zero, which is
  ## not the causal-indicator model of Bollen and Ting (2000)
  bad <- setdiff(unique(pt$op), c("=~", "~", "~~", "~1", "|", "~*~", ":=", "==", "<", ">", "da"))
  if (length(bad))
    stop("Unsupported operator(s): ", paste(bad, collapse = ", "),
         if ("<~" %in% bad) "; write causal indicators as 'f ~ x1 + x2' (see ?cta)", call. = FALSE)
  invisible(TRUE)
}

## What is needed to draw parameter values from a parameter table. `ordered`:
## ordinal variables, whose residual variances are drawn as well.
.draw_spec <- function(pt, ordered = character(0), fitted = FALSE) {
  .check_partable(pt)
  par <- which(pt$op %in% c("=~", "~", "~~"))
  n <- nrow(pt)
  exo <- if (is.null(pt$exo)) integer(n) else pt$exo
  label <- if (is.null(pt$label)) rep("", n) else pt$label
  plabel <- if (is.null(pt$plabel)) rep("", n) else pt$plabel
  isvar <- pt$op == "~~" & pt$lhs == pt$rhs
  ord_resid <- isvar & pt$lhs %in% ordered
  drawable <- seq_len(n) %in% par & (pt$free > 0L | exo == 1L | ord_resid)
  fixed <- seq_len(n) %in% par & !drawable
  fixval <- rep(NA_real_, n)
  fixval[fixed] <- pt$ustart[fixed]
  if (fitted && !is.null(pt$est)) {
    miss <- fixed & is.na(fixval)
    fixval[miss] <- pt$est[miss]
  }
  if (any(fixed & is.na(fixval))) {
    bad <- which(fixed & is.na(fixval))
    stop("Value of fixed parameter(s) unknown: ",
         paste(pt$lhs[bad], pt$op[bad], pt$rhs[bad], collapse = "; "), call. = FALSE)
  }
  ## equality groups (union-find): shared free index, shared label, "=="
  parent <- seq_len(n)
  find <- function(x) { while (parent[x] != x) x <- parent[x]; x }
  unite <- function(a, b) { ra <- find(a); rb <- find(b); if (ra != rb) parent[rb] <<- ra }
  fr <- pt$free; fr[!(seq_len(n) %in% par)] <- 0L
  for (f in unique(fr[fr > 0L])) {
    w <- which(fr == f)
    if (length(w) > 1L) for (k in w[-1L]) unite(w[1L], k)
  }
  lab <- label; lab[!(seq_len(n) %in% par)] <- ""
  for (l in unique(lab[nzchar(lab)])) {
    w <- which(lab == l)
    if (length(w) > 1L) for (k in w[-1L]) unite(w[1L], k)
  }
  honorable <- TRUE
  con <- which(pt$op %in% c("==", "<", ">"))
  ref_row <- function(s) {
    s <- gsub("[[:space:]]", "", s)
    k <- which(seq_len(n) %in% par & ((nzchar(plabel) & plabel == s) | (nzchar(label) & label == s)))
    if (length(k)) k[1L] else NA_integer_
  }
  for (k in con) {
    if (pt$op[k] != "==") { honorable <- FALSE; next }
    a <- ref_row(pt$lhs[k]); b <- ref_row(pt$rhs[k])
    if (is.na(a) || is.na(b)) { honorable <- FALSE; next }
    unite(a, b)
  }
  root <- vapply(seq_len(n), find, integer(1))
  for (r in unique(root[par])) {
    mem <- which(root == r & seq_len(n) %in% par)
    if (any(fixed[mem]) && any(drawable[mem])) {
      v <- fixval[mem[fixed[mem]][1L]]
      fixval[mem] <- v; fixed[mem] <- TRUE; drawable[mem] <- FALSE
    }
  }
  ov <- lavaan::lavNames(pt, "ov")
  lv <- lavaan::lavNames(pt, "lv")
  list(pt = pt, par = par, drawable = drawable, fixed = fixed, fixval = fixval,
       root = root, isvar = isvar, honorable = honorable, ov = ov, lv = lv)
}

## One random admissible parameter vector (values for all partable rows).
.draw_values <- function(spec) {
  pt <- spec$pt
  val <- spec$fixval
  dr <- which(spec$drawable)
  if (length(dr)) {
    for (r in unique(spec$root[dr])) {
      mem <- dr[spec$root[dr] == r]
      k <- mem[1L]
      v <- if (pt$op[k] %in% c("=~", "~")) {
        stats::runif(1, 0.3, 1) * sample(c(-1, 1), 1)
      } else if (spec$isvar[k]) {
        stats::runif(1, 0.5, 1.5)
      } else {
        ## covariances away from 0, where cross-factor tetrads lose rank and
        ## the pivots become ill-conditioned; the generic results are the same
        stats::runif(1, 0.1, 0.3) * sample(c(-1, 1), 1)
      }
      val[mem] <- v
    }
  }
  val
}

## Sigma = F (I - A)^{-1} S (I - A)^{-T} F' (RAM form).
.ram_implied <- function(spec, val) {
  pt <- spec$pt
  nm <- unique(c(spec$ov, spec$lv))
  k <- length(nm)
  A <- matrix(0, k, k, dimnames = list(nm, nm))
  S <- matrix(0, k, k, dimnames = list(nm, nm))
  for (r in spec$par) {
    op <- pt$op[r]; l <- pt$lhs[r]; h <- pt$rhs[r]
    if (op == "=~") A[h, l] <- A[h, l] + val[r]
    else if (op == "~") A[l, h] <- A[l, h] + val[r]
    else { S[l, h] <- val[r]; S[h, l] <- val[r] }
  }
  IA <- diag(k) - A
  if (rcond(IA) < 1e-10) return(NULL)
  B <- solve(IA)
  Sig <- B %*% S %*% t(B)
  dimnames(Sig) <- list(nm, nm)
  Sig[spec$ov, spec$ov, drop = FALSE]
}

## Random admissible implied correlation matrices of `vars`.
.random_implied <- function(spec, vars, draws, max_tries = 200L) {
  out <- vector("list", draws)
  for (d in seq_len(draws)) {
    ok <- FALSE
    for (it in seq_len(max_tries)) {
      Sig <- .ram_implied(spec, .draw_values(spec))
      if (is.null(Sig)) next
      Sig <- Sig[vars, vars, drop = FALSE]
      if (any(!is.finite(Sig)) || any(diag(Sig) <= 0)) next
      R <- stats::cov2cor(Sig)
      if (min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 1e-6) {
        out[[d]] <- R; ok <- TRUE; break
      }
    }
    if (!ok) stop("No positive definite random parameter draw found; check the model.",
                  call. = FALSE)
  }
  out
}

## Relative tetrad size |a - b| / max(|a|, |b|, 1e-3) at a correlation matrix.
.rel_tetrad <- function(R, tets) {
  a <- R[tets[, c(1L, 2L), drop = FALSE]] * R[tets[, c(3L, 4L), drop = FALSE]]
  b <- R[tets[, c(1L, 3L), drop = FALSE]] * R[tets[, c(2L, 4L), drop = FALSE]]
  abs(a - b) / pmax(abs(a), abs(b), 1e-3)
}

## Structure of a model given as syntax, a fitted lavaan object or an implied
## covariance matrix. `arg` names the caller's argument in messages.
.cta_structure <- function(x, vars = NULL, draws = 5L, tol = cta_tol(), ..., arg = "fit_or_model") {
  draws <- .check_count(draws, "draws", min = 3)
  tol <- .check_tol(tol)
  vars <- .check_vars(vars)
  notes <- character(0)
  R_hat <- NULL; draw_spec <- NULL
  .check_model_input(x, arg)
  if (is.matrix(x) && is.numeric(x)) {
    kind <- "matrix"
    M <- .check_sym(x, arg, label = sprintf("The implied matrix ('%s')", arg))
    if (is.null(vars)) vars <- colnames(M)
    .need_vars(vars, colnames(M), "the implied matrix")
    M <- M[vars, vars, drop = FALSE]
    if (any(diag(M) <= 0) ||
        min(eigen(stats::cov2cor(M), symmetric = TRUE, only.values = TRUE)$values) <= 1e-8)
      stop("The implied matrix is not positive definite.", call. = FALSE)
    R_hat <- stats::cov2cor(M)
    Rlist <- list(R_hat)
    tvan <- tol$vanish_matrix
    ## a single parameter vector (Bauldry & Bollen, 2016)
    notes <- c(notes, paste("Vanishing tetrads were read from the supplied implied matrix, not",
                            "from random draws: a tetrad that vanishes only for these parameter",
                            "values counts as implied. Give the model as lavaan syntax for the",
                            "structural set."))
  } else {
    if (.is_lavaan(x)) {
      kind <- "lavaan"
      if (isTRUE(.lav_opt(x, "conditional.x")))
        stop("Fits with conditional.x = TRUE are not supported.", call. = FALSE)
      ## a non-converged or unfitted object is used for its structure
      if (!isTRUE(tryCatch(lavaan::lavInspect(x, "converged"), error = function(e) TRUE)))
        warning(if (isFALSE(.lav_opt(x, "do.fit")))
                  "The lavaan object was not fitted; its starting values are used."
                else "The lavaan model did not converge; check the fit.", call. = FALSE)
      pt <- as.data.frame(lavaan::parTable(x), stringsAsFactors = FALSE)
      spec <- .draw_spec(pt, ordered = lavaan::lavNames(x, "ov.ord"), fitted = TRUE)
      if (is.null(vars)) vars <- spec$ov
      imp <- lavaan::lavInspect(x, "implied")
      if (is.list(imp) && is.null(imp$cov) && length(imp) == 1L) imp <- imp[[1L]]
      Sh <- imp$cov
      .need_vars(vars, colnames(Sh), "the model")
      Sh <- Sh[vars, vars, drop = FALSE]   # by name: lavaan reorders variables
      if (all(diag(Sh) > 0)) R_hat <- stats::cov2cor(Sh)
    } else {
      kind <- "syntax"
      pt <- .partable_from_syntax(paste(x, collapse = "\n"), ...)
      spec <- .draw_spec(pt, fitted = FALSE)
      if (is.null(vars)) vars <- spec$ov
    }
    .need_vars(vars, spec$ov, "the observed variables of the model")
    if (spec$honorable) {
      Rlist <- .random_implied(spec, vars, draws)
      draw_spec <- spec
    } else {
      ## nonlinear or inequality constraints: only the fitted values
      if (is.null(R_hat))
        stop("Models with nonlinear or inequality constraints must be given as fitted lavaan objects.",
             call. = FALSE)
      start <- kind == "lavaan" && isFALSE(.lav_opt(x, "do.fit"))
      what <- if (start) "lavaan's starting values only (constraints; do.fit = FALSE)" else
        "the estimates only (constraints)"
      warning("Vanishing tetrads determined at ", what, ".", call. = FALSE)
      notes <- c(notes, paste0("Vanishing tetrads determined at ", what, "."))
      Rlist <- list(R_hat)
    }
    tvan <- tol$vanish
  }
  if (length(vars) < 4L) stop("At least four observed variables are needed.", call. = FALSE)
  tets <- .all_tetrads(length(vars))
  rel <- vapply(Rlist, .rel_tetrad, numeric(nrow(tets)), tets = tets)
  if (!is.matrix(rel)) rel <- matrix(rel, ncol = length(Rlist))
  van_each <- rel <= tvan
  vanish <- apply(van_each, 1L, all)
  coincidence <- which(apply(van_each, 1L, any) & !vanish)
  if (length(coincidence))
    notes <- c(notes, sprintf(paste("%d tetrad(s) vanished at some random draws but not at all",
                                    "of them (not treated as implied)."), length(coincidence)))
  matrix_check <- NULL
  if (kind == "matrix") matrix_check <- .check_implied_matrix(M, rel[, 1L], vanish, tets, vars, tol)
  zero_var <- .zero_variance_all(Rlist, tets, which(vanish), tol)
  if (length(zero_var))
    notes <- c(notes, sprintf(paste("%d vanishing tetrad(s) have zero first-order asymptotic",
                                    "variance under the model (all four of their covariances are",
                                    "zero); they cannot enter the test."), length(zero_var)))
  theta_only <- integer(0)
  if (!is.null(R_hat) && kind == "lavaan" && length(Rlist) > 1L) {
    theta_only <- which(.rel_tetrad(R_hat, tets) <= 1e-6 & !vanish)
    if (length(theta_only))
      warning(sprintf("%d tetrad(s) vanish at the estimates but are not implied by the model.",
                      length(theta_only)), call. = FALSE)
  }
  ## `pt` is used by cta_boot() to fit the model by ML
  list(kind = kind, vars = vars, tets = tets, vanish = vanish, R = Rlist, R_hat = R_hat,
       coincidence = coincidence, theta_only = theta_only, notes = notes,
       tol_vanish = tvan, draws = length(Rlist), matrix_check = matrix_check,
       zero_var = zero_var, spec = draw_spec, tol = tol, redraws = 0L,
       pt = if (kind == "matrix") NULL else pt)
}

## Fresh random draws after a failed rank check. The vanishing and the
## zero-variance sets are generic and must come out the same.
.redraw_structure <- function(s) {
  Rlist <- .random_implied(s$spec, s$vars, s$draws)
  rel <- vapply(Rlist, .rel_tetrad, numeric(nrow(s$tets)), tets = s$tets)
  if (!is.matrix(rel)) rel <- matrix(rel, ncol = length(Rlist))
  vanish <- apply(rel <= s$tol_vanish, 1L, all)
  zero_var <- if (identical(vanish, s$vanish)) .zero_variance_all(Rlist, s$tets, which(vanish), s$tol)
  if (!identical(vanish, s$vanish) || !identical(zero_var, s$zero_var)) {
    hint <- .tol_hint(s$tol)
    stop("The vanishing tetrads differ between independent random draws",
         if (nzchar(hint)) "." else "; please report this model.", hint, call. = FALSE)
  }
  s$R <- Rlist
  s$redraws <- s$redraws + 1L
  s
}

## Vanishing tetrads with zero first-order variance at R (relative to the
## largest, with the pivot tolerance): all four covariances are zero.
.zero_variance <- function(R, tets, V, tol) {
  if (!length(V)) return(integer(0))
  d0 <- .sigma_tt_diag(R, tets[V, , drop = FALSE], .gamma_normal_cor(R))
  mx <- max(d0)
  if (!(mx > 0)) return(V)
  V[d0 <= tol$rank * mx]
}

## zero variance at every draw, as for the vanishing set
.zero_variance_all <- function(Rlist, tets, V, tol) {
  zv <- .zero_variance(Rlist[[1L]], tets, V, tol)
  for (R in Rlist[-1L]) {
    if (!length(zv)) break
    zv <- intersect(zv, .zero_variance(R, tets, V, tol))
  }
  zv
}

.stop_zero_variance <- function(n) {
  stop(sprintf("None of the %d vanishing tetrad(s) can be tested: all have zero variance.", n),
       call. = FALSE)
}

## Decimals to which all entries of M are rounded (0-10), or NA.
.input_decimals <- function(M) {
  for (d in 0:10)
    if (all(abs(M - round(M, d)) <= 1e-12 * pmax(1, abs(M)))) return(d)
  NA_integer_
}

## Classification check for a user-supplied implied matrix. A tetrad must be
## clearly vanishing (relative size <= tol$vanish_matrix) or clearly not.
## semCTA stops when a non-vanishing tetrad (a) has relative size below
## tol$ambiguous, or (b) lies within the worst-case rounding error of zero,
## |a'b' - c'e'| <= delta (|a'| + |b'| + |c'| + |e'|) + 2 delta^2 with
## delta = 0.5 * 10^-d for a matrix rounded to d decimals, or when (c) the
## smallest non-vanishing relative tetrad is less than tol$gap times the
## largest vanishing one.
.check_implied_matrix <- function(M, rel, vanish, tets, vars, tol) {
  in_bound <- function(X, del) {
    a <- X[tets[, c(1L, 2L), drop = FALSE]]; b <- X[tets[, c(3L, 4L), drop = FALSE]]
    c <- X[tets[, c(1L, 3L), drop = FALSE]]; e <- X[tets[, c(2L, 4L), drop = FALSE]]
    bound <- del * (abs(a) + abs(b) + abs(c) + abs(e)) + 2 * del^2
    abs(a * b - c * e) <= bound * (1 + 1e-8)
  }
  d <- .input_decimals(M)
  amb <- !vanish & rel < tol$ambiguous
  if (!is.na(d)) amb <- amb | (!vanish & in_bound(M, 0.5 * 10^(-d)))
  ## The same on the correlation scale: a covariance matrix built as
  ## D round(R, k) D from a published table does not look rounded, but
  ## cov2cor() recovers round(R, k) up to the first-order error `tolR` that
  ## rounding M induces. R counts as rounded to k decimals when every
  ## correlation lies within tolR of the grid and tolR is at most 5% of it.
  R <- stats::cov2cor(M)
  dg <- diag(M)
  off <- lower.tri(R)
  tolR <- matrix(0, nrow(M), ncol(M))
  if (!is.na(d))
    tolR <- 0.5 * 10^(-d) * (1 / sqrt(tcrossprod(dg)) + abs(R) / 2 * outer(1 / dg, 1 / dg, "+"))
  find_grid <- function(tl) {
    for (k in 0:10) {
      if (max(tl[off]) > 0.05 * 10^(-k)) break
      if (all(abs(R - round(R, k))[off] <= 1e-12 + tl[off])) return(k)
    }
    NA_integer_
  }
  dR <- find_grid(0 * tolR); tolR_used <- 0
  if (is.na(dR) && !is.na(d)) { dR <- find_grid(tolR); tolR_used <- max(tolR[off]) }
  if (!is.na(dR)) amb <- amb | (!vanish & in_bound(R, 0.5 * 10^(-dR) + tolR_used))
  gap_ok <- TRUE
  if (any(vanish) && any(!vanish))
    gap_ok <- min(rel[!vanish]) / max(max(rel[vanish]), .Machine$double.eps) >= tol$gap
  info <- list(decimals = d, decimals_cor = dR,
               max_vanishing_rel = if (any(vanish)) max(rel[vanish]) else NA_real_,
               min_nonvanishing_rel = if (any(!vanish)) min(rel[!vanish]) else NA_real_)
  if (any(amb) || !gap_ok) {
    o <- order(rel)
    o <- if (any(amb)) o[amb[o]] else o[!vanish[o]]
    o <- o[seq_len(min(3L, length(o)))]
    show <- .label_list(sprintf("%s %.2g", .tet_labels(tets[o, , drop = FALSE], vars), rel[o]),
                        max = 3L)
    stop("Ambiguous vanishing tetrads in the implied matrix (", show,
         "); give more digits or the model syntax (?cta_tol).", call. = FALSE)
  }
  info
}

## Sequential nonredundant selection, equivalent to sweeping the implied
## tetrad covariance matrix in the order `idx` (row indices of `tets`): a
## tetrad is kept when its pivot, relative to the largest variance of the
## candidates, exceeds `tol`. Returns the kept rows in processing order.
.select_nonredundant <- function(R, tets, idx, tol) {
  if (!length(idx)) return(integer(0))
  G <- .gamma_normal_cor(R)
  sub <- tets[idx, , drop = FALSE]
  gr <- .tet_grad(R, sub)
  d0 <- .sigma_tt_diag(R, sub, G)
  scale <- max(d0)
  if (!(scale > 0)) return(integer(0))
  keep <- integer(0)
  L <- matrix(0, 0, 0)
  W <- matrix(0, nrow(G), 0)   # G %*% J of the kept tetrads
  for (q in seq_along(idx)) {
    Pq <- gr$P[q, ]; Cq <- gr$C[q, ]
    vkk <- d0[q] / scale
    if (length(keep)) {
      vSk <- drop(crossprod(W[Pq, , drop = FALSE], Cq)) / scale
      w <- forwardsolve(L, vSk)
      d <- vkk - sum(w^2)
    } else {
      w <- numeric(0); d <- vkk
    }
    if (d > tol) {
      r <- length(keep)
      L2 <- matrix(0, r + 1L, r + 1L)
      if (r) { L2[seq_len(r), seq_len(r)] <- L; L2[r + 1L, seq_len(r)] <- w }
      L2[r + 1L, r + 1L] <- sqrt(d)
      L <- L2
      W <- cbind(W, G[, Pq, drop = FALSE] %*% Cq)
      keep <- c(keep, idx[q])
    }
  }
  keep
}

## Selection with a stability check: the rank must agree across the check
## tolerances and further draws.
.select_checked <- function(struct, idx, tol) {
  sel <- .select_nonredundant(struct$R[[1L]], struct$tets, idx, tol$rank)
  ranks <- c(main = length(sel))
  for (tr in tol$rank_check)
    ranks[paste0("tol=", format(tr))] <- length(.select_nonredundant(struct$R[[1L]], struct$tets, idx, tr))
  if (length(struct$R) > 1L) {
    for (d in 2:min(3L, length(struct$R)))
      ranks[paste0("draw", d)] <- length(.select_nonredundant(struct$R[[d]], struct$tets, idx, tol$rank))
  }
  ## A single parameter vector allows no fresh draws. When only the tighter
  ## check tolerances keep more tetrads, the extra pivots are numerical error
  ## at the precision limit of the matrix (see .rank_precision_note()).
  if (length(unique(ranks)) > 1L && length(struct$R) == 1L) {
    rc <- tol$rank_check
    rk <- ranks[paste0("tol=", vapply(rc, format, ""))]
    tight <- rc < tol$rank
    if (any(!tight) && any(tight) && all(rk[!tight] == ranks[["main"]]) &&
        all(rk[tight] > ranks[["main"]]))
      return(list(sel = sel, ranks = ranks))
  }
  if (length(unique(ranks)) > 1L)
    .stop_unstable(paste0("The number of nonredundant tetrads is not stable (",
                          paste(names(ranks), ranks, sep = " = ", collapse = ", "), ")."))
  list(sel = sel, ranks = ranks)
}

## Note for a result accepted by the precision rule of .select_checked().
## `what`: "" or the model's name.
.rank_precision_note <- function(ranks, what = "") {
  if (is.null(ranks) || length(unique(ranks)) <= 1L) return(character(0))
  main <- ranks[["main"]]
  other <- ranks[names(ranks) != "main" & ranks != main]
  sprintf(paste0("Rank check at the tightest tolerance%s set aside (%s%d nonredundant tetrads ",
                 "at the main tolerance, %s): numerical error of the matrix; reps > 1 may fail ",
                 "or inflate chisq (use lavaan syntax)."),
          if (length(other) > 1L) "s" else "", if (nzchar(what)) paste0(what, "; ") else "",
          main, paste(sprintf("%d at %s", other, sub("^tol=", "", names(other))), collapse = " and "))
}
