## Bootstrap p-values (Bollen & Ting 1998; Johnson & Bodner 2007) ---------------

## Kept by cta() and cta_nested() in attr(, "semCTA_boot"). `sets`: per set,
## the row indices of the tested tetrads of each model (M first).
.boot_info <- function(kind, inputs, structs, smp, sets, T, sample_from_fit) {
  ## keep only the columns an ML refit can use (observed variables and 'vars')
  raw <- smp$raw
  if (!is.null(raw)) {
    ov <- unlist(lapply(structs, function(s)
      if (is.data.frame(s$pt)) lavaan::lavNames(s$pt, "ov") else character(0)))
    raw$df <- raw$df[, intersect(names(raw$df), union(structs[[1L]]$vars, ov)), drop = FALSE]
  }
  list(kind = kind,
       models = lapply(seq_along(structs), function(k) {
         s <- structs[[k]]
         list(input = if (.is_lavaan(inputs[[k]])) inputs[[k]] else NULL,
              kind = s$kind, pt = s$pt, vanish = which(s$vanish), zero_var = s$zero_var,
              R = s$R, tol = s$tol)
       }),
       vars = structs[[1L]]$vars, tets = structs[[1L]]$tets,
       type = smp$type, dist = smp$dist, N = smp$N, raw = raw,
       sets = sets, T = T, sample_from_fit = sample_from_fit)
}

## Why the bootstrap is not available for this result (or NULL). Johnson &
## Bodner (2007, p. 121) suggest that the bootstrap could be applied to
## ordinal indicators with the procedures of Hipp & Bollen (2003) but give no
## transformation, and semCTA implements none; the transformation of Bollen &
## Ting (1998, eq. 7) needs raw data and the ML implied matrix of the model.
.boot_refusal <- function(info) {
  if (identical(info$dist, "ordinal")) return("ordinal data are not supported")
  if (identical(info$dist, "user") || is.null(info$raw)) return("it needs raw data")
  if (any(vapply(info$models, function(m) identical(m$kind, "matrix"), logical(1))))
    return("it needs the model as lavaan syntax or a fitted lavaan object")
  if (!length(info$sets) || !length(info$sets[[1L]][[1L]]))
    return("the test has no nonredundant tetrads")
  NULL
}

## ML implied matrix of model `m` (Bollen & Ting 1998, p. 90): an ML fit on
## the same data as it is (MLM, MLR etc. have the ML estimates), otherwise a
## refit. Returns list(Sigma, source, warnings, improper) or list(error).
.boot_sigma <- function(m, df, vars, N, sample_from_fit, label) {
  fit <- m$input
  why_refit <- ""
  if (!is.null(fit) && sample_from_fit) {
    est <- tryCatch(lavaan::lavInspect(fit, "options")$estimator, error = function(e) NA)
    conv <- isTRUE(tryCatch(lavaan::lavInspect(fit, "converged"), error = function(e) FALSE))
    ## the transformation of Bollen & Ting (1998, p. 90) is defined for a
    ## complete N x q data matrix
    miss <- tryCatch(.lav_opt(fit, "missing"), error = function(e) NULL)
    listwise <- is.null(miss) || identical(miss, "listwise")
    if (identical(est, "ML") && conv && listwise) {
      imp <- lavaan::lavInspect(fit, "implied")
      if (is.list(imp) && is.null(imp$cov) && length(imp) == 1L) imp <- imp[[1L]]
      return(list(Sigma = unclass(imp$cov)[vars, vars, drop = FALSE],
                  source = "the fitted lavaan object (ML)", warnings = character(0),
                  improper = .boot_improper(fit)))
    }
    if (!listwise)
      why_refit <- sprintf(" (the fit used missing = \"%s\"; refitted with listwise deletion)", miss)
  }
  keep <- intersect(c("lhs", "op", "rhs", "user", "block", "group", "free", "ustart", "exo",
                      "label", "plabel", "lower", "upper"), names(m$pt))
  pt <- m$pt[, keep, drop = FALSE]
  ov <- lavaan::lavNames(pt, "ov")
  miss <- setdiff(ov, names(df))
  if (length(miss))
    return(list(error = sprintf("the data lack the variable(s) %s of the %s",
                                paste(miss, collapse = ", "), label)))
  wrn <- character(0)
  refit <- tryCatch(
    withCallingHandlers(
      lavaan::lavaan(model = pt, data = df[, ov, drop = FALSE], estimator = "ML", se = "none",
                     test = "standard"),
      warning = function(w) { wrn <<- c(wrn, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) e)
  if (inherits(refit, "error"))
    return(list(error = sprintf("lavaan could not fit the %s (%s)", label,
                                conditionMessage(refit))))
  wrn <- unique(gsub("[[:space:]]+", " ", trimws(wrn)))
  ## lavaan does not fit a model without free parameters
  if (identical(as.integer(lavaan::lavInspect(refit, "npar")), 0L))
    return(list(error = sprintf("the %s has no free parameters", label)))
  if (!isTRUE(lavaan::lavInspect(refit, "converged"))) {
    ## T does not change when a variable is rescaled
    scl <- any(grepl("times larger than others|variances are larger than", wrn))
    return(list(error = paste0(
      sprintf("the maximum likelihood fit of the %s did not converge", label),
      if (length(wrn)) paste0(" (lavaan warned: ", paste(wrn, collapse = "; "), ")"),
      if (scl) "; rescaling variables with very large or small variances may help")))
  }
  if (lavaan::lavInspect(refit, "nobs") != N)
    return(list(error = sprintf("the ML fit of the %s used %d cases, the test %d", label,
                                lavaan::lavInspect(refit, "nobs"), N)))
  imp <- lavaan::lavInspect(refit, "implied")
  if (is.list(imp) && is.null(imp$cov) && length(imp) == 1L) imp <- imp[[1L]]
  list(Sigma = unclass(imp$cov)[vars, vars, drop = FALSE],
       source = if (is.null(fit)) "maximum likelihood fit of the model syntax" else
         paste0("maximum likelihood refit of the lavaan model", why_refit), warnings = wrn,
       improper = .boot_improper(refit))
}

## an improper solution need not be the global ML minimum
.boot_improper <- function(fit) {
  ok <- tryCatch(suppressWarnings(lavaan::lavInspect(fit, "post.check")),
                 error = function(e) TRUE)
  !isTRUE(ok)
}

.boot_check_sigma <- function(Sig, m, tets, label) {
  if (any(!is.finite(Sig)) || any(diag(Sig) <= 0) ||
      min(eigen(stats::cov2cor(Sig), symmetric = TRUE, only.values = TRUE)$values) < 1e-10)
    return(sprintf("the ML implied matrix of the %s is not positive definite", label))
  V <- setdiff(m$vanish, m$zero_var)
  if (length(V)) {
    rel <- .rel_tetrad(stats::cov2cor(Sig), tets[V, , drop = FALSE])
    if (max(rel) > 1e-6)
      return(sprintf("the ML implied matrix of the %s does not satisfy its vanishing tetrads",
                     label))
  }
  NULL
}

## Bollen & Ting (1998) eq. (7): Z = X U_S^{-1} U_Sigma, X centred,
## S = X'X/(N - 1), U = upper Cholesky factor (M = U'U), in the order of 'vars'.
.boot_transform <- function(X, Sig) {
  Xc <- sweep(X, 2L, colMeans(X), "-")
  S <- crossprod(Xc) / (nrow(X) - 1)
  Xc %*% backsolve(chol(S), diag(ncol(X))) %*% chol(Sig)
}

## NULL for a degenerate resample
.boot_smp <- function(X, vars, type, dist) {
  S <- stats::cov(X)
  if (!all(is.finite(S)) || any(diag(S) <= 0)) return(NULL)
  if (min(eigen(stats::cov2cor(S), symmetric = TRUE, only.values = TRUE)$values) < 1e-10)
    return(NULL)
  suppressWarnings(.sample_from_data(X, vars, type, dist, character(0)))
}

## T0 = N t' Sigma_tt^-1 t (Johnson & Bodner 2007, eq. 1);
## T1 = N sum t^2 / diag(Sigma_tt) (Johnson & Bodner 2007, eq. 2)
.boot_T <- function(smp, tt, stat) {
  if (!nrow(tt)) return(0)
  if (stat == "T0")
    return(tryCatch(.tstat(smp, tt)$chisq, error = function(e) NA_real_))
  dg <- .sigma_tt_diag(smp$M, tt, smp$G)
  if (!all(is.finite(dg)) || any(dg <= 0)) return(NA_real_)
  smp$N * sum(.tet_values(smp$M, tt)^2 / dg)
}

.boot_p <- function(Tobs, Tb) {
  if (is.na(Tobs) || !length(Tb) || anyNA(Tb)) return(c(p_boot = NA, p_boot_plus1 = NA, mc_se = NA))
  B <- length(Tb); n <- sum(Tb >= Tobs); p <- n / B
  c(p_boot = p, p_boot_plus1 = (1 + n) / (B + 1), mc_se = sqrt(p * (1 - p) / B))
}

## User-supplied sets: each must be a nonredundant set of the model's
## testable vanishing tetrads of the model's size; for nested tests the set
## of L must be a subset of that of M.
.boot_user_sets <- function(sets, info) {
  vars <- info$vars; tets <- info$tets
  keys <- .tet_keys(tets, vars)
  nested <- info$kind == "nested"
  df <- vapply(info$sets[[1L]], length, integer(1))
  if (!is.list(sets) || is.data.frame(sets)) sets <- list(sets)
  if (nested && !is.null(names(sets)) && "more" %in% names(sets)) sets <- list(sets)
  if (!length(sets)) sets <- list(NULL)
  bad <- function(r, msg) stop(sprintf("Set %d of 'sets': %s.", r, msg), call. = FALSE)
  one <- function(spec, k, r) {
    idx <- tryCatch(.parse_tetrads(spec, vars, where = "the test"), error = function(e)
      bad(r, gsub("'tetrads'", "the set", sub("[.]$", "", conditionMessage(e)), fixed = TRUE)))
    row <- match(.tet_keys(idx, vars), keys)
    m <- info$models[[k]]
    if (!all(row %in% setdiff(m$vanish, m$zero_var)))
      bad(r, "not all tetrads are testable vanishing tetrads of the model")
    if (anyDuplicated(row) || length(row) != df[k])
      bad(r, sprintf("a nonredundant set has %d distinct tetrads", df[k]))
    if (length(.select_nonredundant(m$R[[1L]], tets, row, m$tol$rank)) != length(row))
      bad(r, "the tetrads are not nonredundant")
    row
  }
  lapply(seq_along(sets), function(r) {
    s <- sets[[r]]
    if (!nested) return(list(one(s, 1L, r)))
    if (!is.list(s) || is.null(s$more) || (df[2L] > 0L && is.null(s$fewer)))
      bad(r, "give a list with elements 'more' and 'fewer'")
    a <- one(s$more, 1L, r)
    b <- if (df[2L] > 0L) one(s$fewer, 2L, r) else integer(0)
    if (!all(b %in% a)) bad(r, "'fewer' must be a subset of 'more'")
    list(a, b)
  })
}

#' Bootstrap p-values for confirmatory tetrad tests
#'
#' Computes the bootstrap p-value of Bollen and Ting (1998) for a result of
#' [cta()] or [cta_nested()] computed from raw continuous data.
#'
#' The model is fitted by maximum likelihood (a lavaan ML fit on the same
#' data is used as it is) and the data are transformed so that their
#' covariance matrix equals the implied matrix \eqn{\hat\Sigma}:
#' \eqn{Z = X S^{-1/2} \hat\Sigma^{1/2}} with Cholesky roots (Bollen & Ting,
#' 1998, eq. 7). N rows of Z are drawn with replacement B times, and the
#' statistic is recomputed for the same tetrads. The p-value is
#' \eqn{B^{-1} \#\{T^* \ge T\}} (Johnson & Bodner, 2007, p. 124).
#'
#' For a nested test each model is bootstrapped with its own
#' \eqn{\hat\Sigma}, and the difference with \eqn{\hat\Sigma} of the more
#' restrictive model. `stat = "T1"` uses
#' \eqn{T_1 = N t' \mathrm{diag}(\Sigma_{tt})^{-1} t} over all vanishing
#' tetrads with nonzero variance (Johnson & Bodner, 2007, eq. 2, p. 117),
#' which needs no nonredundant set and has no chi-square reference.
#' Degenerate resamples (a singular covariance matrix, or a statistic that
#' cannot be computed, e.g. because the covariance matrix of the tetrads is
#' not positive definite) are replaced; `cta_boot()` stops when more than a
#' tenth of the resamples drawn are degenerate. The bootstrap needs raw continuous
#' data and a model given as syntax or a fitted lavaan object.
#'
#' @param object A result of [cta()] or [cta_nested()].
#' @param B Number of bootstrap resamples.
#' @param stat `"T0"`, the statistic of the test, or `"T1"`.
#' @param seed Optional random seed. With `seed = NULL` the random state at
#'   the start is kept in `rng_state`.
#' @param sets Optional nonredundant sets to bootstrap instead of those of
#'   `object`: a list of tetrad label vectors, or for a nested test a list
#'   of lists with elements `more` and `fewer`.
#' @param keep Keep the bootstrap statistics in `T_star`.
#' @return An object of class `"cta_boot"` with `test` (statistic, df,
#'   asymptotic and bootstrap p-values, \eqn{(1 + \#\{T^* \ge T\})/(B + 1)}
#'   and the Monte Carlo standard error; for `stat = "T1"` the column `df` is
#'   replaced by `tetrads`, the number of tetrads, and the asymptotic p-value
#'   is `NA`), `sets` (one block per set when
#'   several sets were bootstrapped), `set_labels`, `B`, `skipped`, `stat`,
#'   `seed`, `rng_kind`, `rng_state`, `sigma` (source of each
#'   \eqn{\hat\Sigma}), `transform_check`, `T_star`, `notes` and further
#'   settings.
#' @references
#' Bollen, K. A., & Ting, K.-f. (1998). Bootstrapping a test statistic for
#' vanishing tetrads. *Sociological Methods & Research, 27*(1), 77-102.
#' \doi{10.1177/0049124198027001002}
#'
#' Johnson, T. R., & Bodner, T. E. (2007). A note on the use of bootstrap
#' tetrad tests for covariance structures. *Structural Equation Modeling: A
#' Multidisciplinary Journal, 14*(1), 113-124. \doi{10.1080/10705510709336739}
#' @seealso [cta()], [cta_nested()]
#' @examples
#' ## Bollen & Ting (1998), political democracy, model 10b (N = 75)
#' m10b <- "f1 =~ y1 + y2 + y3 + y4
#'          f2 =~ y5 + y6 + y7 + y8
#'          y1 ~~ y5\n y2 ~~ y6\n y3 ~~ y7\n y4 ~~ y8\n y2 ~~ y4\n y6 ~~ y8"
#' res <- cta(m10b, data = lavaan::PoliticalDemocracy, seed = 1)
#' ## B = 200 keeps the example fast; use B = 1000 in practice
#' suppressWarnings(cta_boot(res, B = 200, seed = 2))
#' @export
cta_boot <- function(object, B = 1000, stat = c("T0", "T1"), seed = NULL, sets = NULL,
                     keep = FALSE) {
  cl <- match.call()
  info <- if (!missing(object)) attr(object, "semCTA_boot", exact = TRUE)
  if (is.null(info) || !(inherits(object, "cta") || inherits(object, "cta_nested")))
    stop("'object' must be a result of cta() or cta_nested().", call. = FALSE)
  B <- .check_count(B, "B")
  stat_given <- !missing(stat); stat <- .match_one(stat, c("T0", "T1"), "stat", stat_given)
  keep <- isTRUE(keep)
  .with_seed(seed, NULL)   # checks 'seed'
  ## seed = NULL: keep the caller's RNG state at the start, as boot::boot()
  rng_state <- NULL
  if (is.null(seed)) {
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1L)
    rng_state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  }
  why <- .boot_refusal(info)
  if (!is.null(why)) stop("No bootstrap for this result: ", why, ".", call. = FALSE)
  nested <- info$kind == "nested"
  if (!is.null(sets) && stat == "T1")
    stop("'sets' can only be used with stat = \"T0\".", call. = FALSE)
  if (B < 1000L)
    warning(sprintf("B = %d is smaller than the recommended 1000.", B), call. = FALSE)
  vars <- info$vars; tets <- info$tets; N <- info$N
  user_sets <- !is.null(sets)
  sets <- if (user_sets) .boot_user_sets(sets, info) else info$sets
  X <- as.matrix(info$raw$df[, vars, drop = FALSE])
  storage.mode(X) <- "double"
  labels <- if (nested) c("more restrictive model", "less restrictive model") else "model"
  notes <- character(0)
  ## ---------------------------------------------------------- Sigma-hat, Z
  useL <- nested && length(sets[[1L]][[2L]]) > 0L
  sig <- lapply(seq_along(info$models), function(k)
    if (k == 2L && !useL) list(unused = TRUE) else
      .boot_sigma(info$models[[k]], info$raw$df, vars, N, info$sample_from_fit, labels[k]))
  for (k in seq_along(sig)) if (is.null(sig[[k]]$error) && is.null(sig[[k]]$unused)) {
    err <- .boot_check_sigma(sig[[k]]$Sigma, info$models[[k]], tets, labels[k])
    if (!is.null(err)) sig[[k]] <- list(error = err)
  }
  if (!is.null(sig[[1L]]$error))
    stop("No bootstrap: ", sig[[1L]]$error, ".", call. = FALSE)
  if (useL && !is.null(sig[[2L]]$error)) {
    notes <- c(notes, paste0("L's own test was not bootstrapped (",
                             sub(" [(]lavaan warned: .*[)]", "", sig[[2L]]$error),
                             "); the difference uses M's implied matrix and is not affected."))
    useL <- FALSE
  }
  imp <- vapply(seq_along(sig), function(k)
    (k == 1L || useL) && isTRUE(sig[[k]]$improper), logical(1))
  if (any(imp))
    notes <- c(notes, paste0(
      "The maximum likelihood solution of the ", paste(labels[imp], collapse = " and the "),
      " is improper; another parametrisation (e.g. std.lv = TRUE) can give other bootstrap ",
      "values."))
  wrn <- unlist(lapply(seq_along(sig), function(k)
    if (length(sig[[k]]$warnings)) paste0(labels[k], ": ", sig[[k]]$warnings)))
  if (length(wrn)) {
    warning("lavaan warnings in the ML fit: ", paste(wrn, collapse = "; "), call. = FALSE)
    notes <- c(notes, paste0("lavaan warnings in the maximum likelihood fit(s): ",
                             paste(wrn, collapse = "; "), "."))
  }
  Z <- list(.boot_transform(X, sig[[1L]]$Sigma),
            if (useL) .boot_transform(X, sig[[2L]]$Sigma))
  chk <- max(abs(stats::cov(Z[[1L]]) - sig[[1L]]$Sigma))
  if (useL) chk <- max(chk, abs(stats::cov(Z[[2L]]) - sig[[2L]]$Sigma))
  ## ---------------------------------------------------------- statistics
  ## jobs: data z (1 = transformed with M, 2 = with L) and tetrad rows; L's
  ## set on Z1 gives T_D*, on Z2 L's own test
  jobs <- list()
  add <- function(z, rows, name) jobs[[length(jobs) + 1L]] <<- list(z = z, rows = rows, name = name)
  if (stat == "T0") {
    for (r in seq_along(sets)) {
      add(1L, sets[[r]][[1L]], sprintf("M%d", r))
      if (nested && length(sets[[r]][[2L]])) {
        add(1L, sets[[r]][[2L]], sprintf("LonM%d", r))
        if (useL) add(2L, sets[[r]][[2L]], sprintf("L%d", r))
      }
    }
  } else {
    m1 <- info$models[[1L]]
    add(1L, setdiff(m1$vanish, m1$zero_var), "M1")
    if (nested) {
      m2 <- info$models[[2L]]
      add(1L, setdiff(setdiff(m1$vanish, m1$zero_var), m2$vanish), "D1")
      if (useL) add(2L, setdiff(m2$vanish, m2$zero_var), "L1")
    }
  }
  jnames <- vapply(jobs, `[[`, "", "name")
  eval_all <- function(Xs) {
    smps <- list(NULL, NULL)
    out <- numeric(length(jobs))
    for (j in seq_along(jobs)) {
      z <- jobs[[j]]$z
      if (is.null(smps[[z]])) {
        smps[[z]] <- .boot_smp(Xs[[z]], vars, info$type, info$dist)
        if (is.null(smps[[z]])) return(NULL)
      }
      out[j] <- .boot_T(smps[[z]], tets[jobs[[j]]$rows, , drop = FALSE], stat)
      if (is.na(out[j])) return(NULL)
    }
    out
  }
  Tobs <- eval_all(list(X, X))
  names(Tobs) <- jnames
  run <- function() {
    Tb <- matrix(NA_real_, B, length(jobs), dimnames = list(NULL, jnames))
    skipped <- 0L; b <- 0L
    while (b < B) {
      i <- sample.int(N, N, replace = TRUE)
      v <- eval_all(lapply(Z, function(z) if (is.null(z)) NULL else z[i, , drop = FALSE]))
      if (is.null(v)) {
        skipped <- skipped + 1L
        if (skipped > B / 9)
          ## also at large N when a variable has few distinct values
          stop(sprintf(paste("More than 10%% of the resamples were degenerate (%d of %d): N is",
                             "too small or a variable has few distinct values."),
                       skipped, b + skipped), call. = FALSE)
        next
      }
      b <- b + 1L
      Tb[b, ] <- v
    }
    list(Tb = Tb, skipped = skipped)
  }
  rng_kind <- RNGkind()
  bt <- .with_seed(seed, run())
  Tb <- bt$Tb
  ## ---------------------------------------------------------- results
  row <- function(model, Tval, df, Tstar, asym = TRUE) {
    p <- .boot_p(Tval, Tstar)
    data.frame(model = model, statistic = Tval, df = df,
               p_asymptotic = if (asym && stat == "T0" && !is.na(df) && df > 0)
                 stats::pchisq(Tval, df, lower.tail = FALSE) else NA_real_,
               p_boot = p[["p_boot"]], p_boot_plus1 = p[["p_boot_plus1"]], mc_se = p[["mc_se"]],
               stringsAsFactors = FALSE)
  }
  set_rows <- function(r) {
    if (stat == "T1") {
      ## df column: the number of tetrads in T1 (no chi-square reference)
      out <- row(if (nested) "more restrictive (M)" else "model", Tobs[["M1"]],
                 length(jobs[[1L]]$rows), Tb[, "M1"])
      if (nested) {
        VL1 <- setdiff(info$models[[2L]]$vanish, info$models[[2L]]$zero_var)
        TL <- if (length(VL1)) .boot_T(.boot_smp(X, vars, info$type, info$dist),
                                       tets[VL1, , drop = FALSE], "T1") else NA_real_
        out <- rbind(out,
                     row("less restrictive (L)", TL, length(VL1),
                         if (useL) Tb[, "L1"] else numeric(0)),
                     row("difference (M - L)", Tobs[["D1"]], length(jobs[[2L]]$rows), Tb[, "D1"]))
      }
      ## T1 has no df: the column holds the number of tetrads
      names(out)[names(out) == "df"] <- "tetrads"
      return(out)
    }
    kM <- length(sets[[r]][[1L]])
    mr <- sprintf("M%d", r)
    if (!nested) return(row("model", Tobs[[mr]], kM, Tb[, mr]))
    kL <- length(sets[[r]][[2L]])
    lm <- sprintf("LonM%d", r); lr <- sprintf("L%d", r)
    TL <- if (kL) Tobs[[lm]] else NA_real_
    TLb <- if (kL && useL) Tb[, lr] else numeric(0)
    TD <- Tobs[[mr]] - (if (kL) Tobs[[lm]] else 0)
    TDb <- Tb[, mr] - (if (kL) Tb[, lm] else 0)
    rbind(row("more restrictive (M)", Tobs[[mr]], kM, Tb[, mr]),
          row("less restrictive (L)", TL, kL, TLb),
          row("difference (M - L)", TD, kM - kL, TDb))
  }
  nsets <- if (stat == "T1") 1L else length(sets)
  per <- lapply(seq_len(nsets), function(r) cbind(set = r, set_rows(r)))
  allsets <- do.call(rbind, per)
  rownames(allsets) <- NULL
  test <- per[[1L]][, -1L, drop = FALSE]
  rownames(test) <- NULL
  set_labels <- if (stat == "T0") lapply(sets, function(s) lapply(s, function(rows)
    .tet_labels(tets[rows, , drop = FALSE], vars))) else NULL
  sigma <- data.frame(model = labels[seq_along(sig)],
                      source = vapply(sig, function(s)
                        if (!is.null(s$unused)) "not fitted (df = 0)" else
                        if (is.null(s$error)) s$source else
                        paste("not available:", s$error), ""), stringsAsFactors = FALSE)
  if (stat == "T1")
    notes <- c(notes, paste0("T1 (Johnson & Bodner, 2007, eq. 2) has no chi-square reference ",
                             "distribution; only the bootstrap p-value is given."))
  if (user_sets) notes <- c(notes, "The sets tested were supplied in 'sets'.")
  res <- list(test = test, sets = if (nsets > 1L) allsets else NULL, set_labels = set_labels,
              B = B, skipped = bt$skipped, stat = stat, seed = seed, rng_kind = rng_kind,
              rng_state = rng_state,
              root = "cholesky", sigma = sigma, transform_check = chk,
              T_star = if (keep) Tb else NULL, type = info$type, dist = info$dist, N = N,
              vars = vars, nested = nested, notes = notes, call = cl,
              version = as.character(utils::packageVersion("semCTA")))
  class(res) <- "cta_boot"
  res
}

## p_boot = 0 is printed as "< 1/B"
.fmt_pboot <- function(p, B) {
  res <- max(ceiling(1000 / B) / 1000, .001)
  ifelse(!is.na(p) & p == 0, paste0("< ", sub("^0[.]", ".", sprintf("%.3f", res))), .fmt_p(p))
}

.boot_test_tab <- function(x, plus1 = FALSE) {
  ## p_boot_plus1 and mc_se are not shown; they stay in x$test
  tb <- x$test
  pb <- tb$p_boot
  stat <- if (x$stat == "T0") "chisq" else "T1"
  out <- data.frame(model = tb$model, stat = .fmt_stat(tb$statistic), stringsAsFactors = FALSE)
  names(out)[2L] <- stat
  if (!is.null(tb$df)) out$df <- tb$df else out$tetrads <- tb$tetrads
  ## T1 has no chi-square reference: no asymptotic p-value column
  if (x$stat == "T0") out$p <- ifelse(is.na(tb$p_asymptotic), "-", .fmt_p(tb$p_asymptotic))
  out$p_boot <- ifelse(is.na(pb), "-", .fmt_pboot(pb, x$B))
  if (nrow(out) == 1L) out$model <- NULL
  if (!is.null(out$model) &&
      max(nchar(.tab_lines(out, left = "model", width = Inf))) > .out_width())
    out$model <- .model_short(out$model)
  .tab_lines(out, left = "model")
}

.boot_set_range <- function(x) {
  if (is.null(x$sets)) return(NULL)
  s <- x$sets
  rows <- lapply(unique(s$model), function(m) {
    v <- s$p_boot[s$model == m]
    if (!any(!is.na(v))) return(NULL)
    data.frame(model = m, sets = sum(s$model == m),
               min = .fmt_pboot(min(v, na.rm = TRUE), x$B),
               median = .fmt_pboot(stats::median(v, na.rm = TRUE), x$B),
               max = .fmt_pboot(max(v, na.rm = TRUE), x$B), stringsAsFactors = FALSE)
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows) || !nrow(rows)) NULL else rows
}
## "more restrictive (M)" -> "M"
.model_short <- function(m) sub("^.*[(]([^()]*)[)]$", "\\1", m)
.boot_set_lines <- function(x) {
  r <- .boot_set_range(x)
  if (is.null(r)) return(character(0))
  one <- nrow(r) == 1L && length(unique(x$sets$model)) == 1L
  unlist(lapply(seq_len(nrow(r)), function(i)
    .line(sprintf("  %sp_boot over %d sets: min %s, median %s, max %s",
                  if (one) "" else paste0(.model_short(r$model[i]), ": "), r$sets[i], r$min[i], r$median[i],
                  r$max[i]))))
}

#' @export
print.cta_boot <- function(x, ...) {
  .say(paste0("Bootstrap tetrad test (Bollen & Ting, 1998; semCTA ", x$version, ")"), "",
       .setting_line(x$N, length(x$vars), x$type, x$dist),
       sprintf("  B = %d resamples%s; %s", x$B,
               if (x$skipped > 0L) sprintf(" (%d degenerate replaced)", x$skipped) else "",
               if (x$stat == "T0") "statistic T0" else "statistic T1 (all vanishing tetrads)"))
  cat("\n")
  .cat_lines(.boot_test_tab(x))
  .cat_lines(.boot_set_lines(x))
  cat("\n")
  .cat_lines(.note_flags(x$notes))
  cat(.pointer("cta_boot"), sep = "\n")
  invisible(x)
}

#' @rdname summary.cta
#' @export
summary.cta_boot <- function(object, ...) {
  x <- object
  .say(paste0("Bootstrap tetrad test: summary (semCTA ", x$version, ")"), "",
       sprintf("Test (B = %d resamples; N = %d; %s, %s)", x$B, x$N,
               if (x$type == "cov") "covariances" else "correlations", .dist_text(x$dist)))
  .cat_lines(.boot_test_tab(x))
  if (any(c(x$test$p_boot, x$sets$p_boot) == 0, na.rm = TRUE))
    .say(" p_boot < 1/B: no resample reached the observed statistic")
  r <- .boot_set_range(x)
  if (!is.null(r)) {
    .say("", "p_boot over the nonredundant sets")
    if (length(unique(x$test$model)) == 1L) r$model <- NULL
    .cat_lines(.tab_lines(r, left = "model"))
  }
  .cat_lines(.gap(.note_block(x$notes, where = "$notes", type = x$type)))
  .say("", "Settings")
  .cat_lines(.wrap(paste(x$vars, collapse = ", "),
                   first = sprintf(" variables (%d): ", length(x$vars)), exdent = 3L))
  .say(paste0(" ", if (!is.null(x$seed)) sprintf("seed %s", format(x$seed)) else "seed not set",
              if (x$skipped > 0L) sprintf("; %d degenerate resample(s) replaced", x$skipped) else ""))
  invisible(object)
}
