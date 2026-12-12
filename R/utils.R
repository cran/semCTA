#' Tolerances used by semCTA
#'
#' Returns the numerical tolerances used to decide which tetrads a model
#' implies to vanish and which of them are redundant.
#'
#' @param vanish Relative tolerance for a model-implied tetrad to count as
#'   vanishing when semCTA computes the implied matrix itself. A tetrad
#'   \eqn{r_{gh}r_{ij} - r_{gi}r_{hj}} of the correlation-scaled implied
#'   matrix vanishes if its absolute value is at most
#'   `vanish * max(|r_gh r_ij|, |r_gi r_hj|, 1e-3)`.
#' @param vanish_matrix The same tolerance for an implied matrix supplied by
#'   the user.
#' @param ambiguous For a user-supplied implied matrix: a non-vanishing
#'   tetrad whose relative size is below `ambiguous`, or within rounding
#'   error of zero, cannot be classified and semCTA stops. Supply such a
#'   matrix with 7-8 significant digits, or give the model as syntax.
#' @param gap For a user-supplied implied matrix: the smallest non-vanishing
#'   relative tetrad must be at least this factor times the largest
#'   vanishing one.
#' @param rank Pivot tolerance of the selection of nonredundant tetrads,
#'   relative to the largest variance of the tetrads.
#' @param rank_check Further pivot tolerances; the number of nonredundant
#'   tetrads must be the same under all of them. With a single parameter
#'   vector (an implied matrix, or a fitted model with nonlinear or
#'   inequality constraints) a larger rank
#'   only at tighter tolerances is taken as numerical error, and the result
#'   carries a note.
#'
#' @details The relative tolerances must lie between 0 and 1, `gap` must be
#' at least 1 and `ambiguous` at least `vanish_matrix`. Values far from the
#' defaults can change df: a warning is given when `vanish` is outside
#' 1e-14 to 1e-4, `vanish_matrix` outside 1e-14 to 1e-2, `rank` outside
#' 1e-10 to 1e-4 or `rank_check` outside 1e-11 to 1e-4.
#' @return A named list of class `"cta_tol"`.
#' @examples
#' cta_tol()
#' cta_tol(vanish_matrix = 1e-5)
#' @export
cta_tol <- function(vanish = 1e-9, vanish_matrix = 1e-6, ambiguous = 1e-2, gap = 100,
                    rank = 1e-9, rank_check = c(1e-7, 1e-11)) {
  tol <- .tol_validate(list(vanish = vanish, vanish_matrix = vanish_matrix,
                            ambiguous = ambiguous, gap = gap, rank = rank,
                            rank_check = rank_check))
  bad <- .tol_range_bad(tol)
  .tol_range_warn(bad)
  ## remember what was warned about, so that cta() etc. do not warn again
  structure(tol, class = "cta_tol", semCTA_warned = bad)
}

#' @export
print.cta_tol <- function(x, ...) {
  .say(paste0("Tolerances of semCTA (", if (.tol_is_default(x)) "the defaults" else
    "not the defaults", "; see ?cta_tol)"))
  .cat_lines(.wrap_pairs(.tol_pairs(x), first = " "))
  invisible(x)
}

.tol_validate <- function(tol) {
  rel <- function(x, one = TRUE)
    is.numeric(x) && is.null(dim(x)) && length(x) >= 1L && (!one || length(x) == 1L) &&
      !anyNA(x) && all(x > 0 & x < 1)
  ok <- c(vanish = rel(tol$vanish), vanish_matrix = rel(tol$vanish_matrix),
          ambiguous = rel(tol$ambiguous) && isTRUE(tol$ambiguous >= tol$vanish_matrix),
          gap = is.numeric(tol$gap) && length(tol$gap) == 1L && isTRUE(tol$gap >= 1) &&
            is.finite(tol$gap),
          rank = rel(tol$rank), rank_check = rel(tol$rank_check, one = FALSE))
  if (!all(ok))
    stop(sprintf("Invalid tolerance '%s'; see ?cta_tol.", names(ok)[!ok][1L]), call. = FALSE)
  tol
}

## Recommended ranges; implied tetrads are exact to about 1e-15 and pivots
## carry noise of about 1e-10 to 1e-12 on the variance scale.
.tol_ranges <- list(vanish = c(1e-14, 1e-4), vanish_matrix = c(1e-14, 1e-2),
                    rank = c(1e-10, 1e-4), rank_check = c(1e-11, 1e-4))
.fmt_tol <- function(x) vapply(x, format, "", digits = 15)
.tol_range_bad <- function(tol) {
  unlist(lapply(names(.tol_ranges), function(n) {
    v <- tol[[n]]; r <- .tol_ranges[[n]]
    if (all(v >= r[1L] & v <= r[2L])) NULL else
      sprintf("%s = %s", n, paste(.fmt_tol(v), collapse = ", "))
  }))
}
.tol_range_warn <- function(bad) {
  if (length(bad))
    warning("Tolerance outside the recommended range (", paste(bad, collapse = "; "),
            "); see ?cta_tol.", call. = FALSE)
  invisible(NULL)
}

.check_model_input <- function(x, arg) {
  ok <- .is_lavaan(x) || (is.matrix(x) && is.numeric(x)) ||
    (is.character(x) && !is.matrix(x) && length(x) && !anyNA(x) && any(nzchar(trimws(x))))
  if (!ok)
    stop(sprintf("'%s' must be lavaan syntax, a fitted lavaan object or an implied matrix.",
                 arg), call. = FALSE)
  invisible(TRUE)
}

## Appended to stops that would otherwise ask for a bug report.
.tol_hint <- function(tol, kind = c("report", "incompatible")) {
  kind <- match.arg(kind)
  if (is.null(tol) || .tol_is_default(tol)) return("")
  if (kind == "incompatible")
    return(" A loose tolerance can make compatible models look incompatible; try tol = cta_tol().")
  " Non-default tolerances may be the cause; try tol = cta_tol()."
}
.tol_is_default <- function(tol) {
  d <- cta_tol()
  is.list(tol) && setequal(names(tol), names(d)) &&
    all(vapply(names(d), function(n) {
      a <- tol[[n]]
      is.numeric(a) && length(a) == length(d[[n]]) && !anyNA(a) && all(a == d[[n]])
    }, logical(1)))
}

## Evaluate `code` with a fixed seed and restore the caller's RNG state.
.with_seed <- function(seed, code) {
  if (is.null(seed)) return(code)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != round(seed) ||
      abs(seed) > .Machine$integer.max)
    stop("'seed' must be a whole number or NULL.", call. = FALSE)
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit({
    if (had) assign(".Random.seed", old, envir = genv)
    else if (exists(".Random.seed", envir = genv, inherits = FALSE))
      rm(".Random.seed", envir = genv)
  }, add = TRUE)
  set.seed(seed)
  code
}

.is_lavaan <- function(x) inherits(x, "lavaan")

.check_count <- function(x, name, min = 1) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min || x != round(x) ||
      x > .Machine$integer.max)
    stop(sprintf("'%s' must be a whole number >= %d.", name, min), call. = FALSE)
  as.integer(x)
}

.check_tol <- function(tol, warn = FALSE) {
  nm <- names(formals(cta_tol))
  if (!is.list(tol) || is.null(names(tol)) || !setequal(names(tol), nm) ||
      length(tol) != length(nm))
    stop("'tol' must be a list returned by cta_tol().", call. = FALSE)
  out <- .tol_validate(unclass(tol)[nm])
  attr(out, "semCTA_warned") <- NULL
  if (warn) {
    bad <- .tol_range_bad(out)
    if (!identical(bad, attr(tol, "semCTA_warned", exact = TRUE))) .tol_range_warn(bad)
  }
  out
}

## The 'tol' argument of the user functions: checked once per call and
## returned as the plain list stored in settings$tol.
.tol_arg <- function(tol) {
  .check_tol(tol, warn = TRUE)
  if (inherits(tol, "cta_tol")) {
    tol <- unclass(tol)
    attr(tol, "semCTA_warned") <- NULL
  }
  tol
}

## A factor is refused: it would be matched by its integer codes.
.check_vars <- function(vars) {
  if (is.null(vars)) return(NULL)
  if (!is.character(vars) || anyNA(vars) || !all(nzchar(vars)) || anyDuplicated(vars) ||
      length(vars) < 4L)
    stop("'vars' must be at least four distinct variable names.", call. = FALSE)
  vars
}

## match.arg() for a single value, naming the argument in the error.
.match_one <- function(x, choices, name, given) {
  if (!given) return(choices[1L])
  hit <- if (is.character(x) && length(x) == 1L && !is.na(x)) pmatch(x, choices, nomatch = 0L)
    else 0L
  if (!hit)
    stop(sprintf("'%s' must be one of %s.", name, paste0("\"", choices, "\"", collapse = ", ")),
         call. = FALSE)
  choices[hit]
}

## Symmetric numeric matrix with dimnames (one set of names is enough).
.check_sym <- function(M, what, label = sprintf("'%s'", what)) {
  sq <- is.matrix(M) && is.numeric(M) && nrow(M) == ncol(M)
  if (sq) {
    if (is.null(rownames(M))) rownames(M) <- colnames(M)
    if (is.null(colnames(M))) colnames(M) <- rownames(M)
  }
  if (!sq || is.null(colnames(M)) || !identical(rownames(M), colnames(M)) ||
      !all(is.finite(M)) || max(abs(M - t(M))) > 1e-8 * max(1, max(abs(M))))
    stop(sprintf("%s must be a symmetric numeric matrix with variable names.", label),
         call. = FALSE)
  (M + t(M)) / 2
}

## Arguments in `...` are passed to lavaan::lavaanify() for syntax input.
## Data options would be pooled or ignored, so they are refused.
.lavaan_data_opts <- c("group", "group_label", "cluster", "level", "sampling_weights",
                       "sampling_weights_normalization", "missing")

## lavaan accepts option names with dots or underscores
.norm_opt <- function(x) gsub(".", "_", x, fixed = TRUE)

.stop_data_opts <- function(bad) {
  stop("Groups, clusters, sampling weights and 'missing' are not supported: ",
       paste(bad, collapse = ", "), call. = FALSE)
}

.check_dots <- function(dots, syntax) {
  if (!length(dots)) return(invisible(TRUE))
  nm <- names(dots)
  if (is.null(nm) || any(!nzchar(nm)))
    stop("Arguments in '...' must be named.", call. = FALSE)
  bad <- nm[.norm_opt(nm) %in% .lavaan_data_opts]
  if (length(bad)) .stop_data_opts(bad)
  if (!syntax)
    warning("Ignored argument(s): ", paste(nm, collapse = ", "), call. = FALSE)
  fx <- which(.norm_opt(nm) == "fixed_x")
  if (syntax && length(fx) && !all(vapply(dots[fx], isFALSE, logical(1))))
    message("'fixed.x' is ignored: model syntax is read with fixed.x = FALSE.")
  invisible(TRUE)
}

## lavaan option by exact name ($ would match partially)
.lav_opt <- function(fit, name) {
  opt <- lavaan::lavInspect(fit, "options")
  opt[[name, exact = TRUE]]
}
