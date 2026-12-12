## Model-implied vanishing tetrads (no data) -------------------------------------

#' Model-implied vanishing tetrads
#'
#' Lists the tetrads that a model implies to vanish and a nonredundant
#' subset of them, without data. The model need not be identified. The
#' vanishing tetrads are found as in [cta()].
#'
#' @param x lavaan model syntax, a fitted lavaan object, or a model-implied
#'   covariance matrix with dimnames.
#' @inheritParams cta
#' @return An object of class `"cta_implied"` with `vanishing` (the
#'   vanishing tetrads and whether each is in the nonredundant set),
#'   `n_tetrads`, `n_vanishing`, `df`, `vars`, `diagnostics` and `settings`.
#' @references
#' Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
#' *Psychological Methods, 5*(1), 3-22. \doi{10.1037/1082-989X.5.1.3}
#' @examples
#' ## Bollen & Ting (2000), Fig. 2a: one causal and three effect indicators
#' implied_tetrads("xi =~ x2 + x3 + x4\n xi ~ x1", seed = 1)
#' @export
implied_tetrads <- function(x, vars = NULL, draws = 5, tol = cta_tol(), seed = NULL, ...) {
  .check_dots(list(...), is.character(x))
  tol <- .tol_arg(tol)   # warns once if a tolerance is out of range
  .with_seed(seed, {
    struct <- .cta_structure(x, vars = vars, draws = draws, tol = tol, ..., arg = "x")
    V <- which(struct$vanish)
    redraws <- 0L
    if (length(V)) {
      ## repeat with fresh draws if the rank check fails
      rr <- .retry_unstable(list(struct), function(ss) .select_checked(ss[[1L]], V, tol))
      sel <- rr$value$sel; ranks <- rr$value$ranks; redraws <- rr$retries
    } else {
      sel <- integer(0); ranks <- c(main = 0L)
    }
  })
  tets <- struct$tets
  van <- data.frame(tetrad = .tet_labels(tets[V, , drop = FALSE], struct$vars),
                    index = apply(tets[V, , drop = FALSE], 1L, paste, collapse = "-"),
                    nonredundant = V %in% sel, stringsAsFactors = FALSE)
  if (!length(V)) van$index <- character(0)
  res <- list(vanishing = van, n_tetrads = nrow(tets), n_vanishing = length(V),
              df = length(sel), vars = struct$vars,
              diagnostics = list(ranks = ranks,
                                 coincidences = .tet_labels(tets[struct$coincidence, , drop = FALSE], struct$vars),
                                 vanish_at_estimates_only = .tet_labels(tets[struct$theta_only, , drop = FALSE], struct$vars),
                                 zero_variance = .tet_labels(tets[struct$zero_var, , drop = FALSE], struct$vars),
                                 implied_matrix = struct$matrix_check, redraws = redraws),
              settings = list(model_input = struct$kind, draws = struct$draws, tol = tol,
                              seed = seed, notes = c(struct$notes, .retry_note(redraws),
                                                     .rank_precision_note(ranks)),
                              version = as.character(utils::packageVersion("semCTA"))))
  class(res) <- "cta_implied"
  res
}
