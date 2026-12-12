## Power ------------------------------------------------------------------------

#' Power of the confirmatory tetrad test
#'
#' Computes the asymptotic power of the test of a hypothesized model against
#' an alternative covariance matrix (Bollen & Ting, 1993, pp. 163-164). The
#' nonredundant tetrads of the model are evaluated in the alternative matrix
#' \eqn{\Sigma_a}, the noncentrality parameter is
#' \eqn{\lambda = N \tau_a' \Sigma_{tt}^{-1} \tau_a} with \eqn{\Sigma_{tt}}
#' evaluated at \eqn{\Sigma_a}, and power is
#' \eqn{1 - F_{\chi^2(df, \lambda)}(\chi^2_{1-\alpha, df})}.
#'
#' The noncentrality depends on which nonredundant set is used; `reps > 1`
#' shows the range over random sets. Only normal theory is available. In
#' finite samples the test can be less powerful than computed, above all for
#' `type = "cov"` at N < 1000 (see
#' `system.file("extdata", "mc_power.csv", package = "semCTA")`).
#'
#' @param model The hypothesized model: lavaan syntax, a fitted lavaan
#'   object, or its implied covariance matrix.
#' @param Sigma_a The covariance matrix under the alternative, with dimnames,
#'   or a fitted lavaan object whose implied matrix is used.
#' @param N Sample size(s).
#' @param alpha Significance level.
#' @inheritParams cta
#' @references
#' Bauldry, S., & Bollen, K. A. (2016). tetrad: A set of Stata commands for
#' confirmatory tetrad analysis. *Structural Equation Modeling: A
#' Multidisciplinary Journal, 23*(6), 921-930.
#' \doi{10.1080/10705511.2016.1202771}
#'
#' Bollen, K. A., & Ting, K.-f. (1993). Confirmatory tetrad analysis.
#' *Sociological Methodology, 23*, 147-175. \doi{10.2307/271009}
#' @return An object of class `"cta_power"` with `power` (N, ncp, df,
#'   critical value, power), `ncp_per_obs`, `alpha`, `tetrads`, `reps`,
#'   `settings` and `call`.
#' @examples
#' ## Bauldry & Bollen (2016), Example 5
#' v <- paste0("x", 1:6)
#' h <- matrix(.098, 6, 6, dimnames = list(v, v))
#' h[1:3, 1:3] <- h[4:6, 4:6] <- .49; diag(h) <- 1
#' a <- h; a[4, 1:3] <- a[1:3, 4] <- .448; a[4, 5:6] <- a[5:6, 4] <- .56
#' cta_power(h, a, N = c(100, 150, 200), type = "cor", seed = 1)
#' ## Bauldry & Bollen report ncp 14.3187 from one set; reps shows the range
#' range(cta_power(h, a, N = 100, type = "cor", reps = 20, seed = 1)$reps$ncp)
#' @export
cta_power <- function(model, Sigma_a, N, alpha = 0.05, type = c("cov", "cor"),
                      reps = 1, tol = cta_tol(), seed = NULL, vars = NULL, draws = 5, ...) {
  cl <- match.call()
  type <- .match_one(type, c("cov", "cor"), "type", !missing(type))
  reps <- .check_count(reps, "reps")
  .check_dots(list(...), is.character(model))
  if (!is.numeric(N) || !length(N) || !all(is.finite(N)) || any(N < 2) || any(N != round(N)))
    stop("'N' must be whole numbers >= 2.", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || alpha <= 0 || alpha >= 1)
    stop("'alpha' must be between 0 and 1.", call. = FALSE)
  if (.is_lavaan(Sigma_a)) {
    if (lavaan::lavInspect(Sigma_a, "ngroups") > 1L)
      stop("'Sigma_a' must not be a multiple-group fit.", call. = FALSE)
    Sa <- .implied_cov(Sigma_a, lavaan::lavNames(Sigma_a, "ov"))
  } else {
    Sa <- .check_sym(as.matrix(Sigma_a), "Sigma_a")
  }
  tol <- .tol_arg(tol)   # warns once if a tolerance is out of range
  .with_seed(seed, {
    struct <- .cta_structure(model, vars = vars, draws = draws, tol = tol, ..., arg = "model")
    vars <- struct$vars
    .need_vars(vars, colnames(Sa), "'Sigma_a'")
    .check_pd(Sa[vars, vars, drop = FALSE], "'Sigma_a'")
    smp <- .finish_sample(Sa[vars, vars, drop = FALSE], 1, NULL, vars, type, "normal", character(0))
    V <- which(struct$vanish)
    if (!length(V)) stop("The model implies no vanishing tetrads.", call. = FALSE)
    run <- function(ss) {
      s1 <- ss[[1L]]
      ck <- .select_checked(s1, V, tol)
      sel <- ck$sel
      if (!length(sel)) .stop_zero_variance(length(V))
      st <- .tstat(smp, s1$tets[sel, , drop = FALSE])
      rep_ncp <- st$chisq   # N = 1
      if (reps > 1L) for (r in 2:reps) {
        perm <- V[sample.int(length(V))]
        s <- .select_nonredundant(s1$R[[1L]], s1$tets, perm, tol$rank)
        if (length(s) != length(sel))
          .stop_unstable("A random ordering gave another number of nonredundant tetrads.",
                         class = if (is.null(s1$spec)) "semCTA_precision")
        rep_ncp <- c(rep_ncp, .tstat(smp, s1$tets[s, , drop = FALSE])$chisq)
      }
      list(sel = sel, st = st, rep_ncp = rep_ncp, ranks = ck$ranks)
    }
    rr <- .retry_unstable(list(struct), run)
    struct <- rr$structs[[1L]]
    sel <- rr$value$sel; st <- rr$value$st; rep_ncp <- rr$value$rep_ncp
    ncp1 <- st$chisq
  })
  df <- st$df
  crit <- stats::qchisq(1 - alpha, df)
  pw <- data.frame(N = N, ncp = N * ncp1, df = df, crit = crit,
                   power = stats::pchisq(crit, df, ncp = N * ncp1, lower.tail = FALSE))
  res <- list(power = pw, ncp_per_obs = ncp1, alpha = alpha,
              tetrads = data.frame(tetrad = .tet_labels(struct$tets[sel, , drop = FALSE], vars),
                                   value_alt = st$values, stringsAsFactors = FALSE),
              reps = data.frame(rep = seq_along(rep_ncp), ncp = N[1L] * rep_ncp,
                                power = stats::pchisq(crit, df, ncp = N[1L] * rep_ncp, lower.tail = FALSE)),
              settings = list(type = type, dist = "normal", vars = vars, model_input = struct$kind,
                              draws = struct$draws, tol = tol, seed = seed, reps = reps,
                              notes = c(struct$notes, .retry_note(rr$retries),
                                        .rank_precision_note(rr$value$ranks),
                                        .power_note(type, N, df)),
                              version = as.character(utils::packageVersion("semCTA"))),
              call = cl)
  class(res) <- "cta_power"
  res
}
