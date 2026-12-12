## Test statistic and the main user functions -----------------------------------

## T = N t' Sigma_tt^{-1} t (Bollen & Ting 2000, eq. 12) for a set of tetrads.
## The positive-definiteness check and the solve use D^-1/2 Sigma_tt D^-1/2
## and t / sqrt(diag(Sigma_tt)), D = diag(Sigma_tt). T is invariant to this
## rescaling, and the check then does not depend on the units of the
## variables (a tetrad scales with the product of four standard deviations).
.tstat <- function(smp, tets) {
  k <- nrow(tets)
  tv <- .tet_values(smp$M, tets)
  V <- .sigma_tt(smp$M, tets, smp$G)
  V <- (V + t(V)) / 2
  dv <- diag(V)
  ok <- all(is.finite(dv)) && all(dv > 0)
  if (ok) {
    sd <- sqrt(dv)
    Vs <- V / tcrossprod(sd)
    ev <- eigen(Vs, symmetric = TRUE, only.values = TRUE)$values
    ok <- isTRUE(min(ev) > 1e-12 * max(ev))
  }
  if (!ok) stop("The covariance matrix of the tetrads is not positive definite.", call. = FALSE)
  ch <- chol(Vs)
  z <- backsolve(ch, tv / sd, transpose = TRUE)
  Tv <- smp$N * sum(z^2)
  se <- sd / sqrt(smp$N)
  list(chisq = Tv, df = k, pvalue = stats::pchisq(Tv, k, lower.tail = FALSE),
       values = tv, se = se, z = tv / se)
}

## Table of all tetrads with sample values, z statistics and flags.
.tetrad_table <- function(struct, smp, sel) {
  tets <- struct$tets; vars <- struct$vars
  val <- .tet_values(smp$M, tets)
  dg <- .sigma_tt_diag(smp$M, tets, smp$G)
  se <- sqrt(pmax(dg, 0) / smp$N)
  z <- ifelse(se > 0, val / se, NA_real_)
  ## trivial / trivial_all: Bollen & Ting (2000, p. 7); see .trivial_flags()
  tf <- .trivial_flags(smp, tets)
  trivial <- tf$trivial; trivial_all <- tf$trivial_all
  implied <- rep(NA_real_, nrow(tets))
  Mh <- if (smp$type == "cov") struct$S_hat else struct$R_hat
  if (!is.null(Mh)) implied <- .tet_values(Mh, tets)
  data.frame(tetrad = .tet_labels(tets, vars),
             g = vars[tets[, 1L]], h = vars[tets[, 2L]], i = vars[tets[, 3L]], j = vars[tets[, 4L]],
             value = val, se = se, z = z,
             p = 2 * stats::pnorm(-abs(z)),
             implied = implied,
             vanishing = struct$vanish,
             nonredundant = seq_len(nrow(tets)) %in% sel,
             trivial = trivial, trivial_all = trivial_all,
             stringsAsFactors = FALSE)
}

## Core: given a structure and sample information, select tetrads and test.
.cta_core <- function(struct, smp, reps, tol) {
  V <- which(struct$vanish)
  tets <- struct$tets
  out <- list(n_vanishing = length(V), N = smp$N)
  if (!length(V)) {
    out$chisq <- NA_real_; out$df <- 0L; out$pvalue <- NA_real_
    out$selected <- integer(0); out$ranks <- c(main = 0L)
    out$tetrads <- .set_frame(struct, smp, integer(0), NULL)
    out$reps <- data.frame(rep = integer(0), chisq = numeric(0), df = integer(0), pvalue = numeric(0))
    out$rep_sets <- list(); out$rep_idx <- list()
    out$table <- .tetrad_table(struct, smp, integer(0))
    return(out)
  }
  chk <- .select_checked(struct, V, tol)
  sel <- chk$sel
  if (!length(sel)) .stop_zero_variance(length(V))
  st <- .tstat(smp, tets[sel, , drop = FALSE])
  out$chisq <- st$chisq; out$df <- st$df; out$pvalue <- st$pvalue
  out$selected <- sel; out$ranks <- chk$ranks
  out$tetrads <- .set_frame(struct, smp, sel, st)
  rep_T <- st$chisq; rep_sets <- list(.tet_labels(tets[sel, , drop = FALSE], struct$vars))
  rep_idx <- list(sel)   # row indices of each set, for cta_boot()
  if (reps > 1L) {
    for (r in 2:reps) {
      perm <- V[sample.int(length(V))]
      s <- .select_nonredundant(struct$R[[1L]], tets, perm, tol$rank)
      if (length(s) != length(sel))
        .stop_unstable("A random ordering gave another number of nonredundant tetrads.",
                       class = if (is.null(struct$spec)) "semCTA_precision")
      rep_T <- c(rep_T, .tstat(smp, tets[s, , drop = FALSE])$chisq)
      rep_sets[[r]] <- .tet_labels(tets[s, , drop = FALSE], struct$vars)
      rep_idx[[r]] <- s
    }
  }
  out$reps <- data.frame(rep = seq_along(rep_T), chisq = rep_T, df = st$df,
                         pvalue = stats::pchisq(rep_T, st$df, lower.tail = FALSE))
  out$rep_sets <- rep_sets
  out$rep_idx <- rep_idx
  out$table <- .tetrad_table(struct, smp, sel)
  out
}

.set_frame <- function(struct, smp, sel, st) {
  if (!length(sel))
    return(data.frame(tetrad = character(0), value = numeric(0), se = numeric(0),
                      z = numeric(0), stringsAsFactors = FALSE))
  data.frame(tetrad = .tet_labels(struct$tets[sel, , drop = FALSE], struct$vars),
             value = st$values, se = st$se, z = st$z, stringsAsFactors = FALSE)
}

.settings <- function(struct, smp, tol, draws, seed, reps) {
  list(type = smp$type, dist = smp$dist, N = smp$N, vars = struct$vars,
       model_input = struct$kind, draws = struct$draws, tol = tol, seed = seed,
       reps = reps, notes = c(struct$notes, smp$notes),
       version = as.character(utils::packageVersion("semCTA")))
}

.type_message <- function(type_given, smp) {
  if (!type_given && smp$type == "cov" && max(abs(diag(smp$M) - 1)) < 1e-8)
    message("The sample matrix has a unit diagonal; type = \"cor\" gives the correlation version.")
  invisible(NULL)
}

#' Confirmatory tetrad analysis of a single model
#'
#' Tests the vanishing tetrads implied by a structural equation model with
#' the simultaneous chi-square test of Bollen (1990) and Bollen and Ting
#' (1993).
#'
#' The model structure is evaluated at `draws` random parameter vectors, and
#' a tetrad of the implied correlation matrix counts as vanishing if it
#' vanishes at all of them, so the model need not be identified or fitted.
#' An implied covariance matrix, or a fitted model with nonlinear or
#' inequality constraints, gives a single parameter vector, and `draws` is
#' not used. A nonredundant subset of the vanishing tetrads is chosen in the
#' order of `vars` (and in random orders for `reps > 1`), and
#' \eqn{T = N t' \Sigma_{tt}^{-1} t} with
#' \eqn{\Sigma_{tt} = J' \Sigma_{ss} J} is referred to a chi-square
#' distribution whose df is the number of nonredundant tetrads (Bollen &
#' Ting, 1993, eqs. 19-20). If the selection is not stable across tolerances
#' and draws, it is repeated with fresh draws, at most three times; with a
#' single parameter vector no fresh draws are possible (see [cta_tol()]).
#' T can depend on which nonredundant set is tested; `reps > 1` shows the
#' range.
#'
#' Causal indicators are written as a regression of the latent variable on
#' them, e.g. `f =~ y1 + y2` with `f ~ x1 + x2`. lavaan's `<~` is refused:
#' it fixes the disturbance of the composite to zero.
#'
#' \eqn{\Sigma_{ss}} is the asymptotic covariance matrix of the sample
#' covariances (`type = "cov"`) or correlations (`type = "cor"`), under
#' normal theory or distribution-free (`dist = "adf"`), following Bollen and
#' Ting (1993, eqs. 15-17, 22-23). In the normal-theory covariance version
#' the term is \eqn{\sigma_{eg}\sigma_{fh} + \sigma_{eh}\sigma_{fg}}; Bollen
#' and Ting (1998, 2000) print a minus sign. For `dist = "adf"` the moments
#' have divisor N, as in lavaan's `gamma`. Ordinal variables are analysed
#' through polychoric correlations and lavaan's asymptotic covariance matrix
#' (Hipp & Bollen, 2003).
#'
#' With an implied covariance matrix the vanishing tetrads are read from that
#' one matrix (Bauldry & Bollen, 2016), so a tetrad that vanishes only for
#' these parameter values, e.g. with equal loadings, counts as implied.
#' Matrices with too few digits to classify the tetrads are refused (see
#' [cta_tol()]).
#'
#' The test assumes independent observations. Fitted models with multiple
#' groups, sampling weights or clusters, and fits that keep incomplete cases
#' (e.g. `missing = "ml"`), are refused; a fit with lavaan's listwise
#' deletion is used with its complete cases. With `data`, incomplete cases
#' are deleted listwise.
#'
#' In the package's Monte Carlo study (2000 replications per condition), with
#' normal data the normal-theory covariance version rejected true models too
#' rarely in most conditions, above all at small N and large df, and the
#' correlation version mostly at close to the nominal rate. With non-normal
#' data the normal-theory tests mostly rejected too often (the covariance
#' version too rarely at N = 200 with df 9 or 20 and at N = 500 with df 20).
#' The covariance ADF version mostly rejected too rarely, the correlation ADF
#' version too often, and the polychoric test too often in about half of the
#' conditions. The rates are in
#' `system.file("extdata", "mc_size.csv", package = "semCTA")`, described in
#' `system.file("extdata", "README.md", package = "semCTA")`; for raw
#' continuous data [cta_boot()] gives a bootstrap p-value.
#'
#' A tetrad is flagged `trivial` when both of its products contain a
#' covariance that is not significantly different from zero (Bollen & Ting,
#' 2000, p. 7). semCTA warns about such tetrads, since a non-significant test
#' says little about them.
#'
#' @param fit_or_model A fitted lavaan object, lavaan model syntax, or a
#'   model-implied covariance matrix with dimnames. Syntax is read with the
#'   defaults of [lavaan::sem()] except `fixed.x = FALSE`; its
#'   `auto.cov.y = TRUE` frees residual covariances of dependent variables
#'   (fix one with `y1 ~~ 0*y2`).
#' @param data A data frame of raw data.
#' @param sample.cov A sample covariance or correlation matrix with dimnames.
#' @param sample.nobs Sample size for `sample.cov`.
#' @param type `"cov"` for tetrads of covariances, `"cor"` for tetrads of
#'   correlations.
#' @param dist `"normal"` or `"adf"` (distribution-free; needs raw data).
#' @param ordered Names of ordinal variables in `data`, or `TRUE` for all.
#'   Either all or none of the analysed variables must be ordinal; ordinal
#'   data are analysed through polychoric correlations (`type = "cor"`), and
#'   `type = "cov"` and `dist` cannot be given.
#' @param reps Number of nonredundant sets to test.
#' @param tol Tolerances, see [cta_tol()].
#' @param seed Optional random seed; the caller's random state is restored.
#' @param vars Observed variables to analyse, in the order used to enumerate
#'   the tetrads. Defaults to the observed variables of the model in
#'   lavaan's order, which for a MIMIC model lists the indicators first; for
#'   an implied covariance matrix, its column order.
#' @param draws Number of random parameter vectors (at least 3).
#' @param gamma Optional asymptotic covariance matrix of the sample moments
#'   with names `"a~~b"`, scaled like lavaan's `gamma` (N times the
#'   asymptotic covariance). Used with `sample.cov` and `sample.nobs`;
#'   `sample.cov` must be the matrix at which `gamma` was computed. With
#'   `type = "cor"`, a `gamma` of covariances is converted by the delta
#'   method. A `gamma` with threshold rows (`"y1|t1"`) belongs to polychoric
#'   correlations.
#' @param ... Arguments passed to [lavaan::lavaanify()] for syntax input,
#'   e.g. `std.lv = TRUE`.
#'
#' @return An object of class `"cta"` with `chisq`, `df`, `pvalue`,
#'   `n_vanishing`, `N`, `tetrads` (the tested set), `table` (all tetrads with
#'   sample values, z statistics and flags), `reps`, `rep_sets`,
#'   `diagnostics`, `settings` and `call`. The attribute `"semCTA_boot"`
#'   keeps the data and model needed by [cta_boot()].
#'
#' @references
#' Bauldry, S., & Bollen, K. A. (2016). tetrad: A set of Stata commands for
#' confirmatory tetrad analysis. *Structural Equation Modeling: A
#' Multidisciplinary Journal, 23*(6), 921-930.
#' \doi{10.1080/10705511.2016.1202771}
#'
#' Bollen, K. A. (1990). Outlier screening and a distribution-free test for
#' vanishing tetrads. *Sociological Methods & Research, 19*(1), 80-92.
#' \doi{10.1177/0049124190019001003}
#'
#' Bollen, K. A., & Ting, K.-f. (1993). Confirmatory tetrad analysis.
#' *Sociological Methodology, 23*, 147-175. \doi{10.2307/271009}
#'
#' Bollen, K. A., & Ting, K.-f. (1998). Bootstrapping a test statistic for
#' vanishing tetrads. *Sociological Methods & Research, 27*(1), 77-102.
#' \doi{10.1177/0049124198027001002}
#'
#' Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
#' *Psychological Methods, 5*(1), 3-22. \doi{10.1037/1082-989X.5.1.3}
#'
#' Hipp, J. R., & Bollen, K. A. (2003). Model fit in structural equation
#' models with censored, ordinal, and dichotomous variables: Testing
#' vanishing tetrads. *Sociological Methodology, 33*(1), 267-305.
#' \doi{10.1111/j.0081-1750.2003.00133.x}
#'
#' McArdle, J. J., & Epstein, D. (1987). Latent growth curves within
#' developmental structural equation models. *Child Development, 58*(1),
#' 110-133. \doi{10.2307/1130295}
#'
#' @seealso [cta_nested()], [cta_boot()], [cta_power()], [implied_tetrads()]
#' @examples
#' ## McArdle & Epstein (1987) data as used by Bollen & Ting (1993), N = 204
#' S <- matrix(c(40.628, 37.741, 40.051, 50.643,
#'               37.741, 53.568, 48.500, 63.169,
#'               40.051, 48.500, 60.778, 70.200,
#'               50.643, 63.169, 70.200, 107.869), 4, 4,
#'             dimnames = list(paste0("y", 1:4), paste0("y", 1:4)))
#' cta("f =~ y1 + y2 + y3 + y4", sample.cov = S, sample.nobs = 204, seed = 1)
#' @export
cta <- function(fit_or_model, data = NULL, sample.cov = NULL, sample.nobs = NULL,
                type = c("cov", "cor"), dist = c("normal", "adf"), ordered = NULL,
                reps = 1, tol = cta_tol(), seed = NULL, vars = NULL, draws = 5,
                gamma = NULL, ...) {
  cl <- match.call()
  type_given <- !missing(type); type <- .match_one(type, c("cov", "cor"), "type", type_given)
  dist_given <- !missing(dist); dist <- .match_one(dist, c("normal", "adf"), "dist", dist_given)
  reps <- .check_count(reps, "reps")
  .check_dots(list(...), is.character(fit_or_model))
  tol <- .tol_arg(tol)   # warns once if a tolerance is out of range
  .with_seed(seed, {
    struct <- .cta_structure(fit_or_model, vars = vars, draws = draws, tol = tol, ...,
                             arg = "fit_or_model")
    struct$S_hat <- .implied_cov(fit_or_model, struct$vars)
    fit <- if (.is_lavaan(fit_or_model) && is.null(data) && is.null(sample.cov) && is.null(gamma))
      fit_or_model else NULL
    model_fits <- if (.is_lavaan(fit_or_model) && is.null(fit)) list(fit_or_model) else list()
    smp <- .cta_sample(fit, data, sample.cov, sample.nobs, struct$vars, type, dist,
                       dist_given, ordered, gamma, model_fits, type_given = type_given)
    .type_message(type_given, smp)
    rr <- .retry_unstable(list(struct), function(ss) .cta_core(ss[[1L]], smp, reps, tol))
    core <- rr$value; struct <- rr$structs[[1L]]
  })
  .warn_trivial(core, struct$zero_var)
  res <- c(core[c("chisq", "df", "pvalue", "n_vanishing", "N", "tetrads", "table",
                  "reps", "rep_sets")],
           list(diagnostics = list(ranks = core$ranks,
                                   coincidences = .tet_labels(struct$tets[struct$coincidence, , drop = FALSE], struct$vars),
                                   vanish_at_estimates_only = .tet_labels(struct$tets[struct$theta_only, , drop = FALSE], struct$vars),
                                   zero_variance = .tet_labels(struct$tets[struct$zero_var, , drop = FALSE], struct$vars),
                                   implied_matrix = struct$matrix_check,
                                   redraws = rr$retries),
                settings = .settings(struct, smp, tol, draws, seed, reps),
                call = cl))
  ## hint that T may depend on the set: only when a single set is reported
  hint <- if (reps == 1L && !is.na(res$df) &&
              .set_dependent(struct$tets, setdiff(which(struct$vanish), struct$zero_var), res$df))
    .set_hint(res$n_vanishing, res$df) else character(0)
  res$settings$notes <- c(res$settings$notes, .retry_note(rr$retries),
                          .rank_precision_note(core$ranks), hint,
                          .size_note(res$df, res$N, .size_dist(smp), smp$type))
  class(res) <- "cta"
  ## what cta_boot() needs (not printed)
  attr(res, "semCTA_boot") <- .boot_info("cta", list(fit_or_model), list(struct), smp,
                                         sets = lapply(core$rep_idx, function(s) list(s)),
                                         T = list(core$reps$chisq),
                                         sample_from_fit = !is.null(fit))
  res
}

## Warning for trivially vanishing tetrads, based on all model-implied
## vanishing tetrads; the tested ones are marked. `zero_var`: table rows of
## the zero-variance vanishing tetrads, labelled as not testable.
.warn_trivial <- function(core, zero_var = integer(0)) {
  tb <- core$table
  if (is.null(tb) || !any(tb$vanishing)) return(invisible(NULL))
  v <- tb$vanishing
  zv <- seq_len(nrow(tb)) %in% zero_var
  .warn_trivial_parts(list(.trivial_part(tb$tetrad[v], tb$trivial[v], tb$trivial_all[v],
                                         tb$nonredundant[v], "implied",
                                         zerovar = zv[v])))
}

## Model-implied covariance matrix at the estimates (lavaan) or as supplied
## (matrix input), indexed by name.
.implied_cov <- function(x, vars) {
  if (is.matrix(x) && is.numeric(x)) return(x[vars, vars, drop = FALSE])
  if (.is_lavaan(x)) {
    imp <- lavaan::lavInspect(x, "implied")
    if (is.list(imp) && is.null(imp$cov) && length(imp) == 1L) imp <- imp[[1L]]
    return(unclass(imp$cov)[vars, vars, drop = FALSE])
  }
  NULL
}

#' Test a user-specified set of tetrads
#'
#' Computes \eqn{T = N t' \Sigma_{tt}^{-1} t} for tetrads chosen by the
#' user. The tetrads should be nonredundant; [cta()] derives them from a
#' model instead.
#'
#' @param tetrads Tetrad labels such as `"t(y1,y2,y3,y4)"`, meaning
#'   \eqn{\sigma_{12}\sigma_{34} - \sigma_{13}\sigma_{24}}, or a 4-column
#'   matrix of variable names or positions in `vars`.
#' @param fit Optional fitted lavaan object supplying the sample.
#' @param vars Optional variables to take from the sample. By default, for
#'   labels or a matrix of names, the variables named in `tetrads`, in the
#'   order of the sample; for a matrix of positions, all variables of the
#'   sample (the positions refer to them).
#' @inheritParams cta
#' @return An object of class `"cta"`.
#' @references
#' Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
#' *Psychological Methods, 5*(1), 3-22. \doi{10.1037/1082-989X.5.1.3}
#' @examples
#' ## Bollen & Ting (2000) simulation example (N = 1000), Table 2
#' v <- paste0("y", 1:5)
#' S <- matrix(0, 5, 5, dimnames = list(v, v))
#' S[upper.tri(S, diag = TRUE)] <- c(2.034, 0.113, 1.281, 0.510, 0.093, 1.572,
#'   0.105, 0.857, 0.447, 1.708, 0.998, 0.228, 0.170, 0.345, 1.651)
#' S[lower.tri(S)] <- t(S)[lower.tri(S)]
#' tetrad_test(c("t(y1,y2,y3,y4)", "t(y1,y2,y4,y3)", "t(y1,y2,y3,y5)",
#'               "t(y1,y3,y5,y2)", "t(y1,y3,y4,y5)"),
#'             sample.cov = S, sample.nobs = 1000)
#' @export
tetrad_test <- function(tetrads, data = NULL, sample.cov = NULL, sample.nobs = NULL,
                        type = c("cov", "cor"), dist = c("normal", "adf"), ordered = NULL,
                        gamma = NULL, fit = NULL, vars = NULL) {
  cl <- match.call()
  type_given <- !missing(type); type <- .match_one(type, c("cov", "cor"), "type", type_given)
  dist_given <- !missing(dist); dist <- .match_one(dist, c("normal", "adf"), "dist", dist_given)
  if (!is.null(fit) && !.is_lavaan(fit))
    stop("'fit' must be a fitted lavaan object.", call. = FALSE)
  vars <- .check_vars(vars)
  vars_given <- !is.null(vars)
  have <- if (!is.null(fit)) lavaan::lavNames(fit, "ov") else if (!is.null(data))
    names(as.data.frame(data)) else if (!is.null(sample.cov))
      if (is.null(colnames(sample.cov))) rownames(sample.cov) else colnames(sample.cov)
  if (is.null(have))
    stop("No sample information: give 'data', 'sample.cov' with dimnames, or 'fit'.",
         call. = FALSE)
  ## by default the variables named in the tetrads, in the order of the sample
  if (is.null(vars)) {
    if (is.character(tetrads)) {
      nm <- if (is.matrix(tetrads)) as.vector(tetrads[!is.na(tetrads)]) else
        as.vector(.split_tet_labels(tetrads))
      .need_vars(nm, have, "the sample information")
      vars <- have[have %in% nm]
    } else {
      vars <- have
    }
  }
  idx <- .parse_tetrads(tetrads, vars, where = if (vars_given) "'vars'" else
    "the sample information")
  smp <- .cta_sample(fit, data, sample.cov, sample.nobs, vars, type, dist, dist_given,
                     ordered, gamma, type_given = type_given)
  .type_message(type_given, smp)
  st <- .tstat(smp, idx)
  struct <- list(kind = "tetrads", vars = vars, tets = idx, notes = character(0), draws = 0L)
  tf <- .trivial_flags(smp, idx)
  tab <- data.frame(tetrad = .tet_labels(idx, vars), value = st$values, se = st$se, z = st$z,
                    p = 2 * stats::pnorm(-abs(st$z)), trivial = tf$trivial,
                    trivial_all = tf$trivial_all, stringsAsFactors = FALSE)
  .warn_trivial_parts(list(.trivial_part(tab$tetrad, tab$trivial, tab$trivial_all,
                                         rep(TRUE, nrow(tab)), "supplied")), model = FALSE)
  res <- list(chisq = st$chisq, df = st$df, pvalue = st$pvalue, n_vanishing = NA_integer_,
              N = smp$N, tetrads = tab[, c("tetrad", "value", "se", "z")], table = tab,
              reps = data.frame(rep = 1L, chisq = st$chisq, df = st$df, pvalue = st$pvalue),
              rep_sets = list(tab$tetrad), diagnostics = list(),
              settings = .settings(struct, smp, NULL, 0L, NULL, 1L), call = cl)
  res$settings$notes <- c(res$settings$notes, .size_note(res$df, res$N, .size_dist(smp), smp$type))
  class(res) <- "cta"
  res
}
