## Sample information for the test statistic. Returns list(M, N, G, type,
## dist, vars, notes): M is the matrix whose tetrads are tested (covariances,
## or correlations for type "cor" and ordinal data), G the asymptotic
## covariance of sqrt(N)(m - mu) for the off-diagonal pairs of M (order of
## .all_pairs()) and N the multiplier of T.
.cta_sample <- function(fit = NULL, data = NULL, sample.cov = NULL, sample.nobs = NULL,
                        vars, type = "cov", dist = "normal", dist_given = FALSE,
                        ordered = NULL, gamma = NULL, model_fits = list(),
                        type_given = FALSE) {
  type <- match.arg(type, c("cov", "cor"))
  dist <- match.arg(dist, c("normal", "adf"))
  .check_sample_args(fit, data, sample.cov, sample.nobs, dist_given, ordered, gamma,
                     model_fits, vars)
  if (!is.null(gamma))
    return(.sample_gamma(sample.cov, sample.nobs, gamma, vars, type, type_given))
  if (!is.null(fit)) {
    N <- lavaan::lavInspect(fit, "nobs")
    X <- tryCatch(lavaan::lavInspect(fit, "data"), error = function(e) NULL)
    if (is.list(X) && !is.matrix(X)) X <- X[[1L]]
    if (!(is.matrix(X) && nrow(X) > 0L)) X <- NULL
    if (.fit_weighted(fit) || .fit_clustered(fit) ||
        (!is.null(X) && anyNA(X[, intersect(vars, colnames(X)), drop = FALSE])))
      stop("Fitted models with sampling weights, clusters or missing data are not supported.",
           call. = FALSE)
    ordv <- lavaan::lavNames(fit, "ov.ord")
    if (length(ordv))
      return(.sample_ordinal_fit(fit, vars, ordv, N, type, dist_given, type_given))
    if (!is.null(X)) {
      .need_vars(vars, colnames(X), "the data of the fitted model")
      out <- .sample_from_data(X[, vars, drop = FALSE], vars, type, dist, character(0))
      ## raw data for cta_boot(): all observed variables, the cases of the fit
      out$raw <- list(df = as.data.frame(X), from = "fit")
      return(out)
    }
    S <- lavaan::lavInspect(fit, "sampstat")
    if (is.list(S) && is.null(S$cov)) S <- S[[1L]]
    S <- unclass(S$cov)
    .need_vars(vars, colnames(S), "the fitted model")
    S <- S[vars, vars, drop = FALSE]
    ## undo lavaan's rescaling of an input matrix by (N - 1) / N
    if (isTRUE(.lav_opt(fit, "sample.cov.rescale"))) S <- S * N / (N - 1)
    return(.sample_cov(S, N, vars, type, dist))
  }
  if (!is.null(data)) {
    data <- as.data.frame(data)
    .need_vars(vars, names(data), "'data'")
    if (!is.null(ordered)) {
      ordered <- if (isTRUE(ordered)) vars else intersect(as.character(ordered), vars)
      return(.sample_ordinal_data(data[, vars, drop = FALSE], vars, ordered, type, dist_given,
                                  type_given))
    }
    X <- data[, vars, drop = FALSE]
    num <- vapply(X, is.numeric, logical(1))
    if (!all(num))
      stop("Non-numeric variable(s) in 'data': ", paste(vars[!num], collapse = ", "),
           call. = FALSE)
    X <- as.matrix(X)
    cc <- stats::complete.cases(X)
    notes <- character(0)
    if (!all(cc)) {
      message(sprintf("%d case(s) with missing values removed.", sum(!cc)))
      notes <- sprintf("Listwise deletion: %d of %d cases removed.", sum(!cc), length(cc))
      X <- X[cc, , drop = FALSE]
    }
    out <- .sample_from_data(X, vars, type, dist, notes)
    out$raw <- list(df = if (all(cc)) data else data[cc, , drop = FALSE], from = "data")
    return(out)
  }
  if (!is.null(sample.cov)) {
    S <- .check_sym(as.matrix(sample.cov), "sample.cov")
    .need_vars(vars, colnames(S), "'sample.cov'")
    S <- S[vars, vars, drop = FALSE]
    .check_pd(S, "'sample.cov'")
    return(.sample_cov(S, .nobs(sample.nobs), vars, type, dist))
  }
  stop("No sample information: give 'data', 'sample.cov' or a fitted lavaan object.",
       call. = FALSE)
}

## Every argument that describes the sample is either used or refused.
## `model_fits`: fitted lavaan objects given as models whose data are not used.
.check_sample_args <- function(fit, data, sample.cov, sample.nobs, dist_given, ordered,
                               gamma, model_fits, vars) {
  if (sum(!is.null(fit), !is.null(data), !is.null(sample.cov)) > 1L)
    stop("Give only one of a fitted lavaan object, 'data' and 'sample.cov'.", call. = FALSE)
  if (!is.null(gamma) && (is.null(sample.cov) || !is.null(ordered) || dist_given))
    stop("'gamma' needs 'sample.cov' and 'sample.nobs' and cannot be combined with 'ordered' or 'dist'.",
         call. = FALSE)
  if (!is.null(ordered) && is.null(data))
    stop("'ordered' can only be used with 'data'.", call. = FALSE)
  if (xor(is.null(sample.cov), is.null(sample.nobs)))
    stop("'sample.cov' and 'sample.nobs' must be given together.", call. = FALSE)
  for (mf in model_fits) {
    ov_ord <- intersect(lavaan::lavNames(mf, "ov.ord"), vars)
    if (!length(ov_ord)) next
    ord_d <- if (isTRUE(ordered)) vars else intersect(as.character(ordered), vars)
    if ((!is.null(data) && !setequal(ord_d, ov_ord)) || (!is.null(sample.cov) && is.null(gamma)))
      stop("The lavaan model has ordinal variables: give them in 'ordered', or give 'gamma'.",
           call. = FALSE)
  }
  invisible(TRUE)
}

## lavaan keeps the weight variable in the lavData slot (0.6-17 to 0.7-3);
## the option and lavInspect() are fallbacks for other versions.
.fit_weighted <- function(fit) {
  w <- tryCatch(fit@Data@sampling.weights, error = function(e) NULL)
  if (!is.null(w)) return(length(w) > 0L && any(nzchar(w)))
  isTRUE(.lav_opt(fit, ".sampling.weights")) ||
    length(tryCatch(lavaan::lavInspect(fit, "sampling.weights"), error = function(e) NULL)) > 0L
}
.fit_clustered <- function(fit) {
  cl <- tryCatch(lavaan::lavInspect(fit, "cluster"), error = function(e) character(0))
  length(cl) > 0L && any(nzchar(cl))
}

## User-supplied asymptotic covariance matrix, taken as N x ACov.
.sample_gamma <- function(sample.cov, sample.nobs, gamma, vars, type, type_given) {
  S <- .check_sym(as.matrix(sample.cov), "sample.cov")
  .need_vars(vars, colnames(S), "'sample.cov'")
  M <- S[vars, vars, drop = FALSE]
  .check_pd(M, "'sample.cov'")
  gamma <- .check_sym(as.matrix(gamma), "gamma")
  unit <- max(abs(diag(M) - 1)) <= 1e-6
  ## threshold rows: polychoric correlations (ordinal data)
  if (.gamma_is_ordinal(gamma)) {
    if ((type_given && type == "cov") || !unit)
      stop("A 'gamma' with threshold rows needs type = \"cor\" and a polychoric correlation matrix.",
           call. = FALSE)
    return(list(M = M, N = .nobs(sample.nobs), G = .gamma_by_label(gamma, vars), type = "cor",
                dist = "user", size_dist = "ordinal", vars = vars,
                notes = "Asymptotic covariance matrix of polychoric correlations supplied by the user."))
  }
  if (type == "cor") {
    ## a gamma of covariances is converted by the delta method, which needs
    ## the variances
    cov_gamma <- .gamma_has_variances(gamma, vars)
    if (cov_gamma == unit)
      stop("With type = \"cor\", 'gamma' and 'sample.cov' must both be of covariances or both of correlations.",
           call. = FALSE)
    if (cov_gamma)
      return(list(M = stats::cov2cor(M), N = .nobs(sample.nobs),
                  G = .gamma_delta_cor_by_label(gamma, M, vars), type = type, dist = "user",
                  vars = vars, notes = paste("Asymptotic covariance matrix supplied by the user,",
                                             "converted to correlations by the delta method.")))
  }
  list(M = M, N = .nobs(sample.nobs), G = .gamma_by_label(gamma, vars), type = type,
       dist = "user", vars = vars, notes = "Asymptotic covariance matrix supplied by the user.")
}

## `label` is how the matrix is named in the message.
.check_pd <- function(S, label) {
  if (any(!is.finite(S)) || any(diag(S) <= 0) ||
      min(eigen(stats::cov2cor(S), symmetric = TRUE, only.values = TRUE)$values) < 1e-10)
    stop(sprintf("%s is not positive definite.", label), call. = FALSE)
  invisible(TRUE)
}

.need_vars <- function(vars, have, where) {
  miss <- setdiff(vars, have)
  if (length(miss))
    stop("Variable(s) not found in ", where, ": ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

.nobs <- function(n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 2 || n != round(n))
    stop("'sample.nobs' must be a whole number >= 2.", call. = FALSE)
  n
}

.sample_from_data <- function(X, vars, type, dist, notes) {
  X <- as.matrix(X)
  N <- nrow(X)
  .check_pd(stats::cov(X), "The covariance matrix of the data")
  if (dist == "normal") {
    S <- stats::cov(X)
    dimnames(S) <- list(vars, vars)
    return(.finish_sample(S, N, NULL, vars, type, dist, notes))
  }
  ## the ADF matrix of the p(p - 1)/2 covariances has rank at most N - 1
  m <- length(vars) * (length(vars) - 1) / 2
  if (N <= m)
    warning(sprintf("dist = \"adf\" needs more than %d complete cases; the test is unreliable.", m),
            call. = FALSE)
  ## moments with divisor N for both the tetrads and Gamma
  S <- stats::cov(X) * (N - 1) / N
  dimnames(S) <- list(vars, vars)
  if (type == "cov") {
    G <- .gamma_adf_cov(X)
    M <- S
  } else {
    G <- .gamma_adf_cor(X)
    M <- stats::cov2cor(S)
  }
  notes <- c(notes, paste("ADF: moments with divisor N (fourth-order moments as in Bollen & Ting,",
                           "2000, eq. 14; covariances as in lavaan's gamma); see ?cta."))
  list(M = M, N = N, G = G, type = type, dist = dist, vars = vars, notes = notes)
}

.sample_cov <- function(S, N, vars, type, dist) {
  if (dist == "adf") stop("dist = \"adf\" needs raw data.", call. = FALSE)
  .finish_sample(S, N, NULL, vars, type, dist, character(0))
}

## Normal theory from a covariance matrix.
.finish_sample <- function(S, N, G, vars, type, dist, notes) {
  if (type == "cov") {
    M <- S
    if (is.null(G)) G <- .gamma_normal_cov(M)
  } else {
    M <- stats::cov2cor(S)
    if (is.null(G)) G <- .gamma_normal_cor(M)
  }
  dimnames(M) <- list(vars, vars)
  list(M = M, N = N, G = G, type = type, dist = dist, vars = vars, notes = notes)
}

## Ordinal data always use polychoric correlations.
.ordinal_checks <- function(vars, ordv, type, dist_given, type_given) {
  if (!all(vars %in% ordv))
    stop("Either all or none of the analysed variables must be ordinal.", call. = FALSE)
  if ((type_given && type == "cov") || dist_given)
    stop("'dist' and type = \"cov\" are not available for ordinal data.", call. = FALSE)
  invisible(TRUE)
}

.sample_ordinal_fit <- function(fit, vars, ordv, N, type = "cor", dist_given = FALSE,
                                type_given = FALSE) {
  .ordinal_checks(vars, ordv, type, dist_given, type_given)
  ## semCTA needs N x ACov
  if (isTRUE(.lav_opt(fit, "gamma.n.minus.one")))
    stop("Fits with gamma.n.minus.one = TRUE are not supported.", call. = FALSE)
  S <- lavaan::lavInspect(fit, "sampstat")
  if (is.list(S) && is.null(S$cov)) S <- S[[1L]]
  M <- unclass(S$cov)[vars, vars, drop = FALSE]
  Gam <- tryCatch(lavaan::lavInspect(fit, "gamma"), error = function(e) NULL)
  if (is.list(Gam) && !is.matrix(Gam)) Gam <- Gam[[1L]]
  list(M = M, N = N, G = .gamma_by_label(Gam, vars), type = "cor", dist = "ordinal",
       vars = vars, notes = "Ordinal: polychoric correlations and lavaan's gamma (N x ACov, by label).")
}

.sample_ordinal_data <- function(D, vars, ordered, type, dist_given, type_given) {
  .ordinal_checks(vars, ordered, type, dist_given, type_given)
  cc <- stats::complete.cases(D)
  if (!all(cc)) {
    message(sprintf("%d case(s) with missing values removed.", sum(!cc)))
    D <- D[cc, , drop = FALSE]
  }
  fit <- lavaan::lavCor(D, ordered = vars, estimator = "WLSMV", se = "robust.sem",
                        output = "fit")
  out <- .sample_ordinal_fit(fit, vars, vars, lavaan::lavInspect(fit, "nobs"))
  if (!all(cc))
    out$notes <- c(out$notes, sprintf("Listwise deletion: %d of %d cases removed.", sum(!cc),
                                      length(cc)))
  out
}
