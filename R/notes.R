## Notes stored with the results -----------------------------------------------
## The size and power notes summarise the package's Monte Carlo study
## (inst/extdata/mc_size.csv, mc_power.csv). They are given when df >= 9 or
## N < 1000 (power, type "cor": df >= 9). print() and summary() do not show
## them; the help pages explain them.

.size_note <- function(df, N = Inf, dist = "normal", type = "cov") {
  if (is.na(df) || df < 1L) return(character(0))
  N <- min(N)
  if (df < 9L && N >= 1000) return(character(0))
  txt <- switch(dist,
    ordinal = paste("the polychoric test rejected true models too often in about half of",
                    "these conditions and too rarely at df 20 and N = 200"),
    user = NULL,
    adf = if (type == "cov") "the covariance ADF test mostly rejected true models too rarely"
          else "the correlation ADF test mostly rejected true models too often",
    if (type == "cov")
      paste("with normal data the covariance test mostly rejected true models too rarely,",
            "and with non-normal data mostly too often")
    else paste("with normal data the correlation test mostly rejected true models at close",
               "to the nominal rate, and with non-normal data too often"))
  if (is.null(txt))
    return("Finite-sample size: not checked for a user-supplied 'gamma'.")
  paste0("Finite-sample size: in the package's Monte Carlo study (df >= 9 or N < 1000) ", txt,
         "; see ?cta, Details.")
}

## A user gamma of polychoric correlations counts as ordinal.
.size_dist <- function(smp) if (!is.null(smp$size_dist)) smp$size_dist else smp$dist

.power_note <- function(type, N, df) {
  if (type == "cov" && min(N) >= 1000 && df < 9L) return(character(0))
  if (type == "cor" && df < 9L) return(character(0))
  paste0("Asymptotic power: with type = \"", type, "\" and ",
         if (type == "cov") "N < 1000 or df >= 9" else "df >= 9",
         " the simulated power was mostly lower; treat it as an upper bound (?cta_power).")
}

## Set dependence ------------------------------------------------------------------
## T is the same for every nonredundant set when all redundancy among the
## testable vanishing tetrads is the identity t1 + t2 + t3 = 0 within a
## quadruple, i.e. iff df equals the sum over quadruples of min(n_q, 2).
.set_dependent <- function(tets, V, df) {
  if (!length(V) || df < 1L) return(FALSE)
  key <- apply(tets[V, , drop = FALSE], 1L, function(r) paste(sort(r), collapse = "-"))
  df < sum(pmin(as.integer(table(key)), 2L))
}

.set_hint <- function(n_vanishing, df)
  "T depends on which nonredundant set is tested; use reps > 1 to see the range."

## Rank-stability failures and retries -------------------------------------------
## A failed check signals a condition of class "semCTA_unstable"; the callers
## repeat the selection with fresh random draws (at most `max_retry` times).
## This is legitimate because the vanishing set and the selection in a fixed
## order are the same at almost every parameter vector. Subclasses:
## "semCTA_precision" (precision limit of a single parameter vector),
## "semCTA_subset" (a near-degenerate draw in cta_nested()) and
## "semCTA_incompatible" (no subset-consistent selection exists).
.stop_unstable <- function(msg, class = NULL)
  stop(structure(class = c(class, "semCTA_unstable", "error", "condition"),
                 list(message = msg, call = NULL)))

.retry_unstable <- function(structs, run, max_retry = 3L) {
  k <- 0L
  kinds <- character(0)
  repeat {
    res <- tryCatch(run(structs), semCTA_unstable = function(e) e)
    if (!inherits(res, "semCTA_unstable"))
      return(list(value = res, structs = structs, retries = k, kinds = kinds,
                  reason = if (length(kinds)) kinds[1L] else NA_character_))
    kinds <- c(kinds, if (inherits(res, "semCTA_incompatible")) "incompatible" else
      if (inherits(res, "semCTA_subset")) "subset" else
        if (inherits(res, "semCTA_precision")) "precision" else "unstable")
    can <- all(vapply(structs, function(s) !is.null(s$spec), logical(1)))
    if (!can || k >= max_retry)
      stop(structure(class = c(if (identical(kinds, "precision")) "semCTA_precision",
                               "error", "condition"),
                     list(message = .retry_stop_message(res, kinds, k, can, structs[[1L]]$tol),
                          call = NULL)))
    k <- k + 1L
    structs <- lapply(structs, .redraw_structure)
  }
}

.retry_stop_message <- function(res, kinds, k, can, tol = NULL) {
  msg <- conditionMessage(res)
  ## a genuine incompatibility recurs at every set of draws
  if (all(kinds == "incompatible"))
    return(paste0(msg, if (k) sprintf(" The same holds at %d fresh set(s) of random draws.", k),
                  .tol_hint(tol, "incompatible")))
  hint <- .tol_hint(tol)
  if (identical(kinds, "precision"))
    return(paste0(msg, " Use reps = 1, or give the model as lavaan syntax.", hint))
  if (!can)
    return(paste0(msg, " No fresh random draws are possible for this model input.", hint))
  paste0(msg, sprintf(" The check failed again at %d fresh set(s) of random draws", k),
         if (nzchar(hint)) "." else "; please report this model.", hint)
}

.retry_note <- function(k, kinds = "unstable") {
  if (!k) return(character(0))
  kinds <- kinds[!is.na(kinds)]
  what <- if (length(kinds) && all(kinds %in% c("subset", "incompatible")))
    "subset-consistency check" else "rank check"
  sprintf(paste("The %s failed at a near-degenerate set of random draws; the selection was",
                "repeated with %d fresh set(s) of draws. The result does not depend on the",
                "draws."), what, k)
}

## Trivially vanishing tetrads -----------------------------------------------------
## Bollen & Ting (2000, p. 7): a tetrad vanishes trivially when both of its
## products contain a zero covariance. Flagged `trivial` when each product has
## a covariance that is not significant (two-sided z at .05 with the test's
## Sigma_ss), `trivial_all` when all four are not.
.trivial_flags <- function(smp, tets) {
  if (!nrow(tets)) return(list(trivial = logical(0), trivial_all = logical(0)))
  pr <- .all_pairs(length(smp$vars))
  zp <- smp$M[pr] / sqrt(pmax(diag(smp$G), 0) / smp$N)
  small <- abs(zp) < stats::qnorm(0.975)
  gr <- .tet_grad(smp$M, tets)
  sm <- matrix(small[gr$P], ncol = 4L)   # columns: gh, ij, gi, hj
  list(trivial = (sm[, 1L] | sm[, 2L]) & (sm[, 3L] | sm[, 4L]),
       trivial_all = sm[, 1L] & sm[, 2L] & sm[, 3L] & sm[, 4L])
}

## Counts for the warning, e.g. "M 3 of 33 implied, 1 of 8 tested" or
## "1 of 2 supplied"; NULL when none is trivial.
.trivial_part <- function(labels, trivial, trivial_all, tested, what, model = NULL,
                          zerovar = rep(FALSE, length(labels))) {
  if (!any(trivial)) return(NULL)
  pre <- if (is.null(model)) "" else paste0(model, " ")
  if (what == "supplied")
    return(sprintf("%s%d of %d %s", pre, sum(trivial), length(trivial), what))
  sprintf("%s%d of %d %s, %d of %d tested", pre, sum(trivial), length(trivial), what,
          sum(trivial & tested), sum(tested))
}

.warn_trivial_parts <- function(parts, model = TRUE) {
  parts <- unlist(Filter(Negate(is.null), parts))
  if (!length(parts)) return(invisible(NULL))
  hasM <- any(startsWith(parts, "M ")); hasL <- any(startsWith(parts, "L "))
  lab <- if (hasM && hasL) " (M/L: more/less restrictive model)" else
    if (hasM) " in the more restrictive model (M)" else
      if (hasL) " in the less restrictive model (L)" else ""
  if (xor(hasM, hasL)) parts <- sub("^[ML] ", "", parts)
  warning("Possibly trivially vanishing tetrads", lab, ": ", paste(parts, collapse = "; "),
          "; see summary().", call. = FALSE)
}
