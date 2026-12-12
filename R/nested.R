## Nested tetrad tests ----------------------------------------------------------

## Observed variables of a model given in any accepted form.
.model_ov <- function(x, arg, ...) {
  .check_model_input(x, arg)
  if (.is_lavaan(x)) return(lavaan::lavNames(x, "ov"))
  if (is.matrix(x))
    return(colnames(.check_sym(x, arg, label = sprintf("The implied matrix ('%s')", arg))))
  lavaan::lavNames(.partable_from_syntax(paste(x, collapse = "\n"), ...), "ov")
}

## Subset-consistent selection -------------------------------------------------
## A set of rank(L) tetrads independent under both models is a matroid
## intersection problem: a greedy pass, then shortest augmenting paths
## (Edmonds). If the largest common set is smaller, none exists.

## tetrad covariance at R, scaled as in .select_nonredundant()
.tt_scaled <- function(R, tets, idx, scale_idx) {
  G <- .gamma_normal_cor(R)
  J <- .dense_jac(.tet_grad(R, tets[idx, , drop = FALSE]), nrow(G))
  S <- crossprod(J, G %*% J)
  scale <- max(.sigma_tt_diag(R, tets[scale_idx, , drop = FALSE], G))
  if (!(scale > 0)) return(S * 0)
  S / scale
}

## Pivot (Schur complement) of element q given the elements `keep`.
.pivot <- function(S, keep, q) {
  if (!length(keep)) return(S[q, q])
  U <- chol(S[keep, keep, drop = FALSE])
  w <- backsolve(U, S[keep, q], transpose = TRUE)
  S[q, q] - sum(w^2)
}

.greedy_joint <- function(SL, SM, ord, tol) {
  keep <- integer(0)
  for (q in ord) if (.pivot(SL, keep, q) > tol && .pivot(SM, keep, q) > tol) keep <- c(keep, q)
  keep
}

## Augmenting paths (matroid intersection). I: a common independent set
## (positions); grows I until it has `target` elements or no augmenting path
## exists. Exchange test: with H = S[I, I]^-1 and c = H S[I, x], the pivot of
## x given I - y is d_x + c_y^2 / H_yy, where d_x is its pivot given I.
.augment_joint <- function(SL, SM, I, target, tol) {
  n <- nrow(SL)
  while (length(I) < target) {
    out <- setdiff(seq_len(n), I); m <- length(out); k <- length(I)
    if (!m) break
    ex <- function(S) {
      if (!k) return(list(add = diag(S)[out], swap = matrix(0, 0L, m)))
      H <- chol2inv(chol(S[I, I, drop = FALSE]))
      C <- H %*% S[I, out, drop = FALSE]
      d <- diag(S)[out] - colSums(S[I, out, drop = FALSE] * C)
      list(add = d, swap = sweep(C^2 / diag(H), 2L, d, "+"))
    }
    eL <- ex(SL); eM <- ex(SM)
    src <- eL$add > tol; snk <- eM$add > tol
    ## nodes 1..m: outside I; m + 1..m + k: in I. Arcs x -> y when I - y + x
    ## is independent under M, y -> x when it is independent under L; a
    ## shortest path from a source (I + x independent under L) to a sink
    ## (I + x independent under M) is found by breadth-first search.
    prev <- rep(NA_integer_, m + k); seen <- c(src, rep(FALSE, k))
    hit <- if (any(src & snk)) which(src & snk)[1L] else NA_integer_
    queue <- which(src)
    while (is.na(hit) && length(queue)) {
      nxt <- integer(0)
      for (u in queue) {
        vs <- if (u <= m) { if (k) m + which(eM$swap[, u] > tol) else integer(0) } else
          which(eL$swap[u - m, ] > tol)
        vs <- vs[!seen[vs]]
        if (!length(vs)) next
        seen[vs] <- TRUE; prev[vs] <- u
        f <- vs[vs <= m]; f <- f[snk[f]]
        if (length(f)) { hit <- f[1L]; break }
        nxt <- c(nxt, vs)
      }
      queue <- nxt
    }
    if (is.na(hit)) break
    path <- hit
    while (!is.na(prev[path[1L]])) path <- c(prev[path[1L]], path)
    I <- c(setdiff(I, I[path[path > m] - m]), out[path[path <= m]])
  }
  I
}

## Independent under the pivot rule (all of `pos` kept, in order).
.indep_pos <- function(S, pos, tol) {
  keep <- integer(0)
  for (q in pos) { if (!(.pivot(S, keep, q) > tol)) return(FALSE); keep <- c(keep, q) }
  TRUE
}

## A nonredundant set of L that is nonredundant under M as well, found at
## the first draw and checked at draws 1-3.
.select_consistent <- function(sL, sM, tets, ordL, VM, rL, tol) {
  mats <- function(d) list(L = .tt_scaled(sL$R[[d]], tets, ordL, ordL),
                           M = .tt_scaled(sM$R[[d]], tets, ordL, VM))
  m1 <- mats(1L)
  I <- .greedy_joint(m1$L, m1$M, seq_along(ordL), tol$rank)
  if (length(I) < rL) I <- .augment_joint(m1$L, m1$M, I, rL, tol$rank)
  if (length(I) < rL)
    .stop_unstable(sprintf(paste("No subset-consistent nested test exists: L has %d nonredundant",
                                 "tetrads, but at most %d are nonredundant under both models."),
                           rL, length(I)), class = "semCTA_incompatible")
  pos <- sort(I)
  ## check the set directly at draws 1-3 (floating point)
  for (d in seq_len(min(3L, length(sL$R), length(sM$R)))) {
    md <- if (d == 1L) m1 else mats(d)
    if (!.indep_pos(md$L, pos, tol$rank) || !.indep_pos(md$M, pos, tol$rank))
      .stop_unstable("The subset-consistent set is redundant at a near-degenerate draw.",
                     class = "semCTA_subset")
  }
  ordL[pos]
}

## Note when the search was used; `joint` has one value per ordering.
.consistent_note <- function(joint) {
  if (!any(joint)) return(character(0))
  if (length(joint) == 1L)
    return(paste("L's nonredundant set in the order of the variables had a tetrad redundant",
                 "under M; semCTA chose a set nonredundant under both (?cta_nested, Details),",
                 "used by the L and difference rows."))
  sprintf(paste("In %d of the %d orders used, L's nonredundant set had a tetrad redundant under",
                "M; semCTA chose sets nonredundant under both (?cta_nested, Details)."),
          sum(joint), length(joint))
}

#' Nested confirmatory tetrad test
#'
#' Compares two models whose vanishing tetrads are nested: every vanishing
#' tetrad of the less restrictive model (L) is also implied by the more
#' restrictive model (M) (Bollen & Ting, 2000). Tetrad nesting can hold for
#' models that are not nested in the likelihood-ratio sense, such as effect
#' and causal indicator models.
#'
#' Models given in the wrong order are swapped with a message. The
#' nonredundant set of L is chosen first and then extended to a set of M, so
#' that \eqn{T_D = T_M - T_L} is never negative; it is referred to a
#' chi-square distribution with \eqn{df_M - df_L} degrees of freedom. If the
#' set of L found in the order of `vars` contains a tetrad that is redundant
#' under M, semCTA searches for a set that is nonredundant under both models
#' and notes this in the result.
#'
#' Since the set of M is chosen for the comparison, \eqn{T_M} can differ from
#' [cta()] of M alone; Hipp et al. (2005, fn. 7) recommend testing
#' M in a separate run.
#'
#' @param model_more,model_fewer The more and the less restrictive model,
#'   each a fitted lavaan object, lavaan syntax or an implied covariance
#'   matrix.
#' @param vars Observed variables to analyse. Defaults to the observed
#'   variables of `model_more`, which must be those of `model_fewer`.
#' @inheritParams cta
#' @return An object of class `"cta_nested"` with `test` (chi-square, df and
#'   p for M, L and the difference), `tetrads_more`, `tetrads_fewer`,
#'   `n_vanishing`, `reps`, `swapped`, `N`, `diagnostics`, `settings` and
#'   `call`.
#' @references
#' Bollen, K. A., & Ting, K.-f. (1993). Confirmatory tetrad analysis.
#' *Sociological Methodology, 23*, 147-175. \doi{10.2307/271009}
#'
#' Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
#' *Psychological Methods, 5*(1), 3-22. \doi{10.1037/1082-989X.5.1.3}
#'
#' Hipp, J. R., Bauer, D. J., & Bollen, K. A. (2005). Conducting tetrad
#' tests of model fit and contrasts of tetrad-nested models: A new SAS
#' macro. *Structural Equation Modeling: A Multidisciplinary Journal,
#' 12*(1), 76-93.
#' \doi{10.1207/s15328007sem1201_4}
#'
#' McArdle, J. J., & Epstein, D. (1987). Latent growth curves within
#' developmental structural equation models. *Child Development, 58*(1),
#' 110-133. \doi{10.2307/1130295}
#' @examples
#' ## McArdle & Epstein (1987) data as used by Bollen & Ting (1993), N = 204:
#' ## one factor vs quasi-simplex
#' S <- matrix(c(40.628, 37.741, 40.051, 50.643,
#'               37.741, 53.568, 48.500, 63.169,
#'               40.051, 48.500, 60.778, 70.200,
#'               50.643, 63.169, 70.200, 107.869), 4, 4,
#'             dimnames = list(paste0("y", 1:4), paste0("y", 1:4)))
#' ## the residual variances of the quasi-simplex must be stated
#' simplex <- "e1 =~ 1*y1\n e2 =~ 1*y2\n e3 =~ 1*y3\n e4 =~ 1*y4
#'             e2 ~ e1\n e3 ~ e2\n e4 ~ e3
#'             y1 ~~ y1\n y2 ~~ y2\n y3 ~~ y3\n y4 ~~ y4"
#' cta_nested("f =~ y1 + y2 + y3 + y4", simplex,
#'            sample.cov = S, sample.nobs = 204, seed = 1)
#' @export
cta_nested <- function(model_more, model_fewer, data = NULL, sample.cov = NULL,
                       sample.nobs = NULL, type = c("cov", "cor"), dist = c("normal", "adf"),
                       ordered = NULL, reps = 1, tol = cta_tol(), seed = NULL, vars = NULL,
                       draws = 5, gamma = NULL, ...) {
  cl <- match.call()
  type_given <- !missing(type); type <- .match_one(type, c("cov", "cor"), "type", type_given)
  dist_given <- !missing(dist); dist <- .match_one(dist, c("normal", "adf"), "dist", dist_given)
  reps <- .check_count(reps, "reps")
  .check_dots(list(...), is.character(model_more) || is.character(model_fewer))
  if (is.null(vars)) {
    ovM <- .model_ov(model_more, "model_more", ...); ovL <- .model_ov(model_fewer, "model_fewer", ...)
    if (!setequal(ovM, ovL))
      stop("The models have different observed variables; give the common ones in 'vars'.",
           call. = FALSE)
    vars <- ovM
  }
  tol <- .tol_arg(tol)   # range warning once per call; settings$tol a plain list
  .with_seed(seed, {
    sM <- .cta_structure(model_more, vars = vars, draws = draws, tol = tol, ..., arg = "model_more")
    sL <- .cta_structure(model_fewer, vars = vars, draws = draws, tol = tol, ..., arg = "model_fewer")
    use_data <- !is.null(data) || !is.null(sample.cov) || !is.null(gamma)
    if (use_data) {
      smp <- .cta_sample(NULL, data, sample.cov, sample.nobs, vars, type, dist, dist_given,
                         ordered, gamma, Filter(.is_lavaan, list(model_more, model_fewer)),
                         type_given = type_given)
    } else {
      fits <- Filter(.is_lavaan, list(model_more, model_fewer))
      if (!length(fits)) fits <- list(NULL)   # .cta_sample() then stops
      smps <- lapply(fits, function(f) .cta_sample(f, NULL, NULL, sample.nobs, vars, type, dist,
                                                   dist_given, ordered, NULL,
                                                   type_given = type_given))
      if (length(smps) == 2L &&
          (smps[[1L]]$N != smps[[2L]]$N || max(abs(smps[[1L]]$M - smps[[2L]]$M)) > 1e-8))
        stop("The two fitted models use different samples.", call. = FALSE)
      smp <- smps[[1L]]
    }
    .type_message(type_given, smp)
    VM <- which(sM$vanish); VL <- which(sL$vanish)
    swapped <- FALSE
    if (setequal(VM, VL))
      stop("The models imply the same vanishing tetrads (tetrad-equivalent).", call. = FALSE)
    if (!all(VL %in% VM)) {
      if (all(VM %in% VL)) {
        message("'model_fewer' implies more vanishing tetrads; the models were swapped.")
        tmp <- sM; sM <- sL; sL <- tmp; tmp <- VM; VM <- VL; VL <- tmp
        swapped <- TRUE
      } else {
        stop(sprintf("The models are not tetrad-nested (%d and %d vanishing tetrads not shared).",
                     length(setdiff(VM, VL)), length(setdiff(VL, VM))), call. = FALSE)
      }
    }
    tets <- sM$tets
    extra0 <- setdiff(VM, VL)
    run <- function(ss) {
      sM <- ss[[1L]]; sL <- ss[[2L]]
      ## N_L in the order `ordL`, then N_M in the order (N_L, tetrads only in
      ## M, rest of L). If N_L is redundant under M at draw 1 only, the draw
      ## was near-degenerate; if at all draws, another N_L is searched.
      rule <- function(d, ordL, extraM) {
        NL <- .select_nonredundant(sL$R[[d]], tets, ordL, tol$rank)
        ordM <- c(NL, extraM, ordL[!(ordL %in% NL)])
        NM <- .select_nonredundant(sM$R[[d]], tets, ordM, tol$rank)
        list(NL = NL, NM = NM, ordM = ordM, ok = all(NL %in% NM), joint = FALSE)
      }
      pick <- function(ordL, extraM) {
        p1 <- rule(1L, ordL, extraM)
        if (p1$ok) return(p1)
        nd <- min(3L, length(sL$R), length(sM$R))
        if (nd > 1L && any(vapply(2:nd, function(d) rule(d, ordL, extraM)$ok, logical(1))))
          .stop_unstable("Subset consistency fails at a near-degenerate draw only.",
                         class = "semCTA_subset")
        NL <- .select_consistent(sL, sM, tets, ordL, VM, length(p1$NL), tol)
        ordM <- c(NL, extraM, ordL[!(ordL %in% NL)])
        NM <- .select_nonredundant(sM$R[[1L]], tets, ordM, tol$rank)
        ## a draw-dependent failure: class "semCTA_subset" (retried)
        if (!all(NL %in% NM))
          .stop_unstable("The subset-consistent set was not kept under M.",
                         class = "semCTA_subset")
        list(NL = NL, NM = NM, ordM = ordM, ok = TRUE, joint = TRUE)
      }
      p0 <- pick(VL, extra0)
      if (!length(p0$NM)) .stop_zero_variance(length(VM))
      ckL <- if (length(VL)) .select_checked(sL, VL, tol)$ranks else c(main = 0L)
      ckM <- .select_checked(sM, p0$ordM, tol)$ranks
      if (ckL[["main"]] != length(p0$NL) || ckM[["main"]] != length(p0$NM))
        .stop_unstable("Inconsistent nonredundant selection.")
      stat <- function(N) if (length(N)) .tstat(smp, tets[N, , drop = FALSE]) else
        list(chisq = 0, df = 0L, pvalue = NA_real_, values = numeric(0), se = numeric(0), z = numeric(0))
      tm <- stat(p0$NM); tl <- stat(p0$NL)
      rep_rows <- list(c(rep = 1, T_more = tm$chisq, T_fewer = tl$chisq, T_diff = tm$chisq - tl$chisq))
      ## the sets of each order, for cta_boot()
      rep_idx <- list(list(p0$NM, p0$NL))
      joint <- p0$joint
      if (reps > 1L) {
        for (r in 2:reps) {
          ordL <- if (length(VL) > 1L) VL[sample.int(length(VL))] else VL
          ex <- if (length(extra0) > 1L) extra0[sample.int(length(extra0))] else extra0
          ## with a single parameter vector, a failure is the precision limit
          single <- is.null(sM$spec) || is.null(sL$spec)
          pr <- if (!single) pick(ordL, ex) else
            tryCatch(pick(ordL, ex), error = function(e)
              .stop_unstable("A random ordering (reps > 1) gave no comparable nonredundant sets.",
                             class = "semCTA_precision"))
          if (length(pr$NL) != tl$df || length(pr$NM) != tm$df)
            .stop_unstable("A random ordering gave a different number of nonredundant tetrads.",
                           class = if (single) "semCTA_precision")
          joint <- c(joint, pr$joint)
          a <- stat(pr$NM)$chisq; b <- stat(pr$NL)$chisq
          rep_rows[[r]] <- c(rep = r, T_more = a, T_fewer = b, T_diff = a - b)
          rep_idx[[r]] <- list(pr$NM, pr$NL)
        }
      }
      list(p0 = p0, ckL = ckL, ckM = ckM, tm = tm, tl = tl, rep_rows = rep_rows, joint = joint,
           rep_idx = rep_idx)
    }
    rr <- .retry_unstable(list(sM, sL), run)
    sM <- rr$structs[[1L]]; sL <- rr$structs[[2L]]
    p0 <- rr$value$p0; ckL <- rr$value$ckL; ckM <- rr$value$ckM
    tm <- rr$value$tm; tl <- rr$value$tl; rep_rows <- rr$value$rep_rows; joint <- rr$value$joint
    rep_idx <- rr$value$rep_idx
    dfD <- tm$df - tl$df
    TD <- tm$chisq - tl$chisq
  })
  tf <- .trivial_flags(smp, tets)
  triv_model <- function(V, Nset, label, zv)
    .trivial_part(.tet_labels(tets[V, , drop = FALSE], vars), tf$trivial[V], tf$trivial_all[V],
                  V %in% Nset, "implied", model = label,
                  zerovar = V %in% zv)
  .warn_trivial_parts(list(triv_model(VM, p0$NM, "M", sM$zero_var),
                           if (length(VL)) triv_model(VL, p0$NL, "L",
                                                      sL$zero_var)))
  reps_df <- as.data.frame(do.call(rbind, rep_rows))
  reps_df$rep <- as.integer(reps_df$rep)
  reps_df$p_diff <- if (dfD > 0) stats::pchisq(reps_df$T_diff, dfD, lower.tail = FALSE) else NA_real_
  test <- data.frame(model = c("more restrictive (M)", "less restrictive (L)", "difference (M - L)"),
                     chisq = c(tm$chisq, if (tl$df) tl$chisq else NA_real_, TD),
                     df = c(tm$df, tl$df, dfD),
                     pvalue = c(tm$pvalue, tl$pvalue,
                                if (dfD > 0) stats::pchisq(TD, dfD, lower.tail = FALSE) else NA_real_),
                     stringsAsFactors = FALSE)
  setframe <- function(N, st) data.frame(tetrad = .tet_labels(tets[N, , drop = FALSE], vars),
                                         value = st$values, se = st$se, z = st$z,
                                         trivial = tf$trivial[N], trivial_all = tf$trivial_all[N],
                                         stringsAsFactors = FALSE)
  trivial_labels <- function(V) .tet_labels(tets[V[tf$trivial[V]], , drop = FALSE], vars)
  res <- list(test = test,
              tetrads_more = setframe(p0$NM, tm), tetrads_fewer = setframe(p0$NL, tl),
              n_vanishing = c(more = length(VM), fewer = length(VL)),
              reps = reps_df, swapped = swapped, N = smp$N,
              diagnostics = list(ranks_more = ckM, ranks_fewer = ckL,
                                 trivial_more = trivial_labels(VM), trivial_fewer = trivial_labels(VL),
                                 redraws = rr$retries, consistent_search = joint),
              settings = .settings(sM, smp, tol, draws, seed, reps), call = cl)
  dep <- reps == 1L &&
    (.set_dependent(tets, setdiff(VM, sM$zero_var), tm$df) ||
       .set_dependent(tets, setdiff(VL, sL$zero_var), tl$df))
  res$settings$notes <- unique(c(sM$notes, sL$notes, smp$notes, .retry_note(rr$retries, rr$kinds),
                                 .rank_precision_note(ckM, "more restrictive model"),
                                 .rank_precision_note(ckL, "less restrictive model"),
                                 .consistent_note(joint),
                                 if (dep) paste("The difference T_M - T_L depends on which",
                                                "sets are tested; use reps > 1 to see the range."),
                                 .size_note(tm$df, smp$N, .size_dist(smp), smp$type)))
  class(res) <- "cta_nested"
  ## for cta_boot(); M first
  inputs <- if (swapped) list(model_fewer, model_more) else list(model_more, model_fewer)
  reps_T <- do.call(rbind, rep_rows)
  attr(res, "semCTA_boot") <- .boot_info("nested", inputs, list(sM, sL), smp, sets = rep_idx,
                                         T = list(reps_T[, "T_more"], reps_T[, "T_fewer"]),
                                         sample_from_fit = !use_data)
  res
}
