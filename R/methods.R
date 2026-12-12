## Print and summary methods ------------------------------------------------------
## Every line fits the console width (at most 80).

## Formatting helpers ---------------------------------------------------------

.out_width <- function() min(getOption("width", 80L), 80L)

## Test statistics and similar: 3 decimals ("-" for NA)
.fmt_stat <- function(x, digits = 3L) {
  x[is.finite(x) & abs(x) < 0.5 * 10^-digits] <- 0   # no "-0.000"
  ifelse(is.na(x), "-", formatC(x, format = "f", digits = digits))
}

## p-values: .xxx or "< .001" (NA as "NA")
.fmt_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < .001, "< .001", sub("^0[.]", ".", sprintf("%.3f", p))))
}

## Proportions in [0, 1] (power, Monte Carlo s.e.): .xxx
.fmt_prop <- function(x) ifelse(is.na(x), "-", sub("^0[.]", ".", sprintf("%.3f", x)))

## Tetrad values and s.e.: 3 to 8 decimals for about three significant digits
## of the median of `ref`, ignoring numerical noise such as 1e-17.
.fmt_num <- function(x, ref = x) {
  a <- abs(ref[is.finite(ref)])
  a <- a[a > 1e-12 * max(c(a, 0))]
  d <- if (length(a)) min(8L, max(3L, 2L - floor(log10(stats::median(a))))) else 3L
  x[is.finite(x) & abs(x) < 0.5 * 10^-d] <- 0   # no "-0.000"
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
}

## Table lines; a wide table is split into blocks of columns, each starting
## with the first column.
.tab_lines <- function(tb, left = character(0), indent = 1L, width = .out_width()) {
  cols <- lapply(names(tb), function(n) {
    v <- c(n, as.character(tb[[n]]))
    formatC(v, width = max(nchar(v)), flag = if (n %in% left) "-" else " ")
  })
  join <- function(idx) {
    body <- do.call(paste, c(cols[idx], sep = "  "))
    paste0(strrep(" ", indent), sub("[[:space:]]+$", "", body))
  }
  out <- join(seq_along(cols))
  if (max(nchar(out)) <= width || length(cols) <= 2L) return(out)
  w <- vapply(cols, function(v) nchar(v[1L]), integer(1))
  blocks <- list(); cur <- 1L
  for (k in 2:length(cols)) {
    if (length(cur) > 1L && indent + sum(w[c(cur, k)]) + 2L * length(cur) > width) {
      blocks[[length(blocks) + 1L]] <- cur; cur <- 1L
    }
    cur <- c(cur, k)
  }
  blocks[[length(blocks) + 1L]] <- cur
  unlist(lapply(seq_along(blocks), function(b) c(if (b > 1L) "", join(blocks[[b]]))))
}
.cat_lines <- function(x) if (length(x)) cat(x, sep = "\n")
## a blank line before a block that is not empty
.gap <- function(x) if (length(x)) c("", x) else character(0)

## Wrapped text. Comparisons such as "reps > 1" or "max 37.794" are kept on
## one line by holding their spaces as "~" while wrapping.
.wrap_hold <- list(
  c("\\b(reps|df|N) ([<>]=?) ([0-9]+)", "\\1~\\2~\\3", "\\b(reps|df|N)~([<>]=?)~([0-9]+)", "\\1 \\2 \\3"),
  c("[|]z[|] < 1[.]96", "|z|~<~1.96", "[|]z[|]~<~1[.]96", "|z| < 1.96"),
  c("#[{]T[*] >= T[}]", "#{T*~>=~T}", "#[{]T[*]~>=~T[}]", "#{T* >= T}"),
  c("\\b(min|median|max|to) < (-?[.0-9]*[0-9])", "\\1~<~\\2",
    "\\b(min|median|max|to)~<~(-?[.0-9]*[0-9])", "\\1 < \\2"),
  c("\\b(min|median|max|to) (-?[.0-9]*[0-9])", "\\1~\\2",
    "\\b(min|median|max|to)~(-?[.0-9]*[0-9])", "\\1 \\2"))
.wrap <- function(text, first = "", exdent = 2L, width = .out_width() - 1L) {
  hold <- function(t) {
    for (h in .wrap_hold) t <- gsub(h[1L], h[2L], t, perl = TRUE)
    t
  }
  free <- function(t) {
    for (h in .wrap_hold) t <- gsub(h[3L], h[4L], t, perl = TRUE)
    t
  }
  free(.wrap0(hold(text), hold(first), exdent, width))
}
.wrap0 <- function(text, first, exdent, width) {
  if (nchar(first) > width - 20L) {
    lead <- sub("^( *).*$", "\\1", first)
    head <- strwrap(sub("[[:space:]]+$", "", substring(first, nchar(lead) + 1L)), width = width,
                    indent = nchar(lead), exdent = nchar(lead) + exdent)
    return(c(head, strwrap(text, width = width, indent = nchar(lead) + exdent,
                           exdent = nchar(lead) + exdent)))
  }
  w <- strwrap(text, width = width, indent = nchar(first), exdent = exdent)
  if (!length(w)) return(first)
  w[1L] <- paste0(first, substring(w[1L], nchar(first) + 1L))
  w
}

## a line wrapped only when it does not fit
.line <- function(text, exdent = 2L) {
  if (nchar(text) <= .out_width() - 1L) return(text)
  lead <- sub("^( *).*$", "\\1", text)
  .wrap(substring(text, nchar(lead) + 1L), first = lead, exdent = nchar(lead) + exdent)
}
.say <- function(...) .cat_lines(unlist(lapply(c(...), .line)))

## "name value" pairs, wrapped only between pairs
.wrap_pairs <- function(pairs, first = " ", exdent = 3L, sep = ", ") {
  if (!length(pairs)) return(character(0))
  w <- .wrap(paste(gsub(" ", "~", pairs, fixed = TRUE), collapse = sep), first = first,
             exdent = exdent)
  gsub("~", " ", w, fixed = TRUE)
}

.label_block <- function(header, labels, max = 10L)
  c(header, .wrap(.label_list(labels, max = max), first = "   ", exdent = 3L))

.label_list <- function(x, max = 10L) {
  if (length(x) <= max) return(paste(x, collapse = ", "))
  paste0(paste(x[seq_len(max)], collapse = ", "), sprintf(", and %d more", length(x) - max))
}

.dist_text <- function(dist) {
  switch(dist, normal = "normal theory", adf = "distribution-free (ADF)",
         ordinal = "ordinal (polychoric)", user = "user-supplied gamma", dist)
}

.setting_line <- function(N, nvars, type, dist, what = "variables") {
  sprintf("  N = %s; %d %s; tetrads of %s; %s", format(N), nvars, what,
          if (type == "cov") "covariances" else "correlations", .dist_text(dist))
}

.pointer <- function(help, what = NULL)
  .line(sprintf("summary() for details; help: ?%s", help))

## Notes: print() shows a one-line flag per note, summary() the stored text.
## Routine method notes (finite-sample size, power, set dependence, ADF
## divisor, ordinal and user-supplied gamma, T1) stay in the result only.
.routine_note <- function(n)
  startsWith(n, "Finite-sample size:") | startsWith(n, "Asymptotic power:") |
  startsWith(n, "T depends on which nonredundant set") |
  startsWith(n, "The difference T_M - T_L depends") |
  startsWith(n, "ADF: moments with divisor N") | startsWith(n, "Ordinal: polychoric correlations") |
  startsWith(n, "Asymptotic covariance matrix") | startsWith(n, "T1 (Johnson & Bodner, 2007")

.note_flag <- function(n) {
  st <- function(x) startsWith(n, x)
  num <- sub("^([0-9]+) .*$", "\\1", n)
  if (grepl("^Vanishing tetrads (of [ML] )?were read from", n)) {
    m <- sub("^Vanishing tetrads of ([ML]) were read.*$", "\\1", n)
    return(if (identical(m, n)) "tetrads read from the one supplied implied matrix; syntax is safer"
           else sprintf("%s's tetrads read from its implied matrix; syntax is safer", m))
  }
  if (st("Vanishing tetrads determined at the estimates only"))
    return("vanishing tetrads at the estimates only (constraints)")
  if (st("Vanishing tetrads determined at lavaan's starting values only"))
    return("vanishing tetrads at lavaan's starting values (do.fit = FALSE)")
  if (grepl("^[0-9]+ tetrad[(]s[)] vanished at some random draws", n))
    return(sprintf("%s tetrad(s) vanished at some draws only (not treated as implied)", num))
  if (grepl("^[0-9]+ vanishing tetrad[(]s[)] have zero first-order", n)) {
    m <- sub("^.*under the (more|less) restrictive model [(]([ML])[)].*$", "\\2", n)
    return(sprintf("%s vanishing tetrad(s)%s have zero variance and cannot be tested", num,
                   if (identical(m, n)) "" else paste0(" of ", m)))
  }
  if (grepl("fresh set(s) of draws", n, fixed = TRUE))
    return("selection repeated with fresh random draws; see summary()")
  if (grepl("redundant under M; semCTA chose", n, fixed = TRUE))
    return("subset-consistent set found by a search; see summary()")
  if (st("Rank check at the tightest tolerance"))
    return("precision limit: rank check set aside; reps > 1 unreliable; see summary()")
  if (st("L's own test was not bootstrapped"))
    return("the less restrictive model's own test was not bootstrapped")
  if (st("The maximum likelihood solution of the"))
    return("improper maximum likelihood solution used; see summary()")
  if (st("lavaan warnings in the maximum likelihood fit"))
    return("lavaan warned in the maximum likelihood fit(s); see summary()")
  if (nchar(n) <= .out_width() - 8L) return(n)
  paste0(sub("[[:space:]]+[^[:space:]]*$", "", substr(n, 1L, .out_width() - 30L)),
         " ... (see summary())")
}

.note_flags <- function(notes, extra = character(0)) {
  notes <- unique(notes)
  notes <- notes[!.routine_note(notes)]
  sh <- vapply(notes, .note_flag, character(1), USE.NAMES = FALSE)
  ## a precision limit of an implied matrix gets one line
  prec <- startsWith(notes, "Rank check at the tightest tolerance")
  mat <- grepl("^Vanishing tetrads (of [ML] )?were read from", notes)
  if (any(prec) && any(mat)) {
    sh[which(prec)[1L]] <- "implied matrix at its precision limit; reps > 1 unreliable; see summary()"
    sh[prec & seq_along(sh) != which(prec)[1L]] <- NA
    sh[mat] <- NA
  }
  sh <- sub("([^.])[.]$", "\\1", sh)
  sh <- unique(c(sh[!is.na(sh)], extra))
  low <- grepl("^[A-Z][a-z]", sh)
  sh[low] <- paste0(tolower(substr(sh[low], 1L, 1L)), substring(sh[low], 2L))
  if (length(sh)) unlist(lapply(paste("Note:", sh), .line)) else character(0)
}

## tetrads of correlations: the zero-variance note speaks of correlations
.note_type <- function(n, type) {
  if (!identical(type, "cor")) return(n)
  sub("(all four of their) covariances are zero", "\\1 correlations are zero", n)
}

.note_block <- function(notes, where = "$settings$notes", type = "cov") {
  notes <- unique(notes[!.routine_note(notes)])
  if (!length(notes)) return(character(0))
  c("Notes", unlist(lapply(.note_type(notes, type), .wrap, first = " - ", exdent = 3L)))
}

## one print() flag for possibly trivial tetrads
.trivial_flag <- function(parts) {
  parts <- Filter(Negate(is.null), parts)
  if (!length(parts)) return(character(0))
  sprintf("possibly trivial: %s; see summary()", paste(parts, collapse = "; "))
}
## `tested`, `implied`: logical flags of the tested and of the implied tetrads
.trivial_count <- function(tested, implied = NULL, model = NULL) {
  if (!any(tested) && !any(implied)) return(NULL)
  paste0(if (!is.null(model)) paste0(model, " "),
         if (!is.null(implied)) sprintf("%d of %d implied, ", sum(implied), length(implied)),
         sprintf("%d of %d tested", sum(tested), length(tested)))
}

## print() says when the tolerances are not the defaults of cta_tol()
.tol_flag <- function(tol) {
  if (is.null(tol) || .tol_is_default(tol)) return(character(0))
  "tolerances differ from the cta_tol() defaults; see summary()"
}

.tol_pairs <- function(tol)
  c(paste("vanish", .fmt_tol(tol$vanish)), paste("vanish_matrix", .fmt_tol(tol$vanish_matrix)),
    paste("ambiguous", .fmt_tol(tol$ambiguous)), paste("gap", .fmt_tol(tol$gap)),
    paste("rank", .fmt_tol(tol$rank)),
    paste("rank_check", paste(.fmt_tol(tol$rank_check), collapse = " ")))
.tol_lines <- function(tol) {
  if (is.null(tol)) return(character(0))
  .wrap_pairs(.tol_pairs(tol),
              first = paste0(" tolerances", if (!.tol_is_default(tol)) " (not the defaults)", ": "))
}

## Settings block of summary()
.src_text <- function(kind, draws, notes = character(0)) {
  if (identical(kind, "matrix")) return("read from the supplied implied matrix")
  if (!is.null(draws) && draws > 1L) return(sprintf("%d random parameter draws", draws))
  if (any(startsWith(notes, "Vanishing tetrads determined at lavaan's starting values")))
    "at lavaan's starting values" else "at the parameter estimates"
}
.settings_block <- function(s, redraws = NULL, extra = character(0), src = NULL) {
  tt <- identical(s$model_input, "tetrads")
  if (is.null(src)) src <- if (is.null(s$model_input) || tt) character(0) else
    .src_text(s$model_input, s$draws, s$notes)
  else src <- sub("^vanishing tetrads: ", "", paste(trimws(src), collapse = " "))
  rest <- c(if (!tt) (if (!is.null(s$seed)) sprintf("seed %s", format(s$seed)) else "seed not set"),
            if (!tt && !is.null(s$reps) && s$reps > 1L) sprintf("reps %d", s$reps),
            if (!is.null(redraws) && redraws > 0L)
              sprintf("selection repeated with %d fresh set(s) of draws", redraws))
  run <- paste(c(if (length(src)) paste0("vanishing tetrads: ", src),
                 gsub(" ", "~", rest, fixed = TRUE)), collapse = "; ")
  run <- if (nzchar(run)) gsub("~", " ", .wrap(run, first = " ", exdent = 3L), fixed = TRUE)
  c("Settings", .wrap(paste(s$vars, collapse = ", "),
                      first = sprintf(" variables (%d): ", length(s$vars)), exdent = 3L),
    run,
    if (!is.null(s$tol) && !.tol_is_default(s$tol)) .tol_lines(s$tol), extra)
}

## Tetrad tables -----------------------------------------------------------------

## Columns "trivial?" and `implied` only when they are not empty.
.tetrad_tab <- function(tb, extra = character(0), trivial = TRUE) {
  ref <- c(tb$value, tb$se)   # the same decimals for value and se
  out <- data.frame(tetrad = tb$tetrad, value = .fmt_num(tb$value, ref), se = .fmt_num(tb$se, ref),
                    z = .fmt_stat(tb$z), p = .fmt_p(tb$p), stringsAsFactors = FALSE)
  if (!is.null(tb$implied) && !all(is.na(tb$implied))) {
    imp <- .fmt_num(tb$implied, ref = ref)
    if (any(suppressWarnings(as.numeric(imp)) != 0, na.rm = TRUE)) out$implied <- imp
  }
  for (e in extra) out[[e]] <- tb[[e]]
  if (trivial && !is.null(tb$trivial) && any(tb$trivial, na.rm = TRUE))
    out[["trivial?"]] <- .trivial_value(tb$trivial, tb$trivial_all)
  .tab_lines(out, left = c("tetrad", extra, "trivial?"))
}
.trivial_value <- function(trivial, trivial_all = NULL) {
  if (is.null(trivial_all)) return(ifelse(trivial, "yes", ""))
  ifelse(trivial_all, "all four", ifelse(trivial, "yes", ""))
}

.trivial_legend <- function(all_four = TRUE, column = TRUE, type = "cov") {
  .wrap(paste0(if (column) "trivial? = " else "", "possibly trivially vanishing ",
               "(Bollen & Ting, 2000); see ?cta",
               if (all_four) paste0("; all four = all four ",
                                    if (identical(type, "cor")) "correlations" else "covariances",
                                    " near zero") else ""),
        first = " ", exdent = 3L)
}

## untested possibly trivial tetrads are counted, not listed
.untested_line <- function(n, nested = FALSE) {
  if (!n) return(character(0))
  .wrap(sprintf("possibly trivial, %s: %d; see summary(all = TRUE)",
                if (nested) "untested by a model implying it" else
                  "implied but not tested", n), first = " ", exdent = 3L)
}

.kelley <- "t(g,h,i,j) = s_gh*s_ij - s_gi*s_hj"
.kelley_for <- function(type)
  if (identical(type, "cor")) "t(g,h,i,j) = r_gh*r_ij - r_gi*r_hj" else .kelley

## cta (and tetrad_test) ----------------------------------------------------------

.is_tetrad_test <- function(x) identical(x$settings$model_input, "tetrads")

## tetrad_test(): the number of variables in the tetrads
.tetrad_vars <- function(labels)
  length(unique(unlist(strsplit(gsub("^t[(]|[)]$", "", labels), ",", fixed = TRUE))))

.cta_trivial_flag <- function(x) {
  tab <- x$table
  if (is.null(tab$trivial)) return(character(0))
  ## every supplied tetrad is tested
  if (.is_tetrad_test(x))
    return(.trivial_flag(list(if (any(tab$trivial))
      sprintf("%d of %d supplied", sum(tab$trivial), length(tab$trivial)))))
  if (is.null(tab$vanishing)) return(character(0))
  van <- tab[tab$vanishing, , drop = FALSE]
  .trivial_flag(list(.trivial_count(van$trivial[van$nonredundant], van$trivial)))
}

#' @export
print.cta <- function(x, ...) {
  s <- x$settings; tt <- .is_tetrad_test(x)
  cat(if (tt) "Tetrad test of user-specified tetrads" else
    "Confirmatory tetrad analysis", " (semCTA ", s$version, ")\n\n", sep = "")
  if (tt) {
    .say(.setting_line(x$N, .tetrad_vars(x$table$tetrad), s$type, s$dist,
                       what = "variables in the tetrads"),
         sprintf("  Tetrads tested: %d (supplied)", x$df))
  } else {
    .say(.setting_line(x$N, length(s$vars), s$type, s$dist),
         sprintf("  Vanishing tetrads: %d; nonredundant (tested): %d", x$n_vanishing, x$df))
  }
  cat("\n")
  if (is.na(x$chisq)) {
    cat("  The model implies no vanishing tetrads: nothing to test.\n")
  } else {
    .cat_lines(.tab_lines(data.frame(chisq = .fmt_stat(x$chisq), df = x$df,
                                     p = .fmt_p(x$pvalue))))
    if (nrow(x$reps) > 1L)
      .say(sprintf("  Over %d nonredundant sets: chisq min %.3f, median %.3f, max %.3f",
                   nrow(x$reps), min(x$reps$chisq), stats::median(x$reps$chisq), max(x$reps$chisq)))
  }
  cat("\n")
  .cat_lines(.note_flags(s$notes, c(.cta_trivial_flag(x), .tol_flag(s$tol))))
  cat(.pointer(if (tt) "tetrad_test" else "cta"), sep = "\n")
  invisible(x)
}

#' Summarise a confirmatory tetrad analysis
#'
#' `summary()` methods for the results of [cta()], [tetrad_test()],
#' [cta_nested()], [cta_boot()], [cta_power()] and [implied_tetrads()].
#' `print()` shows the test in a few lines; `summary()` adds the tested
#' tetrads, notes about the analysis and the settings.
#'
#' In the tetrad tables `value` is the sample tetrad
#' \eqn{s_{gh} s_{ij} - s_{gi} s_{hj}}{s_gh s_ij - s_gi s_hj} of covariances
#' (\eqn{r_{gh} r_{ij} - r_{gi} r_{hj}}{r_gh r_ij - r_gi r_hj} of correlations
#' for `type = "cor"` and ordinal data), `se` its
#' standard error, `z = value / se` and `p` the two-sided p-value. `trivial?`
#' marks tetrads that possibly vanish trivially (see [cta()]).
#'
#' @param object A result of one of the functions above.
#' @param all List all model-implied vanishing tetrads: for [cta()] instead
#'   of the tested ones, for [cta_nested()] in addition to them (those of the
#'   more restrictive model), for [implied_tetrads()] instead of the
#'   nonredundant set. Ignored for [tetrad_test()], [cta_boot()] and
#'   [cta_power()].
#' @param ... Ignored.
#' @return The object, invisibly.
#' @examples
#' d <- subset(media_use_sim, truth == "reflective", select = -truth)
#' m <- "F =~ tv + paper + web + social\n know ~ F\n talk ~ F\n know ~~ talk"
#' r <- cta(m, data = d, seed = 1)
#' summary(r)
#' @export
summary.cta <- function(object, all = FALSE, ...) {
  x <- object; s <- x$settings; tt <- .is_tetrad_test(x)
  .say(paste0(if (tt) "Tetrad test of user-specified tetrads" else "Confirmatory tetrad analysis",
              ": summary (semCTA ", s$version, ")"), "",
       paste0("Test (", if (s$type == "cov") "covariances" else "correlations", ", ",
              .dist_text(s$dist), ")"))
  if (is.na(x$chisq)) {
    cat("  The model implies no vanishing tetrads: nothing to test.\n")
  } else {
    tb <- data.frame(chisq = .fmt_stat(x$chisq), df = x$df, p = .fmt_p(x$pvalue), N = format(x$N))
    if (!tt) { tb$vanishing <- x$n_vanishing; tb$nonredundant <- x$df }
    .cat_lines(.tab_lines(tb))
    if (nrow(x$reps) > 1L) {
      r <- x$reps
      .cat_lines(.wrap(sprintf(paste0("%d nonredundant sets (set 1: order of the variables): ",
                                      "chisq min %.3f, median %.3f, max %.3f; p %s to %s"),
                               nrow(r), min(r$chisq), stats::median(r$chisq), max(r$chisq),
                               .fmt_p(min(r$pvalue)), .fmt_p(max(r$pvalue))),
                       first = " ", exdent = 3L))
    }
  }
  tab <- x$table
  van <- if (!is.null(tab$vanishing)) tab[tab$vanishing, , drop = FALSE] else tab[0L, , drop = FALSE]
  zv <- x$diagnostics$zero_variance
  show_all <- all && !tt && nrow(van)
  rows <- NULL
  if (nrow(x$tetrads) && !show_all) {
    rows <- if (tt) tab else tab[match(x$tetrads$tetrad, tab$tetrad), , drop = FALSE]
    .say("", paste0("Tetrads tested (", .kelley_for(s$type), ")"))
    .cat_lines(.tetrad_tab(rows))
  }
  ## all model-implied vanishing tetrads, instead of the tested ones
  if (show_all) {
    van$tested <- ifelse(van$nonredundant, "yes", ifelse(van$tetrad %in% zv, "zero var", ""))
    .say("", sprintf("All model-implied vanishing tetrads (%d; %s)", nrow(van), .kelley_for(s$type)))
    if (any(van$tested == "zero var"))
      .say(" tested: zero var = zero variance, not testable")
    .cat_lines(.tetrad_tab(van, extra = "tested"))
  }
  ## possibly trivial tetrads: a one-line legend when a table shown has the
  ## column, and a count of the untested ones
  shown <- c(if (show_all) .trivial_value(van$trivial, van$trivial_all),
             if (!is.null(rows)) .trivial_value(rows$trivial, rows$trivial_all))
  leg <- if (any(shown %in% c("yes", "all four")))
    .trivial_legend(all_four = any(shown == "all four"), type = s$type)
  if (!tt && !show_all && nrow(van) && !is.null(van$trivial))
    leg <- c(leg, .untested_line(sum(van$trivial & !van$nonredundant, na.rm = TRUE)))
  .cat_lines(.gap(leg))
  d <- x$diagnostics
  if (length(d$coincidences))
    .cat_lines(c("", .label_block("Vanished at some but not all random draws (not implied):",
                                  d$coincidences)))
  if (length(d$vanish_at_estimates_only))
    .cat_lines(c("", .label_block("Vanishing at the estimates only (special subset):",
                                  d$vanish_at_estimates_only)))
  .cat_lines(.gap(.note_block(s$notes, type = s$type)))
  cat("\n")
  .cat_lines(.settings_block(s, redraws = d$redraws))
  invisible(object)
}

## cta_nested -----------------------------------------------------------------------

.nested_test_tab <- function(x, vanishing = FALSE) {
  tb <- x$test
  out <- data.frame(model = tb$model, chisq = .fmt_stat(tb$chisq), df = tb$df,
                    p = .fmt_p(tb$pvalue), stringsAsFactors = FALSE)
  out$p[is.na(tb$pvalue) & tb$df == 0L] <- "-"
  if (vanishing) out$vanishing <- c(x$n_vanishing[["more"]], x$n_vanishing[["fewer"]], "")
  .tab_lines(out, left = "model")
}

.nested_trivial_flag <- function(x) {
  d <- x$diagnostics; tm <- x$tetrads_more; tl <- x$tetrads_fewer
  if (!length(d$trivial_more) && !length(d$trivial_fewer)) return(character(0))
  sprintf("possibly trivial: M %d of %d tested, L %d of %d tested; see summary()",
          sum(tm$tetrad %in% d$trivial_more), nrow(tm), sum(tl$tetrad %in% d$trivial_fewer),
          nrow(tl))
}

## Notes that name the model when M and L come from different inputs.
.nested_models <- function(x) {
  info <- attr(x, "semCTA_boot")
  if (is.null(info) || length(info$models) < 2L) return(NULL)
  info$models
}
.nested_notes <- function(x) {
  n <- x$settings$notes; mo <- .nested_models(x)
  if (is.null(mo) || !length(n)) return(n)
  lab <- c("more restrictive model (M)", "less restrictive model (L)")
  zv <- vapply(mo, function(m) length(m$zero_var), integer(1))
  iz <- grep("^[0-9]+ vanishing tetrad[(]s[)] have zero first-order", n)
  for (i in iz) {
    k <- which(zv == as.integer(sub("^([0-9]+) .*$", "\\1", n[i])))
    if (length(k) == 1L) n[i] <- sub("under the model", paste("under the", lab[k]), n[i], fixed = TRUE)
  }
  km <- vapply(mo, function(m) identical(m$kind, "matrix"), logical(1))
  if (sum(km) == 1L)
    n <- sub("^Vanishing tetrads were read",
             paste("Vanishing tetrads of", c("M", "L")[km], "were read"), n)
  n
}
.nested_src <- function(x) {
  mo <- .nested_models(x)
  if (is.null(mo)) return(NULL)
  src <- vapply(mo, function(m) .src_text(m$kind, length(m$R), x$settings$notes), character(1))
  if (identical(src[1L], src[2L])) return(NULL)
  .wrap(sprintf("M %s; L %s", src[1L], src[2L]), first = " vanishing tetrads: ", exdent = 3L)
}

#' @export
print.cta_nested <- function(x, ...) {
  s <- x$settings
  cat("Nested confirmatory tetrad test (semCTA ", s$version, ")\n\n", sep = "")
  .say(.setting_line(x$N, length(s$vars), s$type, s$dist),
       sprintf("  Vanishing tetrads: M %d, L %d", x$n_vanishing[["more"]], x$n_vanishing[["fewer"]]),
       if (x$swapped) "  Models swapped: the first argument implied fewer vanishing tetrads")
  cat("\n")
  .cat_lines(.nested_test_tab(x))
  if (nrow(x$reps) > 1L)
    .say(sprintf("  Over %d sets: difference min %.3f, median %.3f, max %.3f",
                 nrow(x$reps), min(x$reps$T_diff), stats::median(x$reps$T_diff), max(x$reps$T_diff)))
  cat("\n")
  .cat_lines(.note_flags(.nested_notes(x), c(.nested_trivial_flag(x), .tol_flag(s$tol))))
  cat(.pointer("cta_nested"), sep = "\n")
  invisible(x)
}

#' @rdname summary.cta
#' @export
summary.cta_nested <- function(object, all = FALSE, ...) {
  x <- object; s <- x$settings
  .say(paste0("Nested confirmatory tetrad test: summary (semCTA ", s$version, ")"), "",
       sprintf("Test (N = %s; %s, %s)", format(x$N),
               if (s$type == "cov") "covariances" else "correlations", .dist_text(s$dist)))
  .cat_lines(.nested_test_tab(x, vanishing = TRUE))
  if (x$swapped) .say(" The models were swapped: the first argument implied fewer vanishing tetrads.")
  if (nrow(x$reps) > 1L) {
    r <- x$reps
    .cat_lines(.wrap(sprintf(paste0("%d subset-consistent sets (set 1: order of the variables): ",
                                    "chisq M %.3f to %.3f, L %.3f to %.3f, difference %.3f to %.3f ",
                                    "(median %.3f)"),
                             nrow(r), min(r$T_more), max(r$T_more), min(r$T_fewer),
                             max(r$T_fewer), min(r$T_diff), max(r$T_diff), stats::median(r$T_diff)),
                     first = " ", exdent = 3L))
  }
  tm <- x$tetrads_more
  d <- x$diagnostics
  if (nrow(tm)) {
    tm$p <- 2 * stats::pnorm(-abs(tm$z))
    tm$in_L <- ifelse(tm$tetrad %in% x$tetrads_fewer$tetrad, "yes", "")
    .say("", paste0("Tetrads tested (", .kelley_for(s$type), ")"),
         " M tests all of them, L those with in_L = yes")
    .cat_lines(.tetrad_tab(tm, extra = "in_L"))
  }
  if (all) {
    info <- attr(x, "semCTA_boot")
    .say("", "All vanishing tetrads of the more restrictive model")
    if (is.null(info) || length(info$models) < 2L) {
      .say(" not available: the attribute 'semCTA_boot' of the result was removed")
    } else {
      lab <- function(k) .tet_labels(info$tets[k, , drop = FALSE], info$vars)
      vm <- lab(info$models[[1L]]$vanish)
      at <- data.frame(tetrad = vm, implied_by = ifelse(vm %in% lab(info$models[[2L]]$vanish),
                                                        "M, L", "M"),
                       tested_by = ifelse(vm %in% x$tetrads_fewer$tetrad, "M, L",
                                          ifelse(vm %in% tm$tetrad, "M", "")),
                       stringsAsFactors = FALSE)
      zvm <- lab(info$models[[1L]]$zero_var)
      if (length(zvm)) at$tested_by[at$tested_by == "" & at$tetrad %in% zvm] <- "zero var"
      if (length(d$trivial_more)) at[["trivial?"]] <- ifelse(at$tetrad %in% d$trivial_more, "yes", "")
      .cat_lines(.wrap(sprintf(paste0("%d tetrads; implied_by: the model(s) implying it; tested_by: ",
                                      "the model(s) testing it%s"), nrow(at),
                               if (length(zvm)) " (zero var = zero variance, not testable)" else ""),
                       first = " ", exdent = 1L))
      .cat_lines(.tab_lines(at, left = names(at)))
    }
  }
  ## one-line legend when a table shown has the column "trivial?"
  leg <- if ((all && length(d$trivial_more) > 0L) || (nrow(tm) > 0L && any(tm$trivial, na.rm = TRUE)))
    .trivial_legend(all_four = nrow(tm) && !is.null(tm$trivial_all) &&
                      any(tm$trivial_all & tm$tetrad %in% d$trivial_more, na.rm = TRUE),
                    type = s$type)
  if (!all) {
    unM <- setdiff(d$trivial_more, tm$tetrad)
    unL <- setdiff(setdiff(d$trivial_fewer, x$tetrads_fewer$tetrad), unM)
    leg <- c(leg, .untested_line(length(unM) + length(unL), nested = TRUE))
  }
  .cat_lines(.gap(leg))
  .cat_lines(.gap(.note_block(.nested_notes(x), type = s$type)))
  cat("\n")
  .cat_lines(.settings_block(s, redraws = d$redraws, src = .nested_src(x),
                             extra = if (any(d$consistent_search))
                               .line(" subset-consistent set found by the search (diagnostics$consistent_search)")))
  invisible(object)
}

## cta_power ----------------------------------------------------------------------

.power_tab <- function(x) {
  pw <- x$power
  .tab_lines(data.frame(N = format(pw$N), ncp = .fmt_stat(pw$ncp), df = pw$df,
                        crit = .fmt_stat(pw$crit), power = .fmt_prop(pw$power)))
}

#' @export
print.cta_power <- function(x, ...) {
  s <- x$settings
  cat("Power of the confirmatory tetrad test (semCTA ", s$version, ")\n\n", sep = "")
  .say(sprintf("  alpha = %s; df = %d; %d variables; tetrads of %s; normal theory",
               sub("^0[.]", ".", format(x$alpha)), x$power$df[1L], length(s$vars),
               if (s$type == "cov") "covariances" else "correlations"))
  cat("\n")
  .cat_lines(.power_tab(x))
  if (nrow(x$reps) > 1L)
    .say(sprintf("  Over %d nonredundant sets (N = %s): ncp min %.3f, median %.3f, max %.3f",
                 nrow(x$reps), format(x$power$N[1L]), min(x$reps$ncp), stats::median(x$reps$ncp),
                 max(x$reps$ncp)))
  cat("\n")
  .cat_lines(.note_flags(s$notes, .tol_flag(s$tol)))
  cat(.pointer("cta_power"), sep = "\n")
  invisible(x)
}

#' @rdname summary.cta
#' @export
summary.cta_power <- function(object, ...) {
  x <- object; s <- x$settings
  .say(paste0("Power of the confirmatory tetrad test: summary (semCTA ", s$version, ")"), "")
  ## Sigma_a satisfying the model: tetrad values are rounding error, shown as 0
  noise <- is.finite(x$ncp_per_obs) && x$ncp_per_obs <= 1e-20
  .say(sprintf("Power (alpha = %s; ncp = N t_a' Sigma_tt^-1 t_a = N x %s)",
               sub("^0[.]", ".", format(x$alpha)),
               if (noise) "0" else sprintf("%.4g", x$ncp_per_obs)),
       if (noise) " Sigma_a satisfies the model up to rounding error: no power above alpha.")
  .cat_lines(.power_tab(x))
  if (nrow(x$reps) > 1L) {
    r <- x$reps
    .cat_lines(.wrap(sprintf("%d nonredundant sets at N = %s: ncp %.3f to %.3f (median %.3f), power %s to %s",
                             nrow(r), format(x$power$N[1L]), min(r$ncp), max(r$ncp),
                             stats::median(r$ncp), .fmt_prop(min(r$power)), .fmt_prop(max(r$power))),
                     first = " ", exdent = 3L))
  }
  .say("", "Tetrads tested, with their values in the alternative matrix (value_alt)")
  va <- x$tetrads$value_alt
  .cat_lines(.tab_lines(data.frame(tetrad = x$tetrads$tetrad,
                                   value_alt = if (noise) .fmt_num(0 * va) else .fmt_num(va)),
                        left = "tetrad"))
  .cat_lines(.gap(.note_block(s$notes, type = s$type)))
  cat("\n")
  .cat_lines(.settings_block(s))
  invisible(object)
}

## implied_tetrads ----------------------------------------------------------------

.vars_line <- function(vars) {
  l <- sprintf("  Variables (%d): %s", length(vars), paste(vars, collapse = ", "))
  if (nchar(l) <= .out_width() - 2L) return(l)
  sprintf("  Variables: %d (listed by summary())", length(vars))
}

#' @export
print.cta_implied <- function(x, ...) {
  s <- x$settings
  cat("Model-implied vanishing tetrads (semCTA ", s$version, ")\n\n", sep = "")
  .say(.vars_line(x$vars),
       sprintf("  Tetrads: %d; vanishing: %d; nonredundant: %d", x$n_tetrads, x$n_vanishing, x$df))
  if (x$df) {
    nr <- x$vanishing$tetrad[x$vanishing$nonredundant]
    cat("\n")
    cat("  Nonredundant set (chosen in the order of the variables):\n")
    ## at most 8 labels in at most 4 lines (long variable names: fewer labels)
    for (k in min(8L, length(nr)):1L) {
      lab <- .wrap(.label_list(nr, max = k), first = "    ", exdent = 4L)
      if (length(lab) <= 4L) break
    }
    .cat_lines(lab)
  }
  cat("\n")
  .cat_lines(.note_flags(s$notes, .tol_flag(s$tol)))
  cat(.pointer("implied_tetrads", "tetrads (all = TRUE: all vanishing)"), sep = "\n")
  invisible(x)
}

#' @rdname summary.cta
#' @export
summary.cta_implied <- function(object, all = FALSE, ...) {
  x <- object; s <- x$settings
  .say(paste0("Model-implied vanishing tetrads: summary (semCTA ", s$version, ")"), "",
       sprintf("Tetrads: %d; vanishing: %d; nonredundant: %d", x$n_tetrads, x$n_vanishing, x$df))
  if (x$n_vanishing) {
    v <- x$vanishing
    ## the nonredundant set by default, all vanishing tetrads with all = TRUE
    if (all) {
      .say("", paste0("Vanishing tetrads (", .kelley, ")"),
           " index = positions of g, h, i, j among the variables")
      .cat_lines(.tab_lines(data.frame(tetrad = v$tetrad, index = v$index,
                                       nonredundant = ifelse(v$nonredundant, "yes", "")),
                            left = c("tetrad", "index", "nonredundant")))
    } else if (any(v$nonredundant)) {
      v <- v[v$nonredundant, , drop = FALSE]
      .say("", sprintf("Nonredundant tetrads (%d of %d vanishing; all = TRUE lists all)",
                       nrow(v), x$n_vanishing),
           paste0(" ", .kelley), " index = positions of g, h, i, j among the variables")
      .cat_lines(.tab_lines(data.frame(tetrad = v$tetrad, index = v$index),
                            left = c("tetrad", "index")))
    }
  }
  d <- x$diagnostics
  if (length(d$zero_variance))
    .cat_lines(c("", .label_block("Zero variance, not testable:",
                                  d$zero_variance)))
  if (length(d$coincidences))
    .cat_lines(c("", .label_block("Vanished at some but not all random draws (not implied):",
                                  d$coincidences)))
  .cat_lines(.gap(.note_block(s$notes, type = s$type)))
  cat("\n")
  s$vars <- x$vars
  .cat_lines(.settings_block(s, redraws = d$redraws))
  invisible(object)
}
