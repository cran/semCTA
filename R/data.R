## Data ------------------------------------------------------------------------

#' Simulated data: news channel use and two outcomes
#'
#' Two simulated data sets of N = 500 each, used in
#' `vignette("media-use", package = "semCTA")`: one generated from a
#' reflective (effect-indicator) model and one from a formative
#' (causal-indicator) model of four news channels. The variables were drawn
#' from a multivariate normal distribution with mean 0 and variance 1 and
#' rounded to 6 decimals; the vignette shows the generating code and
#' parameter values.
#'
#' @format A data frame with 1000 rows and 7 columns:
#' \describe{
#'   \item{truth}{factor: the generating model, `"reflective"` or
#'     `"formative"`}
#'   \item{tv, paper, web, social}{use of TV news, newspapers, news websites
#'     and social media for news}
#'   \item{know}{health-and-science news knowledge score}
#'   \item{talk}{how often people talk with others about news}
#' }
#' @source Simulated.
#' @examples
#' d <- subset(media_use_sim, truth == "formative", select = -truth)
#' cta_nested("F =~ tv + paper + web + social\n know ~ F\n talk ~ F\n know ~~ talk",
#'            "eta =~ know + talk\n eta ~ tv + paper + web + social",
#'            data = d, seed = 1)
"media_use_sim"
