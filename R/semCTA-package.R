#' semCTA: Confirmatory Tetrad Analysis for 'lavaan' Models
#'
#' Confirmatory tetrad analysis (CTA; Bollen & Ting, 1993, 2000) tests the
#' vanishing tetrads that a structural equation model implies. Because the
#' vanishing tetrads follow from the model structure alone and no model is
#' estimated, CTA can compare some models that a likelihood-ratio test
#' cannot, such as some effect (reflective) versus causal (formative)
#' indicator models whose parameters are not nested, and it can test models
#' that are not identified.
#'
#' Main functions: [cta()], [cta_nested()], [cta_boot()], [cta_power()],
#' [implied_tetrads()], [tetrad_test()].
#'
#' @references
#' Bollen, K. A., & Ting, K.-f. (1993). Confirmatory tetrad analysis.
#' *Sociological Methodology, 23*, 147-175. \doi{10.2307/271009}
#'
#' Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
#' *Psychological Methods, 5*(1), 3-22. \doi{10.1037/1082-989X.5.1.3}
#'
#' @keywords internal
"_PACKAGE"
