# semCTA

Confirmatory tetrad analysis (CTA; Bollen & Ting, 1993, 2000) for models written in
[lavaan](https://lavaan.ugent.be/) syntax.

A tetrad is a difference of products of covariances, `s_gh*s_ij - s_gi*s_hj`. Many
structural equation models imply that some tetrads are zero, and CTA tests these
vanishing tetrads jointly with a chi-square statistic. Because the vanishing tetrads
follow from the model structure alone and no model is estimated, CTA can compare some
models that a likelihood-ratio test cannot, such as some effect versus causal indicator
models whose parameters are not nested, and it can test models that are not identified.

The main functions are `cta()` for one model, `cta_nested()` for two tetrad-nested
models, `cta_boot()` for bootstrap p-values and `cta_power()` for power.

## Installation

```r
install.packages("semCTA")
```

## Example

Union sentiment (Bollen & Ting, 1993, Example 2; N = 173):

```r
library(semCTA)
library(lavaan)

vars <- c("y1", "y2", "y3", "x1", "x2")
S <- matrix(0, 5, 5, dimnames = list(vars, vars))
S[upper.tri(S, diag = TRUE)] <- c(14.610,
                                  -5.250, 11.017,
                                  -8.057, 11.087, 31.971,
                                  -0.482,  0.677,  1.559, 1.021,
                                  -18.857, 17.861, 28.250, 7.139, 215.662)
S[lower.tri(S)] <- t(S)[lower.tri(S)]

union <- "y1 ~ x2
          y2 ~ y1 + x2
          y3 ~ y1 + y2 + x1"
fit <- sem(union, sample.cov = S, sample.nobs = 173)
cta(fit, vars = vars, seed = 1)
```

```
Confirmatory tetrad analysis (semCTA 0.1.0)

  N = 173; 5 variables; tetrads of covariances; normal theory
  Vanishing tetrads: 1; nonredundant (tested): 1

 chisq  df     p
 0.731   1  .393

summary() for details; help: ?cta
```

`vignette("media-use", package = "semCTA")` compares reflective and formative
indicators with simulated data.

## Citation

`citation("semCTA")` gives the package and the method:

Wang, H. (2026). semCTA: Confirmatory Tetrad Analysis for 'lavaan' Models. R package
version 0.1.0.

Bollen, K. A., & Ting, K.-f. (1993). Confirmatory tetrad analysis. *Sociological
Methodology, 23*, 147-175. https://doi.org/10.2307/271009

The application to causal indicators is described in:

Bollen, K. A., & Ting, K.-f. (2000). A tetrad test for causal indicators.
*Psychological Methods, 5*(1), 3-22. https://doi.org/10.1037/1082-989X.5.1.3
