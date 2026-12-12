## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
## helpers for the numbers quoted in the text
f3 <- function(x) formatC(x, digits = 3, format = "f")
f2 <- function(x) formatC(x, digits = 2, format = "f")
fp <- function(p)
  if (p < .001) "< .001" else sub("^0", "", formatC(p, digits = 3, format = "f"))
pr <- function(x) sub("^0", "", formatC(x, digits = 3, format = "f"))   # a proportion
## Monte Carlo summary for this vignette (1000 samples per cell)
mc <- read.csv(system.file("extdata", "media_use_mc.csv", package = "semCTA"))
rng <- function(x) paste(pr(min(x)), "to", pr(max(x)))
two <- subset(mc, scenario != "formative_cc")
f2c <- subset(mc, scenario == "formative_cc" & type == "cov")
f2r <- subset(mc, scenario == "formative_cc" & type == "cor")
rcor <- subset(mc, scenario == "reflective" & type == "cor")
r250 <- subset(mc, scenario == "reflective" & N == 250)
mc_ch <- f2c$rej_channels
## A separate check made for this vignette (1000 samples per cell, N = 250 and 500):
## one vs two outcomes, the MIMIC fit and the chi-square difference test.
mx <- read.csv(system.file("extdata", "media_use_mc_extra.csv", package = "semCTA"))
f2x <- subset(mx, scenario == "formative_cc")   # rows N = 250, 500
rx <- subset(mx, scenario == "reflective")

## ----scenarios----------------------------------------------------------------
library(semCTA)

vars <- c("tv", "paper", "web", "social", "know", "talk")
ch <- vars[1:4]

## Reflective scenario: one latent variable F with loadings .70 .60 .55 .50
## (channels) and paths .45 (know) and .40 (talk); all errors uncorrelated.
sigma_reflective <- function() {
  L <- c(.70, .60, .55, .50, .45, .40)
  S <- tcrossprod(L); diag(S) <- 1
  dimnames(S) <- list(vars, vars); S
}
## Formative scenario: correlated channels; eta regressed on the channels
## (weights .35 .30 .25 .20, disturbance variance chosen so that Var(eta) = 1);
## know and talk load on eta (.60, .50).
sigma_formative <- function() {
  Phi <- matrix(c(1, .35, .15, .10,
                  .35, 1, .30, .05,
                  .15, .30, 1, .40,
                  .10, .05, .40, 1), 4, 4)
  g <- c(.35, .30, .25, .20); b <- c(.60, .50)
  S <- matrix(0, 6, 6, dimnames = list(vars, vars))
  S[1:4, 1:4] <- Phi
  S[1:4, 5:6] <- outer(drop(Phi %*% g), b); S[5:6, 1:4] <- t(S[1:4, 5:6])
  S[5:6, 5:6] <- tcrossprod(b); diag(S)[5:6] <- 1
  S
}
sim_teaching <- function(S, N, seed) {
  set.seed(seed)
  X <- matrix(rnorm(N * ncol(S)), N) %*% chol(S)
  colnames(X) <- colnames(S)
  as.data.frame(round(X, 6))
}
d_ref <- sim_teaching(sigma_reflective(), 500, 20261107)
d_for <- sim_teaching(sigma_formative(), 500, 20261108)

## ----shipped------------------------------------------------------------------
all.equal(d_ref, subset(media_use_sim, truth == "reflective", select = -truth),
          check.attributes = FALSE)
all.equal(d_for, subset(media_use_sim, truth == "formative", select = -truth),
          check.attributes = FALSE)

## ----alpha--------------------------------------------------------------------
alpha <- function(d) {
  C <- cov(d); k <- ncol(d)
  k / (k - 1) * (1 - sum(diag(C)) / sum(C))
}
round(c(reflective_data = alpha(d_ref[ch]), formative_data = alpha(d_for[ch])), 3)

## ----models-------------------------------------------------------------------
reflective <- "
  F =~ tv + paper + web + social
  know ~ F
  talk ~ F
  know ~~ talk"
formative <- "
  eta =~ know + talk
  eta ~ tv + paper + web + social"

## ----implied-counts-----------------------------------------------------------
i_cov <- implied_tetrads(reflective, vars = vars, seed = 1)
i_zero <- implied_tetrads(sub("know ~~ talk", "know ~~ 0*talk", reflective),
                          vars = vars, seed = 1)
rbind(with_residual_cov = c(vanishing = i_cov$n_vanishing, df = i_cov$df),
      fixed_to_zero = c(vanishing = i_zero$n_vanishing, df = i_zero$df))

## ----implied------------------------------------------------------------------
i_for <- implied_tetrads(formative, vars = vars, seed = 1)
i_for

## ----ref-nested---------------------------------------------------------------
nt_ref <- cta_nested(reflective, formative, data = d_ref, vars = vars, seed = 1)
nt_ref

## ----ref-sens-----------------------------------------------------------------
nt_ref20 <- cta_nested(reflective, formative, data = d_ref, vars = vars,
                       reps = 20, seed = 2)
nt_ref20
bt_ref <- cta_boot(nt_ref, B = 1000, seed = 31)
bt_ref

## ----ref-cta------------------------------------------------------------------
c(cta = cta(reflective, data = d_ref, vars = vars, seed = 1)$chisq,
  cta_nested = nt_ref$test$chisq[1])

## ----for-nested---------------------------------------------------------------
nt_for <- cta_nested(reflective, formative, data = d_for, vars = vars, seed = 1)
nt_for
bt_for <- cta_boot(nt_for, B = 1000, seed = 31)
bt_for

## ----for-summary--------------------------------------------------------------
summary(nt_for)

## ----channels-----------------------------------------------------------------
onefactor <- "F =~ tv + paper + web + social"
cta(onefactor, data = d_ref[ch], seed = 1)
cta(onefactor, data = d_for[ch], seed = 1)

## ----channels-cfa, include = FALSE--------------------------------------------
## channels-only one-factor CFA chi-square against the saturated model
## (quoted in the last section)
p_cfa <- sapply(list(d_ref, d_for), function(d)
  unname(lavaan::fitMeasures(lavaan::cfa(onefactor, data = d[ch]), "pvalue")))
p_cta <- sapply(list(d_ref, d_for), function(d)
  suppressWarnings(cta(onefactor, data = d[ch], seed = 1))$pvalue)

## ----one-outcome--------------------------------------------------------------
v5 <- vars[1:5]
reflective1 <- "F =~ tv + paper + web + social\n know ~ F"
formative1 <- "eta =~ know\n eta ~ tv + paper + web + social"
nt1_ref <- cta_nested(reflective1, formative1, data = d_ref[v5], vars = v5, seed = 1)
nt1_for <- cta_nested(reflective1, formative1, data = d_for[v5], vars = v5, seed = 1)
print(rbind(reflective_data = nt1_ref$test[3, -1], formative_data = nt1_for$test[3, -1]),
      digits = 4)

## ----outcome-tetrads----------------------------------------------------------
n_outcomes <- function(tetrads)
  vapply(strsplit(tetrads, "[(),]"), function(z) sum(c("know", "talk") %in% z), 0L)
i1 <- implied_tetrads(reflective1, vars = v5, seed = 1)
k1 <- n_outcomes(i1$vanishing$tetrad)
k2 <- n_outcomes(i_cov$vanishing$tetrad)
table(reflective_one_outcome = k1)
table(reflective = k2)
table(formative = n_outcomes(i_for$vanishing$tetrad))
setequal(i_cov$vanishing$tetrad[k2 == 2], i_for$vanishing$tetrad)

## ----lr-test------------------------------------------------------------------
lr_test <- function(d) {
  fit_ref <- lavaan::sem(reflective, data = d)
  fit_for <- lavaan::sem(formative, data = d, fixed.x = FALSE)
  lavaan::lavTestLRT(fit_for, fit_ref)
}
lr_ref <- lr_test(d_ref)
lr_ref
lr_for <- lr_test(d_for)
lr_for

## ----psi-pop------------------------------------------------------------------
fit_pop <- lavaan::sem(formative, sample.cov = sigma_reflective(), sample.nobs = 500,
                       sample.cov.rescale = FALSE, fixed.x = FALSE)
lavaan::lavInspect(fit_pop, "est")$psi["eta", "eta"]

