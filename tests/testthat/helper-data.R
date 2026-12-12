## Published matrices used by the tests (sources below).

## Symmetric matrix from a lower triangle given row-wise (s11, s21, s22, ...),
## the way the papers print matrices.
lower_rowwise <- function(v, nm) {
  p <- length(nm)
  stopifnot(length(v) == p * (p + 1) / 2)
  S <- matrix(0, p, p, dimnames = list(nm, nm))
  S[upper.tri(S, diag = TRUE)] <- v
  S[lower.tri(S)] <- t(S)[lower.tri(S)]
  S
}

## Bollen & Ting (2000) simulation example, SAS listing p. 13, N = 1000.
bt2000_sim <- lower_rowwise(c(2.034,
                              0.113, 1.281,
                              0.510, 0.093, 1.572,
                              0.105, 0.857, 0.447, 1.708,
                              0.998, 0.228, 0.170, 0.345, 1.651), paste0("y", 1:5))

## Bollen & Ting (1993) Example 2, union sentiment, N = 173: matrix p. 167 (and
## Figure 4), results p. 168.
union_S <- lower_rowwise(c(14.610,
                           -5.250, 11.017,
                           -8.057, 11.087, 31.971,
                           -0.482,  0.677,  1.559, 1.021,
                           -18.857, 17.861, 28.250, 7.139, 215.662),
                         c("y1", "y2", "y3", "x1", "x2"))
union_model <- "y1 ~ x2\n y2 ~ y1 + x2\n y3 ~ y1 + y2 + x1"

## Bollen & Ting (1993) Example 4, McArdle & Epstein, N = 204: matrix p. 170, results
## pp. 170-171.
mcardle_S <- lower_rowwise(c(40.628,
                             37.741, 53.568,
                             40.051, 48.500, 60.778,
                             50.643, 63.169, 70.200, 107.869), paste0("y", 1:4))
## Quasi-simplex: the residual variances y1~~y1 ... y4~~y4
## must be stated. With a single indicator per factor lavaan's auto.fix.single
## otherwise fixes them to 0, which specifies the (identified) perfect simplex.
simplex_model <- paste("e1 =~ 1*y1\n e2 =~ 1*y2\n e3 =~ 1*y3\n e4 =~ 1*y4\n e2 ~ e1\n e3 ~ e2\n e4 ~ e3",
                       "y1 ~~ y1\n y2 ~~ y2\n y3 ~~ y3\n y4 ~~ y4", sep = "\n ")
perfect_simplex_model <- "e1 =~ 1*y1\n e2 =~ 1*y2\n e3 =~ 1*y3\n e4 =~ 1*y4\n e2 ~ e1\n e3 ~ e2\n e4 ~ e3"
onefactor4 <- "f =~ y1 + y2 + y3 + y4"

## Bollen & Ting (2000) stress exposure, eq. 21, N = 381.
stress_S <- lower_rowwise(c( 0.325,
                            -0.016,  0.583,
                            -0.094,  0.016,  1.003,
                             0.010, -0.061, -0.035,  0.586),
                          c("health", "work", "finance", "family"))

## Bollen & Ting (2000) life satisfaction, eq. 19, N = 1005.
life_S <- lower_rowwise(c(2.082,
                          0.712, 2.327,
                          0.223, 0.309, 0.324,
                          0.239, 0.366, 0.159, 0.296,
                          0.428, 0.693, 0.277, 0.286, 2.232),
                        c("residence", "hobby", "family", "friends", "health"))

## Bollen & Ting (2000) tolerance, eq. 20, N = 817.
tolerance_S <- lower_rowwise(c(1.284,
                               0.836, 1.324,
                               0.885, 0.715, 1.338,
                               0.877, 0.844, 0.877, 1.442,
                               0.742, 0.573, 0.771, 0.752, 1.287), paste0("y", 1:5))

## Bollen & Ting (2000) political democracy, eq. 22, N = 75. The text calls it the
## matrix of y1-y4 and x1-x3; the printed matrix is in the order x1-x3, y1-y4.
poldem_S <- lower_rowwise(c(0.537,
                            0.990, 2.282,
                            0.823, 1.806, 1.976,
                            0.734, 1.273, 0.911, 6.878,
                            0.619, 1.491, 1.169, 6.251, 15.579,
                            0.786, 1.551, 1.039, 5.838, 5.838, 10.764,
                            1.150, 2.240, 1.838, 6.088, 9.508, 6.687, 11.218),
                          c("x1", "x2", "x3", "y1", "y2", "y3", "y4"))
poldem_effect <- "xi =~ x1 + x2 + x3\n eta =~ y1 + y2 + y3 + y4\n eta ~ xi\n y2 ~~ y4"
poldem_causal <- "eta =~ y1 + y2 + y3 + y4\n eta ~ x1 + x2 + x3\n y2 ~~ y4"

## Bauldry & Bollen (2016) Example 5 (power), hypothesized and alternative matrices.
bb5_vars <- paste0("x", 1:6)
bb5_h <- matrix(c(1.000, 0.490, 0.490, 0.098, 0.098, 0.098,
                  0.490, 1.000, 0.490, 0.098, 0.098, 0.098,
                  0.490, 0.490, 1.000, 0.098, 0.098, 0.098,
                  0.098, 0.098, 0.098, 1.000, 0.490, 0.490,
                  0.098, 0.098, 0.098, 0.490, 1.000, 0.490,
                  0.098, 0.098, 0.098, 0.490, 0.490, 1.000), 6, 6,
                dimnames = list(bb5_vars, bb5_vars))
bb5_a <- matrix(c(1.000, 0.490, 0.490, 0.448, 0.098, 0.098,
                  0.490, 1.000, 0.490, 0.448, 0.098, 0.098,
                  0.490, 0.490, 1.000, 0.448, 0.098, 0.098,
                  0.448, 0.448, 0.448, 1.000, 0.560, 0.560,
                  0.098, 0.098, 0.098, 0.560, 1.000, 0.490,
                  0.098, 0.098, 0.098, 0.560, 0.490, 1.000), 6, 6,
                dimnames = list(bb5_vars, bb5_vars))

## Convert "1-2-3-4" index labels to compact "1234" (p < 10 only).
compact <- function(x) gsub("-", "", x, fixed = TRUE)

## Simulated non-normal data from a one-factor model (fixed seed).
sim_nonnormal <- function(n = 400, p = 5, seed = 11) {
  set.seed(seed)
  f <- stats::rexp(n) - 1
  X <- sapply(seq_len(p), function(i) (0.5 + 0.1 * i) * f + stats::rchisq(n, 3) / 3 - 1)
  colnames(X) <- paste0("v", seq_len(p))
  as.data.frame(X)
}
