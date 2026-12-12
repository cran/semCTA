## Values printed in the literature.

test_that("Bollen & Ting (2000) simulation example: Table 1 and Table 2", {
  g <- c(1,1,1,1,1,1,1,1,1,1,1,1,2,2,2); h <- c(2,2,3,2,2,3,2,2,4,3,3,4,3,3,4)
  i <- c(3,4,4,3,5,5,4,5,5,4,5,5,4,5,5); j <- c(4,3,2,5,3,2,5,4,2,5,4,3,5,4,3)
  value <- c(-0.38656, 0.04075, 0.42731, -0.09707, -0.07360, 0.02347, 0.01505, -0.81630,
             -0.83135, 0.15810, -0.27016, -0.42826, -0.11361, -0.06983, 0.04377)
  tval <- c(-6.5116, 2.0206, 7.6457, -4.2012, -1.7135, 0.4765, 1.1543, -10.6463,
            -10.9048, 5.3569, -4.2543, -7.3344, -2.6156, -3.2350, 0.9458)
  labs <- sprintf("t(y%d,y%d,y%d,y%d)", g, h, i, j)
  one <- t(sapply(labs, function(l) {
    r <- quiet(tetrad_test(l, sample.cov = bt2000_sim, sample.nobs = 1000))
    c(r$tetrads$value, r$tetrads$z)
  }))
  ## three values (IDs 3, 7 and 13) are exact halves at 5 decimals
  expect_lte(max(abs(one[, 1] - value)), 0.5e-5 + 1e-12)
  expect_equal(unname(round(one[, 2], 4)), tval)
  r <- tetrad_test(labs[c(1, 2, 4, 6, 10)], sample.cov = bt2000_sim, sample.nobs = 1000)
  expect_equal(round(r$chisq, 2), 64.13)
  expect_equal(r$df, 5)
  expect_lt(r$pvalue, .001)
  full <- cta("F =~ y1 + y2 + y3 + y4 + y5", sample.cov = bt2000_sim, sample.nobs = 1000,
              seed = 1)
  expect_equal(c(full$df, full$n_vanishing), c(5, 15))
})

test_that("Bollen & Ting (1993) Example 2, union sentiment: T = 0.73, df 1, p .39; LR 1.26", {
  fit <- lavaan::sem(union_model, sample.cov = union_S, sample.nobs = 173)
  expect_equal(round(as.numeric(lavaan::fitMeasures(fit, c("chisq", "df"))), 2), c(1.26, 3))
  for (r in list(cta(fit, seed = 1),
                 cta(union_model, sample.cov = union_S, sample.nobs = 173, seed = 1),
                 cta(fit, vars = colnames(union_S), seed = 2, reps = 5))) {
    expect_equal(round(c(r$chisq, r$pvalue), 2), c(0.73, 0.39))
    expect_equal(c(r$df, r$n_vanishing), c(1, 1))
  }
})

test_that("Bollen & Ting (1993) Example 4, McArdle & Epstein: 1.12 / 5.42 / 4.30", {
  s <- cta(simplex_model, sample.cov = mcardle_S, sample.nobs = 204, seed = 1)
  expect_equal(round(c(s$chisq, s$pvalue), 2), c(1.12, 0.29))
  expect_equal(s$df, 1)
  o <- cta(onefactor4, sample.cov = mcardle_S, sample.nobs = 204, seed = 1)
  expect_equal(round(c(o$chisq, o$pvalue), 2), c(5.42, 0.07))
  expect_equal(o$df, 2)
  n <- cta_nested(onefactor4, simplex_model, sample.cov = mcardle_S, sample.nobs = 204, seed = 1)
  expect_equal(round(n$test$chisq, 2), c(5.42, 1.12, 4.30))
  expect_equal(n$test$df, c(2, 1, 1))
  ## the perfect simplex has the same vanishing tetrads
  p <- cta(perfect_simplex_model, sample.cov = mcardle_S, sample.nobs = 204, seed = 1)
  expect_equal(p$chisq, s$chisq, tolerance = 1e-12)
})

test_that("Bollen & Ting (2000) stress exposure: T = 2.9 (df 2, p .24); LR 3.8", {
  expect_warning(r <- cta("F =~ health + work + finance + family", sample.cov = stress_S,
                          sample.nobs = 381, seed = 1, reps = 4), "trivially vanishing")
  expect_equal(round(r$chisq, 1), 2.9)
  expect_equal(round(r$chisq, 4), 2.8518)
  expect_equal(r$df, 2)
  expect_equal(round(r$pvalue, 2), 0.24)
  fit <- lavaan::cfa("F =~ health + work + finance + family", sample.cov = stress_S,
                     sample.nobs = 381)
  expect_equal(round(as.numeric(lavaan::fitMeasures(fit, "chisq")), 1), 3.8)
  ## p. 16: four of the six correlations are not significant (tested here through
  ## the covariances)
  z <- stress_S[semCTA:::.all_pairs(4)] / sqrt(diag(semCTA:::.gamma_normal_cov(stress_S)) / 381)
  expect_equal(sum(abs(z) < qnorm(.975)), 4)
})

test_that("Bollen & Ting (1993) Example 1 (Table 1 set, df 8), T = 8.48 of Bollen & Ting (1998, p. 98)", {
  skip_on_cran()
  it <- implied_tetrads(m_sym_ang, vars = x6, seed = 1)
  expect_identical(c(it$n_vanishing, it$df), c(27L, 8L))
  tab <- c("1234","1423","1342","1235","1523","1352","1236","1623","1362","1452","1462","1562",
           "1453","1463","1563","1456","1645","1564","2453","2463","2563","2456","2645","2564",
           "3456","3645","3564")
  ktab <- vapply(tab, function(s)
    tetrad_key(sprintf("t(%s)", paste(x6[as.integer(strsplit(s, "")[[1]])], collapse = ",")), x6), "")
  kpkg <- vapply(it$vanishing$tetrad, tetrad_key, "", v = x6)
  expect_setequal(unname(ktab), unname(kpkg))
  expect_true(all(vapply(pr8, tetrad_key, "", v = x6) %in% kpkg))
  tt <- tetrad_test(pr8, sample.cov = S1, sample.nobs = 138)
  expect_identical(tt$df, 8L)
  expect_equal(round(tt$chisq, 4), 8.4648)
  expect_equal(round(quiet(cta(m_sym_ang, sample.cov = S1, sample.nobs = 138, seed = 1))$chisq, 4),
               8.4648)
  ## the 8.48 printed by Bollen & Ting (1998, p. 98) lies within the rounding of the
  ## matrix printed by Bollen & Ting (1993, p. 165), whose tetrad test there is the
  ## ADF value 6.71
  set.seed(19980098)
  pert <- replicate(500, {
    E <- matrix(0, 6, 6); E[lower.tri(E, diag = TRUE)] <- runif(21, -.0005, .0005)
    E <- E + t(E) - diag(diag(E)); dimnames(E) <- dimnames(S1)
    tetrad_test(pr8, sample.cov = S1 + E, sample.nobs = 138)$chisq
  })
  expect_equal(round(range(pert), 4), c(8.4365, 8.4897))
  ## printed ncp 1.45 gives power .11
  expect_equal(round(pchisq(qchisq(.95, 8), 8, ncp = 1.45, lower.tail = FALSE), 4), 0.1057)
})

test_that("Hipp, Bauer & Bollen (2005): df 14 / 12 from the printed matrices and Figure 1", {
  v <- paste0("y", 1:7)
  imp1 <- lower_rowwise(c(0.51479341,
    0.1928794, 0.49057623,
    0.27620327, 0.28052742, 0.91994148,
    0.31287078, 0.31776899, 0.45504514, 1.01303695,
    0.25483948, 0.25882916, 0.37064332, 0.41984828, 0.73014457,
    0.22667554, 0.2302243, 0.32968117, 0.37344817, 0.30418096, 0.95060927,
    0.11762292, 0.11946439, 0.17107299, 0.19378388, 0.15784082, 0.14039683, 0.51648281), v)
  imp2 <- lower_rowwise(c(0.51426886,
    0.26890206, 0.48999186,
    0.3228337, 0.34913667, 0.9181711,
    0.25950637, 0.28064973, 0.3369375, 1.01242516,
    0.21699421, 0.23467387, 0.28174062, 0.55646871, 0.73400267,
    0.16513136, 0.17858548, 0.21440301, 0.42346952, 0.35409702, 0.95137942,
    0.13404366, 0.1449649, 0.17403941, 0.18368124, 0.1535907, 0.11688165, 0.51648949), v)
  i1 <- quiet(implied_tetrads(imp1)); i2 <- quiet(implied_tetrads(imp2))
  expect_identical(c(i1$n_vanishing, i1$df, i2$n_vanishing, i2$df), c(105L, 14L, 51L, 12L))
  k1 <- vapply(i1$vanishing$tetrad, tetrad_key, "", v = v)
  k2 <- vapply(i2$vanishing$tetrad, tetrad_key, "", v = v)
  expect_true(all(k2 %in% k1))
  ms <- list(one = "g =~ y1 + y2 + y3 + y4 + y5 + y6 + y7",
             two = "serv =~ y1 + y2 + y3 + y4\n pol =~ y4 + y5 + y6 + y7",
             cross = "serv =~ y1 + y2 + y3 + y4 + y5\n pol =~ y4 + y5 + y6 + y7",
             cerr = "serv =~ y1 + y2 + y3 + y4 + y5\n pol =~ y4 + y5 + y6 + y7\n y3 ~~ y4")
  its <- lapply(ms, function(m) implied_tetrads(m, vars = v, seed = 1))
  expect_identical(vapply(its, function(x) x$df, 1L), c(one = 14L, two = 12L, cross = 10L, cerr = 9L))
  ks <- lapply(its, function(x) vapply(x$vanishing$tetrad, tetrad_key, "", v = v))
  expect_true(all(ks$two %in% ks$one) && all(ks$cross %in% ks$two) && all(ks$cerr %in% ks$cross))
  expect_setequal(unname(ks$one), unname(k1))
  ## the printed second matrix puts the item loading on both factors last
  i7 <- implied_tetrads("A =~ y1 + y2 + y3 + y7\n B =~ y4 + y5 + y6 + y7", vars = v, seed = 1)
  expect_setequal(unname(vapply(i7$vanishing$tetrad, tetrad_key, "", v = v)), unname(k2))
})

test_that("Bollen & Ting (1998, p. 95): political democracy models 10a, 10b and 10a vs 10b", {
  r <- cta(m10b, data = PD, seed = 1)
  expect_equal(r$chisq, 8.943152, tolerance = 1e-6)
  expect_identical(r$df, 13L)
  n <- cta_nested(m10a, m10b, data = PD, seed = 1)
  ## p. 95 prints 16.13, 8.94 and 7.19 on 19 / 13 / 6 df; only 8.94 is reproduced
  ## here, and 16.13 and 7.19 come from another nonredundant set of 10a (they lie
  ## within the range over random sets)
  expect_equal(n$test$chisq, c(16.040201, 8.943152, 7.097049), tolerance = 1e-6)
  expect_identical(n$test$df, c(19L, 13L, 6L))
})

test_that("Bollen & Ting (1993) Example 3 (N = 2000): df, nesting and T", {
  it <- lapply(m_xl, function(m) implied_tetrads(m, vars = xy_vars, seed = 1))
  expect_identical(vapply(it, function(x) x$df, integer(1)), c(a = 6L, b = 6L, c = 7L))
  expect_identical(vapply(it, function(x) x$n_vanishing, integer(1)), c(a = 15L, b = 15L, c = 19L))
  k <- lapply(it, function(x) vapply(x$vanishing$tetrad, tetrad_key, "", v = xy_vars))
  expect_true(all(k$a %in% k$c) && all(k$b %in% k$c))
  Tc <- vapply(m_xl, function(m) cta(m, sample.cov = R3, sample.nobs = 2000, type = "cor",
                                     seed = 1)$chisq, 0)
  expect_equal(unname(round(Tc, 4)), c(2.7583, 3.2704, 3.3911))
  ## printed 2.76, 3.26 and 3.39; models a and c reproduce, model b gives 3.27 with this set
  expect_equal(unname(round(Tc[c("a", "c")], 2)), c(2.76, 3.39))
  nd <- lapply(c("a", "b"), function(m)
    cta_nested(m_xl$c, m_xl[[m]], sample.cov = R3, sample.nobs = 2000, type = "cor", seed = 1)$test)
  expect_equal(round(vapply(nd, function(t) t$chisq[3], 0), 4), c(0.6328, 0.1205))
  expect_identical(vapply(nd, function(t) as.integer(t$df[3]), 1L), c(1L, 1L))
})

test_that("Bauldry & Bollen (2016) Example 5: ncp 14.3187, df 8, power .77654", {
  s <- c("t(x1,x2,x3,x4)", "t(x1,x2,x3,x5)", "t(x1,x2,x3,x6)", "t(x1,x3,x4,x2)",
         "t(x1,x3,x5,x2)", "t(x1,x4,x6,x2)", "t(x1,x6,x4,x5)", "t(x2,x4,x5,x6)")
  expect_warning(r <- tetrad_test(s, sample.cov = bb5_a, sample.nobs = 100, type = "cor"),
                 "4 of 8 supplied")
  expect_equal(round(c(r$chisq, r$pvalue), 4), c(14.3187, 0.0738))
  expect_equal(r$df, 8)
  expect_equal(round(pchisq(qchisq(.95, 8), 8, ncp = r$chisq, lower.tail = FALSE), 5), 0.77654)
  pw <- cta_power(bb5_h, bb5_a, N = 100, type = "cor", seed = 1)
  expect_equal(round(pw$power$ncp, 4), 13.4431)
  expect_equal(round(pw$power$power, 5), 0.74451)
  expect_equal(round(pw$power$crit, 6), 15.507313)
  it <- implied_tetrads(bb5_h)
  expect_equal(c(it$df, it$n_vanishing), c(8, 27))
})

test_that("Bauldry & Bollen (2016) Example 5: a random set reproduces the printed ncp 14.3187", {
  skip_on_cran()
  pw <- cta_power(bb5_h, bb5_a, N = 100, type = "cor", reps = 300, seed = 1)
  hit <- which(round(pw$reps$ncp, 4) == 14.3187)
  expect_gt(length(hit), 0)
  expect_equal(round(pw$reps$power[hit[1]], 5), 0.77654)
})

test_that("Bollen & Ting (2000) tolerance example: printed T = 24.3, CTA power .65, LR power .72", {
  skip_on_cran()
  v <- paste0("y", 1:5)
  m1 <- "F =~ y1 + y2 + y3 + y4 + y5"
  ## p. 15 describes the split y1-y3 / y4-y5, but that split gives LR 41.86 and
  ## T 34.98; the split y1, y3, y5 / y2, y4 comes closest to the printed LR 31.5,
  ## CTA power .65 and LR power .72 (31.41, .64, .71), with T 24.22 (printed 24.3)
  m2 <- "F1 =~ y1 + y3 + y5\n F2 =~ y2 + y4"
  f2 <- lavaan::cfa(m2, sample.cov = tolerance_S, sample.nobs = 817)
  expect_equal(round(unname(lavaan::fitMeasures(f2, "chisq")), 3), 31.406)
  r2 <- cta(m2, sample.cov = tolerance_S, sample.nobs = 817, seed = 1, reps = 300)
  expect_identical(r2$df, 4L)
  expect_equal(round(r2$chisq, 4), 24.2245)
  expect_equal(round(range(r2$reps$chisq), 3), c(24.188, 24.808))
  Sa <- lavaan::lavInspect(f2, "implied")$cov[v, v]
  pc <- cta_power(m1, Sa, N = 817, type = "cov", seed = 1)
  pr <- cta_power(m1, Sa, N = 817, type = "cor", seed = 1)
  expect_equal(round(c(pc$power$ncp, pr$power$ncp), 6), c(9.307680, 9.713229))
  expect_equal(round(c(pc$power$power, pr$power$power), 4), c(0.6407, 0.6626))
  F1a <- unname(lavaan::fitMeasures(lavaan::cfa(m1, sample.cov = Sa, sample.nobs = 817), "chisq"))
  expect_equal(round(pchisq(qchisq(.95, 5), 5, ncp = F1a, lower.tail = FALSE), 4), 0.7119)
  ## one factor: the printed T = 33.95 is within the range over random sets
  r <- cta(m1, sample.cov = tolerance_S, sample.nobs = 817, reps = 300, seed = 7)
  expect_equal(r$df, 5)
  expect_true(min(r$reps$chisq) <= 33.95 && 33.95 <= max(r$reps$chisq))
})

test_that("Bollen & Ting (2000) life satisfaction: printed T = 14.8, df 5", {
  skip_on_cran()
  r <- cta("F =~ residence + hobby + family + friends + health", sample.cov = life_S,
           sample.nobs = 1005, reps = 300, seed = 7)
  expect_equal(r$df, 5)
  expect_true(min(r$reps$chisq) <= 14.8 && 14.8 <= max(r$reps$chisq))
})

test_that("Bollen & Ting (2000) political democracy: 8.82 / 8.56 / 0.26, df 12 / 10 / 2", {
  v <- c("x1", "x2", "x3", "y1", "y2", "y3", "y4")
  expect_lte(max(abs(cov(PD[, v]) - poldem_S)), 0.0011)
  e <- vanish_idx(poldem_effect, v); c <- vanish_idx(poldem_causal, v)
  expect_equal(c(e$n, c$n, e$df, c$df), c(55, 43, 12, 10))
  expect_true(all(c$set %in% e$set))
  skip_on_cran()
  expect_warning(n <- cta_nested(poldem_effect, poldem_causal, sample.cov = poldem_S,
                                 sample.nobs = 75, vars = v, reps = 300, seed = 7),
                 "trivially vanishing")
  expect_equal(n$test$df, c(12, 10, 2))
  expect_true(min(n$reps$T_more) <= 8.82 && 8.82 <= max(n$reps$T_more))
  expect_true(min(n$reps$T_fewer) <= 8.56 && 8.56 <= max(n$reps$T_fewer))
  expect_true(min(n$reps$T_diff) <= 0.26 && 0.26 <= max(n$reps$T_diff))
  expect_true(all(n$reps$T_diff >= 0))
})

test_that("Bollen & Ting (2000) Figs. 1-3, eq. 8 and Appendix: vanishing sets and df", {
  x4 <- paste0("x", 1:4); x5 <- paste0("x", 1:5)
  all15 <- compact(apply(semCTA:::.all_tetrads(5), 1, paste, collapse = "-"))
  cases <- list(
    fig1c = list("xi =~ x1 + x2 + x3 + x4 + x5", x5, all15, 5),
    fig2a = list("xi =~ x2 + x3 + x4\n xi ~ x1", x4, c("1234", "1342", "1423"), 2),
    fig2b_left = list("xi =~ x1 + x4\n xi ~ x2 + x3", x4, "1234", 1),
    fig2b_right = list("xi =~ x2 + x3\n xi ~ x1 + x4", x4, "1234", 1),
    fig2c_left = list("xi =~ x1 + x3\n xi ~ x2 + x4", x4, "1423", 1),
    fig2c_right = list("xi =~ x2 + x4\n xi ~ x1 + x3", x4, "1423", 1),
    fig2d_left = list("xi =~ x1 + x2\n xi ~ x3 + x4", x4, "1342", 1),
    fig2d_right = list("xi =~ x3 + x4\n xi ~ x1 + x2", x4, "1342", 1),
    fig2e = list("xi =~ x4\n xi ~ x1 + x2 + x3", x4, character(0), 0),
    ## the text's tau_1542 is a misprint for tau_1524
    fig3 = list("xi =~ x2 + x4 + x5\n xi ~ x1 + x3", x5,
                c("1245", "1452", "1524", "2345", "2453", "2534", "1423", "1453", "1523"), 4),
    figA1a = list("k1 =~ x1\n k2 =~ x2 + x3 + x4\n k1 ~~ k2", x4, c("1234", "1342", "1423"), 2),
    figA1b = list("k1 =~ x1\n k2 =~ x3 + x4\n k2 ~ x2\n k1 ~~ x2", x4, "1342", 1),
    figA1c = list("k1 =~ x1\n k2 =~ x4\n k2 ~ x2 + x3\n k1 ~~ x2 + x3", x4, character(0), 0),
    figA2a = list("k1 =~ x1 + x2\n k2 =~ x3 + x4\n k1 ~~ k2", x4, "1342", 1))
  for (nm in names(cases)) {
    cs <- cases[[nm]]; r <- vanish_idx(cs[[1]], cs[[2]])
    expect_setequal(r$set, cs[[3]])
    expect_equal(r$df, cs[[4]], info = nm)
  }
  ## eq. 8: tau_1243, tau_1354 and tau_2354, here up to sign as 1423, 1534 and 2534
  r <- vanish_idx("xi =~ x1 + x2 + x3 + x4 + x5\n x3 ~~ x4", x5)
  expect_setequal(setdiff(all15, r$set), c("1234", "1423", "1534", "1453", "2534", "2453"))
})

test_that("Bauldry & Bollen (2016) Examples 1, 2 and 4: vanishing sets and df", {
  x5 <- paste0("x", 1:5); x7 <- paste0("x", 1:7)
  expect_equal(vanish_idx("Xi =~ x1 + x2 + x3 + x4 + x5", x5)$df, 5)
  r2 <- vanish_idx("Xi =~ x3 + x4 + x5\n Xi ~ x1 + x2", x5)
  expect_setequal(r2$set, c("1342", "1352", "1452", "1345", "1453", "1534", "2345", "2453", "2534"))
  expect_equal(r2$df, 4)
  expect_equal(vanish_idx(paste("Xi =~", paste(x7, collapse = " + ")), x7)$df, 14)
  expect_equal(vanish_idx("Xi1 =~ x1 + x2 + x3 + x4\n Xi2 =~ x4 + x5 + x6 + x7", x7)$df, 12)
  m4 <- paste("SBP =~ 1*sbp13 + 1*sbp23 + 1*sbp33", "DBP =~ 1*dbp13 + 1*dbp23 + 1*dbp33",
              "R1 =~ 1*sbp13 + 1*dbp13", "R2 =~ 1*sbp23 + 1*dbp23", "R3 =~ 1*sbp33 + 1*dbp33",
              "R1 ~~ 0*R2 + 0*R3 + 0*SBP + 0*DBP", "R2 ~~ 0*R3 + 0*SBP + 0*DBP",
              "R3 ~~ 0*SBP + 0*DBP", sep = "\n")
  r4 <- vanish_idx(m4, c("sbp13", "sbp23", "sbp33", "dbp13", "dbp23", "dbp33"))
  expect_equal(c(r4$n, r4$df), c(6, 5))
})
