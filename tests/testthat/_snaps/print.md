# print() and summary() output

    Code
      r
    Output
      Confirmatory tetrad analysis (semCTA 0.1.0)
      
        N = 204; 4 variables; tetrads of covariances; normal theory
        Vanishing tetrads: 3; nonredundant (tested): 2
      
       chisq  df     p
       5.423   2  .066
        Over 3 nonredundant sets: chisq min 5.423, median 5.423, max 5.423
      
      summary() for details; help: ?cta
    Code
      summary(r)
    Output
      Confirmatory tetrad analysis: summary (semCTA 0.1.0)
      
      Test (covariances, normal theory)
       chisq  df     p    N  vanishing  nonredundant
       5.423   2  .066  204          3             2
       3 nonredundant sets (set 1: order of the variables): chisq min 5.423,
         median 5.423, max 5.423; p .066 to .066
      
      Tetrads tested (t(g,h,i,j) = s_gh*s_ij - s_gi*s_hj)
       tetrad            value      se      z     p
       t(y1,y2,y3,y4)  119.437  83.860  1.424  .154
       t(y1,y3,y4,y2)   73.796  69.664  1.059  .289
      
      Settings
       variables (4): y1, y2, y3, y4
       vanishing tetrads: 5 random parameter draws; seed 1; reps 3
    Code
      n
    Output
      Nested confirmatory tetrad test (semCTA 0.1.0)
      
        N = 204; 4 variables; tetrads of covariances; normal theory
        Vanishing tetrads: M 3, L 1
      
       model                 chisq  df     p
       more restrictive (M)  5.423   2  .066
       less restrictive (L)  1.122   1  .289
       difference (M - L)    4.301   1  .038
      
      summary() for details; help: ?cta_nested
    Code
      summary(n)
    Output
      Nested confirmatory tetrad test: summary (semCTA 0.1.0)
      
      Test (N = 204; covariances, normal theory)
       model                 chisq  df     p  vanishing
       more restrictive (M)  5.423   2  .066          3
       less restrictive (L)  1.122   1  .289          1
       difference (M - L)    4.301   1  .038
      
      Tetrads tested (t(g,h,i,j) = s_gh*s_ij - s_gi*s_hj)
       M tests all of them, L those with in_L = yes
       tetrad            value      se      z     p  in_L
       t(y1,y3,y4,y2)   73.796  69.664  1.059  .289  yes
       t(y1,y2,y3,y4)  119.437  83.860  1.424  .154
      
      Settings
       variables (4): y1, y2, y3, y4
       vanishing tetrads: 5 random parameter draws; seed 1
    Code
      pw
    Output
      Power of the confirmatory tetrad test (semCTA 0.1.0)
      
        alpha = .05; df = 8; 6 variables; tetrads of correlations; normal theory
      
         N     ncp  df    crit  power
       100  13.443   8  15.507   .745
       200  26.886   8  15.507   .979
      
      Note: tetrads read from the one supplied implied matrix; syntax is safer
      summary() for details; help: ?cta_power
    Code
      it
    Output
      Model-implied vanishing tetrads (semCTA 0.1.0)
      
        Variables (4): x2, x3, x4, x1
        Tetrads: 3; vanishing: 3; nonredundant: 2
      
        Nonredundant set (chosen in the order of the variables):
          t(x2,x3,x4,x1), t(x2,x4,x1,x3)
      
      summary() for details; help: ?implied_tetrads
    Code
      summary(it, all = TRUE)
    Output
      Model-implied vanishing tetrads: summary (semCTA 0.1.0)
      
      Tetrads: 3; vanishing: 3; nonredundant: 2
      
      Vanishing tetrads (t(g,h,i,j) = s_gh*s_ij - s_gi*s_hj)
       index = positions of g, h, i, j among the variables
       tetrad          index    nonredundant
       t(x2,x3,x4,x1)  1-2-3-4  yes
       t(x2,x4,x1,x3)  1-3-4-2  yes
       t(x2,x1,x3,x4)  1-4-2-3
      
      Settings
       variables (4): x2, x3, x4, x1
       vanishing tetrads: 5 random parameter draws; seed 1
    Code
      b
    Output
      Bootstrap tetrad test (Bollen & Ting, 1998; semCTA 0.1.0)
      
        N = 75; 8 variables; tetrads of covariances; normal theory
        B = 50 resamples; statistic T0
      
       chisq  df     p  p_boot
       8.943  13  .777    .320
      
      summary() for details; help: ?cta_boot
    Code
      cta_tol()
    Output
      Tolerances of semCTA (the defaults; see ?cta_tol)
       vanish 1e-09, vanish_matrix 1e-06, ambiguous 0.01, gap 100, rank 1e-09,
         rank_check 1e-07 1e-11

# summaries of the bootstrap, power and tetrad tests

    Code
      summary(b)
    Output
      Bootstrap tetrad test: summary (semCTA 0.1.0)
      
      Test (B = 40 resamples; N = 75; covariances, normal theory)
       model                  chisq  df     p  p_boot
       more restrictive (M)  16.040  19  .655    .025
       less restrictive (L)   8.943  13  .777    .350
       difference (M - L)     7.097   6  .312    .050
      
      p_boot over the nonredundant sets
       model                 sets   min  median   max
       more restrictive (M)     2  .025    .025  .025
       less restrictive (L)     2  .350    .362  .375
       difference (M - L)       2  .025    .038  .050
      
      Settings
       variables (8): y1, y2, y3, y4, y5, y6, y7, y8
       seed 3
    Code
      summary(pw)
    Output
      Power of the confirmatory tetrad test: summary (semCTA 0.1.0)
      
      Power (alpha = .05; ncp = N t_a' Sigma_tt^-1 t_a = N x 0.06204)
         N     ncp  df    crit  power
       300  18.611   8  15.507   .891
       3 nonredundant sets at N = 300: ncp 17.428 to 23.686 (median 18.611), power
         .866 to .959
      
      Tetrads tested, with their values in the alternative matrix (value_alt)
       tetrad          value_alt
       t(x1,x2,x3,x4)    -0.0366
       t(x1,x3,x4,x2)    -0.1073
       t(x1,x2,x3,x5)    -0.0772
       t(x1,x3,x5,x2)    -0.0768
       t(x1,x2,x3,x6)    -0.0444
       t(x1,x3,x6,x2)    -0.0620
       t(x1,x4,x5,x6)     0.1184
       t(x1,x5,x6,x4)    -0.1054
      
      Settings
       variables (6): x1, x2, x3, x4, x5, x6
       vanishing tetrads: 5 random parameter draws; seed 1; reps 3
    Code
      tt
    Output
      Tetrad test of user-specified tetrads (semCTA 0.1.0)
      
        N = 301; 4 variables in the tetrads; tetrads of correlations; normal theory
        Tetrads tested: 2 (supplied)
      
        chisq  df     p
       10.763   2  .005
      
      summary() for details; help: ?tetrad_test
    Code
      summary(tt)
    Output
      Tetrad test of user-specified tetrads: summary (semCTA 0.1.0)
      
      Test (correlations, normal theory)
        chisq  df     p    N
       10.763   2  .005  301
      
      Tetrads tested (t(g,h,i,j) = r_gh*r_ij - r_gi*r_hj)
       tetrad            value      se       z     p
       t(x1,x2,x3,x4)  -0.0202  0.0236  -0.858  .391
       t(x1,x3,x4,x2)  -0.0593  0.0309  -1.920  .055
      
      Settings
       variables (4): x1, x2, x3, x4

