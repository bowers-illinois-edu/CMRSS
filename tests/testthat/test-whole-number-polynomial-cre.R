# P-values in completely randomized experiments with polynomial scores at any
# degree, computed without rounding error.
#
# Let t be the observed test statistic and T the test statistic under the
# null distribution. The randomization p-value is the share of assignments
# with T >= t. The polynomial score of rank r is (r / (n + 1))^(zeta - 1).
# At a degree zeta that is not a whole number, R stores each score rounded to
# about 16 digits, and CMRSS 0.2.24 computes the share of assignments with
# T >= t - 1e-9 from those rounded numbers (R/ties.R). With 60 units, outcomes
# 1 to 60, the units with ranks 11 and 60 treated, and zeta = 15.501, CMRSS
# 0.2.24 returns 65/1770 where the p-value on paper is 55/1770.
#
# Jake decided on 2026-12-13 and 2026-12-14 that CMRSS computes each score as
# a whole number and keeps the randomization p-value. In his words: "We should
# not have p-values that are too high or too low." So every test below asks
# for the p-value on paper: the one we would compute with arithmetic that
# does not round. The reference (helper-polynomial-reference.R) computes it
# with the gmp package, checks its own order of every pair it compares, and
# shares no code with CMRSS.
#
# The tests state five things about the p-value that CMRSS returns.
#   1. It is the p-value on paper at the degrees that Jake's recommendations
#      give for 60 units, and at a degree near the largest of them, 29.5,
#      where R's sum of two scores equals the larger score.
#   2. Two statistics that are equal on paper stay tied (degree 1.5).
#   3. The p-value does not depend on std or scale, which change every score
#      by the same positive factor and the same shift.
#   4. It is the p-value on paper when few units are treated at a large
#      degree. Then two statistics can differ only in scores of order
#      10^-260 of the largest score, beyond any fixed number of digits
#      counted from the largest score. This case broke the method of storing
#      60 digits of the largest score (Memos/cmrss_memos/exact_order_recommendation_2026-12-14.pdf).
#   5. It is the p-value on paper on every route through CMRSS: a supplied
#      Z.perm, assignments CMRSS draws itself, the combined test, a
#      hypothesis with k below n, the swap of treatment and control, more
#      treated than control units, one treated unit, and a confidence limit.
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)
#
# Every test compares counts of assignments, so that a failure prints two
# whole numbers. The count is the p-value times the number of assignments.
# The tests do not cover stratified experiments.

# The count that pval_cre() returns for the hypothesis of no effects.
cmrss_count <- function(e, method.list) {
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = method.list,
                        Z.perm = e$Z.perm)
  p * ncol(e$Z.perm)
}

# The count on paper for the same hypothesis.
paper_count <- function(e, degree) {
  ref_root_count(e$Z, e$Y, e$n, 0, degree, e$Z.perm)
}

test_that("pval_cre() gives the p-value on paper, 55/1770, at degree 15.501", {
  skip_if_not_installed("gmp")
  e <- ranks_as_outcomes(60, c(11, 60))
  # By hand: the score increases with the rank, so the 49 assignments that
  # treat the units with ranks 60 and r, for r from 11 to 59, have T >= t,
  # and 6 assignments without the unit of rank 60 have T > t.
  expect_equal(paper_count(e, 15.501), 55)
  expect_equal(cmrss_count(e, polynomial(15.501)), 55)
})

test_that("pval_cre() gives the p-value on paper at the degrees for 60 units", {
  skip_if_not_installed("gmp")
  # Jake's recommendations give seven degrees for 60 units. These five are
  # the ones below 15.501 that are not whole numbers. Each of the 59
  # assignments that treat the unit of rank 60 is the observed one in turn,
  # because those are the assignments whose statistics lie closest
  # together: two of them differ only in the scores of two low ranks. At
  # degree 8.128 the scores of ranks 1 to 3 are below 1e-9, so CMRSS 0.2.24
  # fails here.
  # Every assignment is listed, so the observed assignment is one of the
  # columns of Z.perm, and the reference counts for all columns at once.
  Z.perm <- ranks_as_outcomes(60, c(1, 60))$Z.perm
  for (degree in c(1.01, 1.503, 2.472, 4.379, 8.128)) {
    on_paper <- ref_root_counts_at_least(ref_root_parts(60, 2, degree), Z.perm)
    for (low in 1:59) {
      e <- ranks_as_outcomes(60, c(low, 60))
      column <- which(Z.perm[low, ] == 1 & Z.perm[60, ] == 1)
      expect_equal(cmrss_count(e, polynomial(degree)), on_paper[column],
                   info = sprintf("degree %s, ranks %d and 60", degree, low))
    }
  }
})

test_that("statistics that are equal on paper stay tied at degree 1.5", {
  skip_if_not_installed("gmp")
  # At degree 1.5 the score is proportional to sqrt(r), so treating the units
  # with ranks 1 and 36, 4 and 25, or 9 and 16 gives the same statistic:
  # 1 + 6 = 2 + 5 = 3 + 4. R rounds each score separately, and the sums of
  # the rounded scores differ by about 5.6e-17. A comparison with no
  # tolerance would return 1599/1770 or 1598/1770.
  for (treated in list(c(1, 36), c(4, 25), c(9, 16))) {
    e <- ranks_as_outcomes(60, treated)
    expect_equal(paper_count(e, 1.5), 1600)
    expect_equal(cmrss_count(e, polynomial(1.5)), 1600)
  }
})

test_that("pval_cre() gives the p-value on paper at degree 29.5, where R loses a small score", {
  skip_if_not_installed("gmp")
  # 29.5 is close to the largest degree for 60 units, 30. The score of rank
  # 11 is 6.3e-22 and the score of rank 60 is 0.624, and R returns 0.624 for
  # their sum. So R's sums cannot show that T with the units of ranks 10 and
  # 60 treated is below t with the units of ranks 11 and 60 treated, and no
  # tolerance can recover the difference. There R's sums give 59/1770 where
  # the p-value on paper is 49/1770.
  e <- ranks_as_outcomes(60, c(11, 60))
  expect_equal(paper_count(e, 29.5), 49)
  on_paper <- ref_root_counts_at_least(ref_root_parts(60, 2, 29.5), e$Z.perm)
  for (low in 1:59) {
    e <- ranks_as_outcomes(60, c(low, 60))
    column <- which(e$Z.perm[low, ] == 1 & e$Z.perm[60, ] == 1)
    expect_equal(cmrss_count(e, polynomial(29.5)), on_paper[column],
                 info = sprintf("ranks %d and 60", low))
  }
})

test_that("std and scale do not change the p-value", {
  skip_if_not_installed("gmp")
  # std = FALSE uses r^(zeta - 1), which is the std = TRUE score times one
  # positive number. scale = TRUE subtracts one number from every score and
  # divides by another. Every assignment has two treated units, so neither
  # changes which statistics are at least as large as another. A tolerance
  # that is a fixed share of the statistic fails here, because with
  # scale = TRUE a statistic can be near 0.
  for (case in list(list(degree = 15.501, treated = c(11, 60)),
                    list(degree = 1.5, treated = c(1, 36)),
                    list(degree = 2.472, treated = c(30, 31)))) {
    e <- ranks_as_outcomes(60, case$treated)
    on_paper <- paper_count(e, case$degree)
    for (std in c(TRUE, FALSE)) {
      for (scale in c(TRUE, FALSE)) {
        expect_equal(cmrss_count(e, polynomial(case$degree, std = std, scale = scale)),
                     on_paper,
                     info = sprintf("degree %s, std = %s, scale = %s",
                                    case$degree, std, scale))
      }
    }
  }
})

test_that("comb_p_val_cre() gives the combined p-value on paper at two degrees", {
  skip_if_not_installed("gmp")
  # cmrss() combines several degrees. The combined test needs, at each
  # degree, the p-value of every assignment among all of them, so a wrong
  # tie at one degree changes the combined p-value. CMRSS 0.2.24 returns
  # 109/1770 here, and the p-value on paper is 91/1770.
  e <- ranks_as_outcomes(60, c(11, 60))
  degrees <- c(1.503, 15.501)
  p <- comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0,
                      methods.list = lapply(degrees, function(d) { polynomial(d) }),
                      Z.perm = e$Z.perm)
  expect_equal(ref_root_combined_count(e$Z, e$Y, e$n, 0, degrees, e$Z.perm), 91)
  expect_equal(p * ncol(e$Z.perm), 91)
})

test_that("few treated units at a large degree give the p-value on paper", {
  skip_if_not_installed("gmp")
  # The reference takes several seconds here, so CRAN does not run this test.
  skip_on_cran()
  # 1200 units with outcomes 1 to 1200, and the three units with ranks 1200,
  # 800, and 400 treated. Each of the 799 assignments in Z.perm treats the
  # units with ranks 1200 and 800 and one more unit, of rank r from 1 to 799.
  # So T differs from t only by the score of rank r against the score of
  # rank 400, and T >= t exactly when r >= 400: 400 of the 799. At degree
  # 600, which is n/2, the score of rank 400 is (1/3)^599, about 10^-286, of
  # the score of rank 1200. CMRSS 0.2.24 computes degree 600 with whole
  # numbers, but at degree 599.5 it adds doubles, in which the score of rank
  # r adds nothing to the score of rank 1200, and it returns 799/799.
  # Storing 60 digits of the largest score fails the same way.
  n <- 1200
  observed <- c(400, 800, 1200)
  e <- list(n = n, Y = seq_len(n), Z = as.numeric(seq_len(n) %in% observed),
            Z.perm = treated_columns(n, lapply(1:799, function(r) { c(r, 800, 1200) })))
  for (degree in c(600, 599.5)) {
    expect_equal(paper_count(e, degree), 400, info = sprintf("degree %s", degree))
    expect_equal(cmrss_count(e, polynomial(degree)), 400,
                 info = sprintf("degree %s", degree))
  }
})

test_that("few treated units with assignments that CMRSS draws itself give the p-value on paper", {
  skip_if_not_installed("gmp")
  # The reference takes several seconds here, so CRAN does not run this test.
  skip_on_cran()
  # 1000 units, 5 treated, degree 500.5, and 2000 assignments that CMRSS
  # draws from a seed. assign_CRE() calls sample.int(n, m) once for each
  # assignment, as CMRSS does when it draws, so from one seed it gives the
  # same assignments, and the reference can use its matrix. Most drawn
  # assignments treat no unit among the top few hundred ranks, so their
  # statistics differ only in scores far below 10^-60 of the largest score.
  # The combined test with degree 1.01 checks that the p-value of every
  # assignment among all of them is right at both degrees.
  n <- 1000
  set.seed(20261214)
  Y <- rnorm(n)
  Z <- as.numeric(seq_len(n) %in% sample(n, 5))
  seed <- 20261215
  nperm <- 2000
  set.seed(seed)
  Z.perm <- assign_CRE(n, 5, nperm)
  reference <- ref_root_count(Z, Y, n, 0, 500.5, Z.perm)
  set.seed(seed)
  p <- CMRSS:::pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(500.5),
                        nperm = nperm)
  expect_equal(p * nperm, reference)

  degrees <- c(1.01, 500.5)
  reference <- ref_root_combined_count(Z, Y, n, 0, degrees, Z.perm)
  set.seed(seed)
  p <- comb_p_val_cre(Z, Y, k = n, c = 0,
                      methods.list = lapply(degrees, function(d) { polynomial(d) }),
                      nperm = nperm)
  expect_equal(p * nperm, reference)
})

test_that("a hypothesis with k below n gives the p-value on paper at a large degree", {
  skip_if_not_installed("gmp")
  # The package tests that the k-th smallest effect is at most c, for any k
  # and c. With k = n - 3 the hypothesis lets three units have any effect.
  # CMRSS gives the three treated units with the largest outcomes the lowest
  # ranks, which makes t small: its terms are the scores of ranks 1 to 3 and
  # of the two other treated units, far below the top. 300 units, 5 treated,
  # degree 150.5, and 2000 listed assignments.
  n <- 300
  set.seed(20261216)
  Y <- seq_len(n)
  Z <- as.numeric(seq_len(n) %in% c(40, 120, 250, 290, 300))
  Z.perm <- assign_CRE(n, 5, 2000)
  for (k in c(n, n - 3)) {
    reference <- ref_root_count(Z, Y, k, 0, 150.5, Z.perm)
    p <- CMRSS:::pval_cre(Z, Y, k = k, c = 0, method.list = polynomial(150.5),
                          Z.perm = Z.perm)
    expect_equal(p * ncol(Z.perm), reference, info = sprintf("k = %d", k))
  }
})

test_that("the swap of treatment and control, and more treated than control units, give the p-value on paper", {
  skip_if_not_installed("gmp")
  # For the effects among control units, the interval function swaps the
  # labels: Z becomes 1 - Z, Y becomes -Y, and each column of Z.perm becomes
  # 1 minus itself. Then 295 of 300 units are treated, and two statistics
  # that differ at a large degree differ only in the scores of the few
  # control units. The paper reports limits for control units, so this
  # route has to be free of rounding too.
  n <- 300
  set.seed(20261217)
  Y <- seq_len(n)
  Z <- as.numeric(seq_len(n) %in% c(40, 120, 250, 290, 300))
  Z.perm <- assign_CRE(n, 5, 2000)
  Z.swap <- 1 - Z
  Y.swap <- -Y
  Z.perm.swap <- 1 - Z.perm
  for (k in c(n, n - 1)) {
    reference <- ref_root_count(Z.swap, Y.swap, k, 0, 150.5, Z.perm.swap)
    p <- CMRSS:::pval_cre(Z.swap, Y.swap, k = k, c = 0, method.list = polynomial(150.5),
                          Z.perm = Z.perm.swap)
    expect_equal(p * ncol(Z.perm.swap), reference, info = sprintf("k = %d", k))
  }
})

test_that("one treated unit gives the p-value that its rank alone determines", {
  skip_if_not_installed("gmp")
  # With one treated unit the statistic is the score of its rank, and the
  # score increases with the rank. So with every assignment listed, the
  # p-value is (n - r + 1) / n when the treated unit has rank r, at any
  # degree. 500 units, degree 250.5, and the treated unit of rank 497.
  n <- 500
  e <- ranks_as_outcomes(n, 497)
  expect_equal(cmrss_count(e, polynomial(250.5)), n - 497 + 1)
})

test_that("a confidence limit separates the values of c that the p-value on paper rejects", {
  skip_if_not_installed("gmp")
  # com_conf_quant_larger_cre() is the function the paper's scripts call.
  # Its lower limit for the k-th smallest effect is the smallest c, on a grid
  # of step tol, that the test does not reject at level alpha. So the
  # p-value on paper must be above alpha at the limit and at most alpha one
  # step below it. The example is the 60-unit one at degree 15.501, with the
  # two treated outcomes moved up by 0.005 so that no c on the grid makes a
  # treated outcome equal to a control outcome. alpha = 0.034 lies between
  # the p-value on paper at c = 0, 55/1770 = 0.031, and the one CMRSS 0.2.24
  # gives, 65/1770 = 0.037. So the test on paper rejects c = 0, CMRSS 0.2.24
  # does not, and the two limits differ.
  e <- ranks_as_outcomes(60, c(11, 60))
  Y <- e$Y
  Y[c(11, 60)] <- Y[c(11, 60)] + 0.005
  B <- ncol(e$Z.perm)
  tol <- 0.01
  alpha <- 0.034
  limits <- com_conf_quant_larger_cre(e$Z, Y, list(polynomial(15.501)), nperm = B,
                                      set = "treat", Z.perm = e$Z.perm,
                                      alpha = alpha, tol = tol)
  limit <- limits[2]
  expect_true(is.finite(limit))
  p_paper <- function(c) { ref_root_count(e$Z, Y, e$n, c, 15.501, e$Z.perm) / B }
  expect_gt(p_paper(limit), alpha)
  expect_lte(p_paper(limit - tol), alpha)
})

test_that("a degree with more than three decimals stops with an error", {
  # Jake decided on 2026-12-14 that CMRSS stops when a degree has more than
  # three decimals. CMRSS writes zeta - 1 as a fraction a / q and computes
  # q-th roots, so the degree must have a short decimal form. With
  # 2.47213595 the user should choose the test, for example 2.472. Three
  # decimals and whole numbers go through.
  e <- ranks_as_outcomes(20, c(5, 20))
  expect_error(CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0,
                                method.list = polynomial(2.47213595), Z.perm = e$Z.perm),
               "three decimals")
  expect_error(comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0,
                              methods.list = list(polynomial(2), polynomial(1 / 3 + 1)),
                              Z.perm = e$Z.perm),
               "three decimals")
  expect_no_error(CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0,
                                   method.list = polynomial(2.472), Z.perm = e$Z.perm))
})
