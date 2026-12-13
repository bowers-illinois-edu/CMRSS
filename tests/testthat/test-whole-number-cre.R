# P-values in completely randomized experiments when test statistics that
# differ are closer together than the tie tolerance.
#
# A p-value from pval_cre() is the share of assignments whose test statistic
# is at least as large as the observed one. From 0.2.21 CMRSS treats two
# statistics as equal when they differ by less than 1e-9 times the larger of
# 1 and the observed statistic (R/ties.R). That rule repairs sums that are
# equal on paper and differ in their last digit. It gives a p-value that is
# too large when two statistics that truly differ are closer than the
# tolerance, because an assignment with a smaller statistic is then counted
# as at least as large as the observed one. Stephenson scores make that
# happen: with 60 units and s = 10 the score of
# rank 11 is choose(10, 9) = 10 and the score of rank 60 is choose(59, 9) =
# 12,565,671,261. When the units of ranks 11 and 60 are treated, the
# statistic is 12,565,671,271 and the tolerance is 1e-9 times that, 12.6.
# When the units of ranks 1 and 60 are treated, the statistic is 10 smaller.
# Ten is less than 12.6, so CMRSS 0.2.23 counts the two statistics as equal.
# It returns 75/1770 where adding the scores without rounding gives 65/1770.
#
# The tests below state what CMRSS should return: the p-value that the
# listed assignments give when the scores are added as whole numbers with no
# rounding. helper-gmp-reference.R computes that p-value with the gmp
# package and shares no arithmetic with CMRSS. Each test compares counts of
# assignments, so that a failure prints two whole numbers.
#
# These tests cover pval_cre(), comb_p_val_cre(), and the confidence limits
# of com_conf_quant_larger_cre(). They do not cover stratified experiments.
# Every test in this file has at least one comparison that fails with
# CMRSS 0.2.23. The tests in
# test-whole-number-cre-unchanged.R state what CMRSS 0.2.23 already does
# and the corrected code must go on doing.

test_that("pval_cre() gives 65/1770 with 60 units and Stephenson s = 10", {
  skip_if_not_installed("gmp")
  e <- sixty_units()
  reference <- ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), e$Z.perm)
  expect_equal(reference, 65)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = stephenson(e$s),
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)

  # The test statistic depends on the outcomes only through their ranks, so
  # the same units in another order of rows must give the same p-value.
  set.seed(3)
  rows <- sample(e$n)
  p <- CMRSS:::pval_cre(e$Z[rows], e$Y[rows], k = e$n, c = 0,
                        method.list = stephenson(e$s), Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)
})

test_that("pval_cre() gives 71/4950 with 100 units and Stephenson s = 30", {
  # Here the score of rank 31 is choose(30, 29) = 30 and the score of rank
  # 100 is choose(99, 29), about 8.8e24. R stores whole numbers above 2^53,
  # about 9.0e15, only approximately, so it stores 8.8e24 + 30 as 8.8e24.
  # The sum for ranks 31 and 100 and the sum for ranks 1 and 100 are then
  # the same ordinary number, and no tolerance can tell them apart.
  skip_if_not_installed("gmp")
  e <- hundred_units()
  reference <- ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), e$Z.perm)
  expect_equal(reference, 71)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = stephenson(e$s),
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)
})

test_that("scale = TRUE and divide_by_top = FALSE leave the p-value unchanged", {
  # scale = TRUE subtracts the mean score from every score and divides by
  # the standard deviation of the scores. divide_by_top = FALSE leaves the
  # Stephenson scores as choose(r - 1, s - 1) and does not divide them by
  # the largest one. Every assignment has the same number of treated units,
  # so subtracting one number from every score, or dividing every score by
  # one positive number, changes no comparison between two sums of scores.
  # The paper's completely randomized analyses use scale = TRUE.
  skip_if_not_installed("gmp")
  for (e in list(sixty_units(), hundred_units())) {
    reference <- ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), e$Z.perm)
    variants <- list(
      scaled = list(name = "Stephenson", s = e$s, scale = TRUE),
      undivided = stephenson(e$s, divide_by_top = FALSE)
    )
    for (v in names(variants)) {
      p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = variants[[v]],
                            Z.perm = e$Z.perm)
      expect_equal(count_from(p, e), reference,
                   label = sprintf("%d units, %s scores", e$n, v))
    }
  }
})

test_that("comb_p_val_cre() with one statistic gives that statistic's p-value", {
  # With one statistic, an assignment's count is at most the observed count
  # exactly when its statistic is at least the observed one. So the combined
  # p-value is the single p-value: 65/1770 and 71/4950.
  skip_if_not_installed("gmp")
  for (e in list(sixty_units(), hundred_units())) {
    methods.list <- list(stephenson(e$s))
    reference <- ref_combined_count(e$Z, e$Y, e$n, 0, methods.list, e$Z.perm)
    expect_equal(reference, ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), e$Z.perm))
    p <- comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0, methods.list = methods.list,
                        Z.perm = e$Z.perm, nperm = ncol(e$Z.perm))
    expect_equal(count_from(p, e), reference, label = sprintf("%d units", e$n))
  }
})

test_that("comb_p_val_cre() with two statistics gives 98/1770 and 118/4950", {
  # The combined test also compares the assignments' statistics with one
  # another, to give each assignment its own count. Those comparisons need
  # sums without rounding as much as the comparison with the observed
  # statistic does.
  skip_if_not_installed("gmp")
  expected <- c(98, 118)
  examples <- list(sixty_units(), hundred_units())
  for (i in seq_along(examples)) {
    e <- examples[[i]]
    methods.list <- list(stephenson(2), stephenson(e$s))
    reference <- ref_combined_count(e$Z, e$Y, e$n, 0, methods.list, e$Z.perm)
    expect_equal(reference, expected[i])
    p <- comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0, methods.list = methods.list,
                        Z.perm = e$Z.perm, nperm = ncol(e$Z.perm))
    expect_equal(count_from(p, e), reference, label = sprintf("%d units", e$n))
  }
})

test_that("pval_cre() gives 73/1770 with 60 units and polynomial scores of degree 10", {
  # The polynomial score of degree 10 for rank r is (r / (n + 1))^(10 - 1),
  # which is (r / 61)^9 here. The score of rank 6 is
  # 8.6e-10 and the score of rank 60 is 0.86. The units of ranks 6 and 60
  # are treated. In five other assignments the unit of rank 60 is treated
  # with a unit of rank 1 to 5, and each of those statistics is below the
  # observed one by less than the tolerance. The whole-number scores are
  # r^9.
  skip_if_not_installed("gmp")
  e <- ranks_as_outcomes(60, c(6, 60))
  method.list <- list(name = "Polynomial", r = 10, std = TRUE, scale = FALSE)
  reference <- ref_count(e$Z, e$Y, e$n, 0, method.list, e$Z.perm)
  expect_equal(reference, 73)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = method.list,
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)
})

test_that("CMRSS gives the reference p-value when it draws the assignments itself", {
  # Without Z.perm, CMRSS draws the treated units of each assignment and
  # adds their scores without building a matrix of 0s and 1s. That is a
  # second route through the code, and it needs sums without rounding too.
  # That route and assign_CRE() both call sample.int(n, m) once for each
  # assignment, so from one seed they draw the same 5000 assignments, and
  # the reference can be computed from assign_CRE()'s matrix. The paper's
  # simulations of completely randomized experiments set a seed and pass no
  # Z.perm. So this test also requires that the corrected code draws the
  # same assignments from a seed as CMRSS 0.2.23 does. With this seed CMRSS 0.2.23 gives 233/5000 where the reference
  # is 207/5000, and 348/5000 where the reference is 305/5000.
  skip_if_not_installed("gmp")
  e <- sixty_units()
  seed <- 20261213
  nperm <- 5000
  set.seed(seed)
  Z.perm <- assign_CRE(e$n, 2, nperm)

  reference <- ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), Z.perm)
  expect_equal(reference, 207)
  set.seed(seed)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = stephenson(e$s),
                        nperm = nperm)
  expect_equal(p * nperm, reference)

  methods.list <- list(stephenson(2), stephenson(e$s))
  reference <- ref_combined_count(e$Z, e$Y, e$n, 0, methods.list, Z.perm)
  expect_equal(reference, 305)
  set.seed(seed)
  p <- comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0, methods.list = methods.list,
                      nperm = nperm)
  expect_equal(p * nperm, reference)

  # CMRSS draws 1000 assignments at a time. With 2500 the last group has
  # 500, so this checks that the sums of groups of unequal size are joined
  # in the order in which they were drawn.
  set.seed(seed)
  Z.perm <- assign_CRE(e$n, 2, 2500)
  reference <- ref_count(e$Z, e$Y, e$n, 0, stephenson(e$s), Z.perm)
  expect_equal(reference, 108)
  set.seed(seed)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = stephenson(e$s),
                        nperm = 2500)
  expect_equal(p * 2500, reference)
})

test_that("the p-value is the reference p-value when c is not 0 and when k is below n", {
  # The package exists to test that the k-th smallest effect is at most c,
  # for any k and c. The examples above all test k = n and c = 0. Here the
  # same closeness of two statistics arises under two other hypotheses.
  skip_if_not_installed("gmp")

  # c = 5. Under the hypothesis CMRSS subtracts 5 from each treated outcome.
  # The treated outcomes are 16.5 and 65.5, so after the subtraction the
  # treated units have ranks 11 and 60, as in the first example.
  e <- sixty_units()
  Y <- e$Y
  Y[c(11, 60)] <- c(16.5, 65.5)
  reference <- ref_count(e$Z, Y, e$n, 5, stephenson(e$s), e$Z.perm)
  expect_equal(reference, 65)
  p <- CMRSS:::pval_cre(e$Z, Y, k = e$n, c = 5, method.list = stephenson(e$s),
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)

  # k = n - 1 with three treated units, of ranks 10, 59, and 60. The
  # hypothesis that the second largest effect is at most 0 lets one unit
  # have any effect. CMRSS takes that unit to be the treated unit with the
  # largest outcome and subtracts Inf from its outcome, which gives the
  # smallest statistic the hypothesis allows. That unit then has rank 1, and
  # the units that had ranks 10 and 59 move up to ranks 11 and 60. All
  # 34,220 assignments of three treated units are listed.
  e <- ranks_as_outcomes(60, c(10, 59, 60))
  reference <- ref_count(e$Z, e$Y, e$n - 1, 0, stephenson(10), e$Z.perm)
  expect_equal(reference, 2580)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n - 1, c = 0, method.list = stephenson(10),
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)
})

test_that("the p-value is the reference p-value after treatment and control are swapped", {
  # For the effects among the control units, the interval function swaps
  # the labels: Z becomes 1 - Z, Y becomes -Y, and every column of Z.perm
  # becomes 1 minus itself. In the first example 58 units are then treated,
  # and each statistic is a sum of 58 scores. The paper reports limits for
  # control units, so this route has to be free of rounding too.
  skip_if_not_installed("gmp")
  e <- sixty_units()
  Z <- 1 - e$Z
  Y <- -e$Y
  Z.perm <- 1 - e$Z.perm
  expected <- c(1176, 1225)
  k_values <- c(e$n, e$n - 1)
  for (i in seq_along(k_values)) {
    reference <- ref_count(Z, Y, k_values[i], 0, stephenson(e$s), Z.perm)
    expect_equal(reference, expected[i])
    p <- CMRSS:::pval_cre(Z, Y, k = k_values[i], c = 0, method.list = stephenson(e$s),
                          Z.perm = Z.perm)
    expect_equal(p * ncol(Z.perm), reference, label = sprintf("k = %d", k_values[i]))
  }
})

test_that("a confidence limit separates the values of c that the reference p-value rejects", {
  # com_conf_quant_larger_cre() is the function the paper's scripts call. Its
  # lower limit for the k-th smallest effect is the smallest c, on a grid of
  # step tol, that the combined test does not reject at level alpha. So the
  # reference p-value must be above alpha at the limit and at most alpha one
  # step below it. The example is the 60-unit one, with the two treated
  # outcomes moved up by 0.005 so that no c on the grid makes a treated
  # outcome equal to a control outcome. Each alpha lies between the
  # reference p-value at c = 0 and the one CMRSS 0.2.23 gives. For one
  # statistic those are 65/1770 = 0.037 and 75/1770 = 0.042, and alpha is
  # 0.04. For two statistics they are 98/1770 = 0.055 and 115/1770 = 0.065,
  # and alpha is 0.06. So the reference test rejects c = 0, CMRSS 0.2.23
  # does not, and the two limits differ. With two treated units only the
  # limit for the largest effect, k = 60, is finite.
  skip_if_not_installed("gmp")
  e <- sixty_units()
  Y <- e$Y
  Y[c(11, 60)] <- Y[c(11, 60)] + 0.005
  B <- ncol(e$Z.perm)
  tol <- 0.01
  cases <- list(
    list(methods.list = list(stephenson(e$s)), alpha = 0.04),
    list(methods.list = list(stephenson(2), stephenson(e$s)), alpha = 0.06)
  )
  for (case in cases) {
    limits <- com_conf_quant_larger_cre(e$Z, Y, case$methods.list, nperm = B,
                                        set = "treat", Z.perm = e$Z.perm,
                                        alpha = case$alpha, tol = tol)
    limit <- limits[2]
    expect_true(is.finite(limit))
    p_reference <- function(c) {
      ref_combined_count(e$Z, Y, e$n, c, case$methods.list, e$Z.perm) / B
    }
    what <- sprintf("%d statistics", length(case$methods.list))
    expect_gt(p_reference(limit), case$alpha, label = paste(what, "p at the limit"))
    expect_lte(p_reference(limit - tol), case$alpha,
               label = paste(what, "p one step below the limit"))
  }
})
