# What the correction of rank sums in completely randomized experiments
# must leave as it is.
#
# test-whole-number-cre.R holds the examples in which CMRSS 0.2.23 gives an
# incorrect p-value, because two test statistics that differ are closer than
# the 1e-9 tolerance. The correction replaces the way every test statistic
# is added and compared, not only in those examples. The tests here state
# what CMRSS 0.2.23 already gets right, so that the corrected code is held
# to it: the promise that a randomization test makes about its level, the
# randomization p-value for each kind of score when every assignment is
# listed, and p-values in experiments of the sizes the paper and the regret
# study use. Every test in this file passes with CMRSS 0.2.23.

test_that("when no unit has an effect, the test rejects at level p with probability exactly p", {
  # This is the promise that a randomization test makes. Suppose no unit has
  # an effect, so the outcomes are the same under every assignment, and take
  # each of the 1770 assignments in turn as the one that happened. Each
  # gives a p-value. For any p-value t that some assignment gives, the share
  # of assignments whose p-value is at most t must be exactly t. A larger
  # share would mean that the test rejects a true hypothesis more often
  # than its level allows. A smaller share would mean that it rejects less
  # often than its level allows.
  #
  # CMRSS 0.2.23 meets this promise in the 60-unit example, although its
  # p-values there are not the Stephenson test's. Counting statistics within
  # the tolerance as equal is the same as testing with a statistic that
  # takes fewer distinct values, and in this example that test also rejects
  # at each level with exactly that probability. The corrected code must
  # meet the promise too. The test needs no reference from gmp.
  e <- sixty_units()
  B <- ncol(e$Z.perm)
  share_at_most_own <- function(p) {
    vapply(p, function(t) { sum(p <= t) / length(p) }, numeric(1))
  }

  p_single <- vapply(seq_len(B), function(j) {
    CMRSS:::pval_cre(e$Z.perm[, j], e$Y, k = e$n, c = 0,
                     method.list = stephenson(e$s), Z.perm = e$Z.perm)
  }, numeric(1))
  expect_equal(share_at_most_own(p_single), p_single)

  methods.list <- list(stephenson(2), stephenson(e$s))
  p_combined <- vapply(seq_len(B), function(j) {
    comb_p_val_cre(e$Z.perm[, j], e$Y, k = e$n, c = 0, methods.list = methods.list,
                   Z.perm = e$Z.perm, nperm = B)
  }, numeric(1))
  expect_equal(share_at_most_own(p_combined), p_combined)
})

test_that("with every assignment listed, each kind of score gives the randomization p-value", {
  # With 12 units and 5 treated there are 792 assignments, and listing them
  # all makes the reference p-value the randomization p-value itself. The
  # test goes through the five kinds of score that CMRSS builds, four
  # values of c, and every k from n - m to n, which covers every number of
  # treated units that the hypothesis can let have any effect. TopCount
  # scores are 1 at the top j ranks and 0 below. Ramp scores rise from 1/j
  # to 1 over the top j ranks and are 0 below. CMRSS 0.2.23 already agrees
  # with the reference in all 120 cases, because sums of scores for 12 units
  # that differ are far apart. The corrected code will add every statistic
  # as whole numbers, which is a different route through the code, so the
  # agreement has to be checked again.
  skip_if_not_installed("gmp")
  set.seed(12)
  n <- 12
  m <- 5
  Z <- sample(rep(0:1, c(n - m, m)))
  Y <- round(rnorm(n) + Z, 2)
  Z.perm <- assign_CRE(n, m, Inf)
  kinds <- list(
    list(name = "Wilcoxon", scale = FALSE),
    stephenson(4),
    list(name = "Polynomial", r = 6, std = TRUE, scale = FALSE),
    list(name = "TopCount", j = 3),
    list(name = "Ramp", j = 4)
  )
  for (method.list in kinds) {
    for (k in (n - m):n) {
      for (c in c(-1, 0, 0.5, 1)) {
        p <- CMRSS:::pval_cre(Z, Y, k = k, c = c, method.list = method.list,
                              Z.perm = Z.perm)
        expect_equal(p * ncol(Z.perm), ref_count(Z, Y, k, c, method.list, Z.perm),
                     label = sprintf("%s, k = %d, c = %s", method.list$name, k, c))
      }
    }
  }
})

test_that("Wilcoxon scores still give 4/45 with ten units", {
  # The example that led to the tolerance: units 8 and 9 of ten are treated.
  # Four of the 45 assignments have a rank sum of at least 17. CMRSS 0.2.23
  # already returns 4/45, and it must go on doing so.
  skip_if_not_installed("gmp")
  e <- ranks_as_outcomes(10, c(8, 9))
  wilcoxon <- list(name = "Wilcoxon", scale = FALSE)
  reference <- ref_count(e$Z, e$Y, e$n, 0, wilcoxon, e$Z.perm)
  expect_equal(reference, 4)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = wilcoxon,
                        Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), reference)
})

test_that("scores that a user supplies as fractions keep the tolerance", {
  # CMRSS cannot turn scores it did not build into whole numbers, so for
  # these the 1e-9 rule stays. With the scores (1:10)/10 the sums 0.8 + 0.9
  # and 0.7 + 1 are equal on paper and differ in R's last digit, and the
  # rule is what makes the p-value 4/45 and not 3/45.
  e <- ranks_as_outcomes(10, c(8, 9))
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL,
                        score = (1:10) / 10, Z.perm = e$Z.perm)
  expect_equal(count_from(p, e), 4)
})

test_that("with 1000 random assignments of 50 treated among 100, CMRSS gives the reference p-value", {
  # In an experiment of the size the paper simulates, statistics that differ
  # are rarely within the tolerance of each other, and CMRSS 0.2.23 already
  # agrees with the reference here. The correction must not change that.
  skip_if_not_installed("gmp")
  set.seed(20261213)
  n <- 100
  Z <- sample(rep(0:1, each = n / 2))
  Y <- rnorm(n) + Z
  Z.perm <- assign_CRE(n, n / 2, 1000)
  for (s in c(2, 6, 10, 30)) {
    for (k in c(60, 80, 95, 100)) {
      for (c in c(0, 0.5)) {
        p <- CMRSS:::pval_cre(Z, Y, k = k, c = c, Z.perm = Z.perm,
                              method.list = list(name = "Stephenson", s = s, scale = TRUE))
        expect_equal(p * 1000, ref_count(Z, Y, k, c, stephenson(s), Z.perm),
                     label = sprintf("s = %d, k = %d, c = %s", s, k, c))
      }
    }
  }
})

test_that("with 1157 units and Stephenson s = 500, CMRSS gives the reference p-value", {
  # The regret study runs experiments of this size. The scores choose(r - 1,
  # 499) have up to 342 digits. The largest double has 309 digits, which is
  # why CMRSS 0.2.19 began computing each score already divided by the
  # largest score, as a number between 0 and 1. CMRSS 0.2.23 agrees with
  # the reference here. The corrected code must still do so, and must still
  # return a number and not NA.
  skip_if_not_installed("gmp")
  set.seed(5)
  n <- 1157
  m <- 578
  Z <- sample(rep(0:1, c(n - m, m)))
  Y <- rnorm(n)
  Z.perm <- assign_CRE(n, m, 200)
  cases <- list(c(k = n, c = 0), c(k = n, c = -0.1), c(k = n - 7, c = 0))
  for (case in cases) {
    p <- CMRSS:::pval_cre(Z, Y, k = case[["k"]], c = case[["c"]],
                          method.list = stephenson(500), Z.perm = Z.perm)
    expect_equal(p * 200,
                 ref_count(Z, Y, case[["k"]], case[["c"]], stephenson(500), Z.perm),
                 label = sprintf("k = %d, c = %s", case[["k"]], case[["c"]]))
  }
})

# The experiment for the two tests below: 40 units, 20 treated, and 500
# random assignments.
forty_units <- function() {
  set.seed(41)
  n <- 40
  m <- 20
  Z <- sample(rep(0:1, c(n - m, m)))
  list(n = n, m = m, Z = Z, Y = rnorm(n) + Z, Z.perm = assign_CRE(n, m, 500))
}

test_that("scores with no whole-number form keep ordinary numbers and the tolerance", {
  # A polynomial score of degree 2.5 is (r / (n + 1))^1.5, which is not a
  # whole number divided by one number that all ranks share. So CMRSS adds
  # these scores as ordinary numbers and compares the sums with the 1e-9
  # rule of R/ties.R, as 0.2.23 did. The expected p-value is put together
  # here from the exported functions that return ordinary numbers.
  e <- forty_units()
  half <- list(name = "Polynomial", r = 2.5, std = TRUE, scale = FALSE)
  for (k in c(25, 35, 40)) {
    expected <- CMRSS:::share_at_least(
      null_dist(e$n, e$m, method.list = half, Z.perm = e$Z.perm),
      min_stat(e$Z, e$Y, k, 0, method.list = half)
    )
    p <- CMRSS:::pval_cre(e$Z, e$Y, k = k, c = 0, method.list = half, Z.perm = e$Z.perm)
    expect_identical(p, expected, label = sprintf("k = %d", k))
  }

  # A combined test may mix such a score with one that has whole numbers.
  # A user may also supply the null statistics as a matrix of ordinary
  # numbers, and then every statistic keeps the 1e-9 rule. In this
  # experiment no two statistics that differ are within 1e-9 of each other,
  # so the two ways must give one p-value.
  methods.list <- list(half, stephenson(6))
  supplied <- null_dist_multiple(e$n, e$m, methods.list, Z.perm = e$Z.perm)
  for (k in c(25, 35, 40)) {
    p_mixed <- comb_p_val_cre(e$Z, e$Y, k = k, c = 0, methods.list = methods.list,
                              Z.perm = e$Z.perm, nperm = 500)
    p_supplied <- comb_p_val_cre(e$Z, e$Y, k = k, c = 0, methods.list = methods.list,
                                 nperm = 500, stat.null.mult = supplied)
    expect_identical(p_mixed, p_supplied, label = sprintf("k = %d", k))
  }

  # With s above n every Stephenson score is 0, and CMRSS 0.2.23 returns
  # NA. The correction does not change that case.
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = stephenson(45),
                        Z.perm = e$Z.perm)
  expect_true(is.na(p))
})

test_that("a supplied Z.perm whose columns have unequal numbers of treated units keeps ordinary numbers", {
  # The whole numbers stand in for the scores only because every assignment
  # has the same number of treated units. Here 100 of the 500 columns have
  # 15 treated units and the others have 20. With scale = TRUE the scores
  # are centered, and whole-number scores are not, so the two would rank
  # the columns differently. CMRSS must go on returning what the scores
  # themselves give. The last line shows that uncentered scores give
  # another p-value here.
  e <- forty_units()
  Z.odd <- e$Z.perm
  for (j in 1:100) {
    Z.odd[which(Z.odd[, j] == 1)[1:5], j] <- 0
  }
  from_scores <- function(method.list) {
    CMRSS:::share_at_least(
      null_dist(e$n, e$m, method.list = method.list, Z.perm = Z.odd),
      min_stat(e$Z, e$Y, 35, 0, method.list = method.list)
    )
  }
  scaled <- list(name = "Stephenson", s = 6, scale = TRUE)
  p <- CMRSS:::pval_cre(e$Z, e$Y, k = 35, c = 0, method.list = scaled, Z.perm = Z.odd)
  expect_identical(p, from_scores(scaled))
  expect_false(from_scores(scaled) == from_scores(stephenson(6)))
})
