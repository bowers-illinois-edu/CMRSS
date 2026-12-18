# The values of zeta that cmrss() combines when the user gives none.
#
# Jake decided on 2026-12-13 that cmrss() takes the rule of the deck he sent
# to Xinran Li on 2026-12-11 as its default
# (Memos/xinran_degrees_2026-12/deck/slides_q.pdf in the paper's repository,
# slides 4, 7, 13, 18, 19, and 24). The polynomial test with zeta adds the
# scores (rank / (n + 1))^(zeta - 1) of the treated units, and the combined
# test uses several values of zeta. The rule chooses them in four steps.
#
#   1. The lowest value of zeta is 1.01. When the user tells cmrss() that a
#      share b of the units have the lowest outcome (the argument
#      tied_share, decision F below) and (1 + 1 / log(1 / b)) / 2 is above
#      1.01, that number is the lowest value of zeta. It is above 1.01 when
#      b is above 0.375 (slide 7).
#   2. The highest value of zeta is n / 2 without strata (slide 10). With
#      strata, cmrss() first adds the strata's statistics at each value of
#      zeta and then takes the largest of those sums over the values of
#      zeta. The deck calls this order "strata first". For it the highest
#      value of zeta for a stratum of n_s units is n_s (slide 11).
#   3. Every two consecutive values of zeta a < b have the same ratio
#      (2 b - 1) / (2 a - 1), and that ratio is at most
#      ((1 + sqrt(1 - 0.98^2)) / 0.98)^4 = 2.24. Suppose no unit has an
#      effect. Over the random assignments, the statistic at any value of
#      zeta between the lowest and the highest then has correlation at least
#      0.98 with the statistic at the nearest value of zeta in the set
#      (slide 16).
#   4. The number of values of zeta is the smallest that keeps the ratio at
#      or below 2.24 (slide 17). With strata every stratum has the same
#      number of values of zeta, the largest that any stratum needs (slide
#      19).
#
# The tests call three internal functions.
# default_degrees(n, highest = n / 2, tied_share = 0) returns the values of
# zeta for one set of n units, where tied_share is the share b of step 1.
# default_degrees_strata(nb, tied_share) takes the sizes of the strata and
# returns one set of values of zeta for each stratum.
# tied_share_at_lowest(y) returns the share of the outcomes y at their
# lowest value (decision C).
#
# The rule is for zeta in polynomial scores. With scores = "stephenson" the
# parameter s must be a whole number, and cmrss() keeps the default of
# 2026-10-05 for it (test-cmrss.R).
#
# Jake added six decisions on 2026-12-14.
#
#   A. Every value of zeta is rounded to two decimals. In a completely
#      randomized experiment CMRSS stops with an error at a value of zeta
#      with more than three decimals, because it computes the scores without
#      rounding error from a value of zeta written as a fraction with
#      denominator 1000 at most. Rounding breaks the equal ratios of step 3,
#      so the tests check what rounding leaves of them (one_ratio_fits()
#      below).
#   B. When the lowest value of zeta from slide 7, (1 + 1 / log(1 / b)) / 2,
#      reaches or passes the highest value of zeta, the set is the highest
#      value of zeta alone.
#   C. tied_share_at_lowest() counts the units at the lowest outcome only
#      when at least two units share that outcome. Otherwise it returns 0.
#   D. When every stratum has 2 units, cmrss() uses the single value
#      zeta = 2, and print() says that with matched pairs every value of
#      zeta gives the sign test. When pairs mix with larger strata, cmrss()
#      keeps the full set.
#   E. print() says "values of zeta" in place of "degrees". It keeps one
#      line when every block's set runs from 1.01 to its own highest value
#      of zeta, and adds one line for each block that differs, with that
#      block's range and the reason.
#   F. cmrss() does not compute b from the observed outcomes. The lowest
#      value of zeta is 1.01 unless the user gives b in the argument
#      tied_share, or gives the values of zeta in s. When some unit has an
#      effect, the observed outcomes change with the assignment Z, so a b
#      computed from them changes with Z, and so does the set of values of
#      zeta. The proof that P(p <= alpha) <= alpha under H_{k,c} uses one
#      set at every Z (Memos/cmrss_memos/zeta_from_observed_outcomes_2026-12-14.qmd and
#      Memos/cmrss_memos/zeta_proof_search_2026-12-14.qmd). The two tests of every
#      assignment near the end of this file have examples in which
#      P(p <= t) was above t with b from the observed outcomes.
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)
#
# The interface for decision F is the team lead's, of 2026-12-14, for Jake
# to review with these tests. tied_share = NULL, the default, means b = 0
# in every block. In a completely randomized experiment the user gives one
# number from 0 to 1. In a stratified experiment the user gives one number,
# which cmrss() uses in every block, or one number for each block, in the
# order of the sorted block labels or with the block labels as names. When
# the user gives neither tied_share nor s, the scores are polynomial, and
# tied_share_at_lowest() is above 0.38 in some block, cmrss() gives one
# warning of class "cmrss_tied_share_warning".
#
#   G. Jake, 2026-12-14: "We need to warn the user so that they can change
#      their lowest zeta in the presence of such ties". So the condition is
#      a warning, not a message. Its text gives the observed share b, the
#      lowest value of zeta that slide 7 recommends for that b, and the
#      value of tied_share that the user can copy into the call. cmrss()
#      gives the warning only when that tied_share would change the values
#      of zeta: in a design of matched pairs the set is zeta = 2 whatever b
#      is, so cmrss() gives no warning there.
#
# Every test here uses set = "treat", except the test of one warning with
# set = "all". tied_share sets the values of zeta for treated units. Since
# 2026-12-17 the share at the highest outcome, tied_share_highest, sets
# them for control units: see test-cmrss-tied-share-highest.R.

largest_ratio <- ((1 + sqrt(1 - 0.98^2)) / 0.98)^4

# The warnings of class "cmrss_tied_share_warning" that a call to cmrss()
# gives. Most of the data in the tests that use this function have tied
# outcomes, so cmrss() also gives its ties warning. test-cmrss.R tests that
# warning, and it is muffled here. Any other warning is left alone, so that
# a test fails when cmrss() warns about something else.
tied_share_warnings <- function(expr) {
  caught <- list()
  withCallingHandlers(
    expr,
    cmrss_tied_share_warning = function(cnd) {
      caught[[length(caught) + 1]] <<- cnd
      invokeRestart("muffleWarning")
    },
    cmrss_ties_warning = function(cnd) {
      invokeRestart("muffleWarning")
    }
  )
  caught
}

# A completely randomized experiment of 30 units and a stratified one with
# strata of 5, 12, and 13 units, as in test-cmrss.R.
default_cre <- function() {
  set.seed(101)
  d <- data.frame(z = sample(rep(c(1, 0), c(15, 15))))
  d$y <- rnorm(30) + 2 * d$z
  d
}
default_sre <- function() {
  set.seed(102)
  sizes <- c(5, 12, 13)
  site <- factor(rep(c("a", "b", "c"), sizes))
  z <- unlist(lapply(sizes, function(nb) {
    sample(rep(c(1, 0), c(ceiling(nb / 2), floor(nb / 2))))
  }))
  data.frame(site = site, z = z, y = rnorm(sum(sizes)) + 2 * z)
}
polynomial_list <- function(degrees) {
  lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) })
}

# TRUE when every value of zeta has at most two decimals (decision A). A
# value of zeta with two decimals times 100 is a whole number up to the
# rounding of R's numbers, which is about 2e-16 of the product: below 1e-9
# for any value of zeta up to 52,000 (n = 104,000), and so far below the
# 1e-6 allowed here.
has_two_decimals <- function(degrees) {
  all(abs(degrees * 100 - round(degrees * 100)) < 1e-6)
}

# TRUE when one ratio could have produced these rounded values of zeta
# (decision A). Before rounding, every two consecutive values of zeta have
# the same ratio rho of 2 * zeta - 1. Rounding to two decimals moves a value
# of zeta by at most 0.005, so it moves 2 * zeta - 1 by at most 0.01. Write
# A for 2 * zeta - 1 after rounding. Before rounding that number lay between
# A - 0.01 and A + 0.01, so for each pair of neighbors rho lies between
# (A_next - 0.01) / (A + 0.01) and (A_next + 0.01) / (A - 0.01). One rho
# serves every pair only if the largest of the lower ends is at most the
# smallest of the upper ends. A is at least 2 * 1.01 - 1 = 1.02, so A - 0.01
# is never 0. The check holds whether a rule rounds the lowest value of zeta
# before it computes the others or after.
one_ratio_fits <- function(degrees) {
  A <- 2 * degrees - 1
  K <- length(A)
  lower <- (A[-1] - 0.01) / (A[-K] + 0.01)
  upper <- (A[-1] + 0.01) / (A[-K] - 0.01)
  max(lower) <= min(upper)
}

# The ratio of 2 * zeta - 1 that the rule uses before it rounds. Jake
# decided on 2026-12-14 that the limit of 2.24 applies to this ratio and not
# to the ratios of the rounded values of zeta. The rule spaces K values of
# zeta from the lowest to the highest by one ratio, so that ratio is
# ((2 * highest - 1) / (2 * lowest - 1))^(1 / (K - 1)). Rounding to two
# decimals leaves the ends 1.01 and n / 2 as they are, so with those ends
# this is the rule's ratio itself. When ties raise the lowest value of zeta
# L, rounding moves L by at most 0.005, which changes the ratio by a factor
# of at most ((2 L - 1 + 0.01) / (2 L - 1))^(1 / (K - 1)): 1.0003 for
# L = 2.74 and K = 8. The sets tested with a raised lowest value of zeta
# have ratios near 2.17, far enough below 2.24 for that.
ratio_before_rounding <- function(degrees) {
  K <- length(degrees)
  ((2 * degrees[K] - 1) / (2 * degrees[1] - 1))^(1 / (K - 1))
}

# The lowest correlation that a value of zeta between the lowest and the
# highest has with the nearest value of zeta in the set. When no unit has an
# effect, the correlation of the statistics at two values of zeta, over the
# random assignments, is the correlation of their two sets of scores over
# the ranks. The formula for the largest ratio rests on an approximation to
# that correlation, so the tests compute the correlation itself. For each of
# 300 values of zeta between the lowest and the highest the function takes
# the largest correlation with a value of zeta in the set, and it returns
# the smallest of those 300.
lowest_correlation <- function(degrees, n) {
  u <- seq_len(n) / (n + 1)
  x <- seq(log(2 * degrees[1] - 1), log(2 * degrees[length(degrees)] - 1), length.out = 300)
  between <- (exp(x) + 1) / 2
  min(vapply(between, function(d) {
    max(vapply(degrees, function(s) { cor(u^(d - 1), u^(s - 1)) }, numeric(1)))
  }, numeric(1)))
}

# TRUE when rounded values of zeta agree with the numbers a slide prints to
# three significant digits. A printed number p is within half a unit in its
# third digit of the value of zeta before rounding, which is
# 0.5 * 10^(floor(log10(p)) - 2): 0.005 for 1.60, 0.05 for 22.6, and 0.5 for
# 109. The rounded value of zeta is within 0.005 of the value of zeta before
# rounding. So the two can differ by at most the sum. Comparing signif(zeta,
# 3) with p would instead depend on how R rounds a number such as 26.25 that
# ends in 5.
close_to_printed <- function(degrees, printed) {
  allowed <- 0.5 * 10^(floor(log10(printed)) - 2) + 0.005
  length(degrees) == length(printed) && all(abs(degrees - printed) <= allowed + 1e-12)
}

test_that("1,000 units get the ten values of zeta that slide 18 prints, rounded to two decimals", {
  # Decision A (2026-12-14): the values of zeta have two decimals. Rounding
  # them moves none by more than close_to_printed() allows.
  degrees <- CMRSS:::default_degrees(1000)
  expect_true(has_two_decimals(degrees))
  expect_true(close_to_printed(degrees,
                               c(1.01, 1.60, 2.86, 5.56, 11.4, 23.9, 50.8, 109, 233, 500)))
})

test_that("the set runs from 1.01 to n / 2 in two-decimal values of zeta from one ratio of at most 2.24 before rounding, with no value to spare", {
  # Decision A (2026-12-14): the values of zeta are rounded to two decimals,
  # so their ratios are no longer equal. one_ratio_fits() checks that one
  # ratio before rounding could have produced them. Jake decided on
  # 2026-12-14 that the limit of 2.24 applies to that ratio, before rounding
  # (ratio_before_rounding()).
  for (n in c(30, 60, 233, 1000, 104000)) {
    degrees <- CMRSS:::default_degrees(n)
    K <- length(degrees)
    expect_true(has_two_decimals(degrees), label = sprintf("two decimals, n = %d", n))
    expect_identical(degrees[1], 1.01, label = sprintf("lowest value of zeta, n = %d", n))
    # The highest value of zeta has to be n / 2 itself, not a number that
    # differs from it in the 16th digit. CMRSS adds scores without rounding
    # when the value of zeta is a whole number, and 30.000000000000007 is
    # not one.
    expect_identical(degrees[K], n / 2, label = sprintf("highest value of zeta, n = %d", n))
    expect_true(one_ratio_fits(degrees), label = sprintf("one ratio, n = %d", n))
    expect_lte(ratio_before_rounding(degrees), largest_ratio + 1e-9,
               label = sprintf("ratio before rounding, n = %d", n))
    # One value fewer would need a ratio above the largest allowed.
    expect_gt(((2 * degrees[K] - 1) / (2 * degrees[1] - 1))^(1 / (K - 2)), largest_ratio,
              label = sprintf("ratio with one value of zeta fewer, n = %d", n))
  }
  expect_length(CMRSS:::default_degrees(233), 8)
})

test_that("at 290 and 1,452 units the ratio before rounding is at most 2.24, and the rounded values of zeta keep every correlation at or above 0.98", {
  # With one unit more than 290 or than 1,452 the set would gain a value of
  # zeta, so at these two sizes the ratio before rounding is 2.24041 and
  # 2.24048, just below largest_ratio = 2.24062. Rounding each value of zeta
  # on its own can push the ratio of two rounded values of zeta above 2.24.
  # At 290 units the second and third values of zeta before rounding are
  # (1.02 * 2.24041 + 1) / 2 = 1.6426 and
  # (1.02 * 2.24041^2 + 1) / 2 = 3.0599. Rounded they are 1.64 and 3.06, and
  # the ratio of 2 * zeta - 1 between them is 5.12 / 2.28 = 2.2456. Jake
  # decided on 2026-12-14 that the limit of 2.24 applies before rounding,
  # and that after rounding the lowest correlation must still be at least
  # 0.98. So the test checks the ratio before rounding and the correlation
  # of the rounded values of zeta, and not the ratios of the rounded values
  # of zeta. A computation on 2026-12-14, with each value of zeta rounded on
  # its own, gave lowest correlations of 0.98033 for 290 units and 0.98014
  # for 1,452
  # (Memos/cmrss_memos/three_ways_to_add_scores_check/implementation/rounded_degrees.R).
  for (n in c(290, 1452)) {
    degrees <- CMRSS:::default_degrees(n)
    expect_true(has_two_decimals(degrees), label = sprintf("two decimals, n = %d", n))
    expect_true(one_ratio_fits(degrees), label = sprintf("one ratio, n = %d", n))
    # Decision of 2026-12-14: the limit of 2.24 applies before rounding.
    expect_lte(ratio_before_rounding(degrees), largest_ratio + 1e-9,
               label = sprintf("ratio before rounding, n = %d", n))
    # Decision of 2026-12-14: after rounding, every correlation is at least
    # 0.98.
    expect_gte(lowest_correlation(degrees, n), 0.98,
               label = sprintf("lowest correlation after rounding, n = %d", n))
  }
})

test_that("every value of zeta between the lowest and the highest has correlation at least 0.98 with a value of zeta in the set", {
  # This is what the largest ratio is for (lowest_correlation() above). The
  # smallest correlation must be at least 0.98. The values of zeta are the
  # rounded ones of decision A (2026-12-14). With each value of zeta rounded
  # on its own to two decimals, a computation on 2026-12-14 gave 0.98204 for
  # 12 units, 0.98184 for 233, 0.98215 for 1,000, and 0.98144 for a stratum
  # of 13 units whose highest value of zeta is 13
  # (Memos/cmrss_memos/three_ways_to_add_scores_check/implementation/
  # rounded_degrees.R). The sizes where the correlation is lowest, 290 and
  # 1,452 units, have their own test above.
  for (n in c(12, 233, 1000)) {
    expect_gte(lowest_correlation(CMRSS:::default_degrees(n), n), 0.98,
               label = sprintf("lowest correlation, n = %d", n))
  }
  # A set that starts higher because 80 percent of the units share the
  # lowest outcome, and a set for a stratum, which ends at the stratum's
  # size.
  expect_gte(lowest_correlation(CMRSS:::default_degrees(1000, tied_share = 0.8), 1000), 0.98)
  expect_gte(lowest_correlation(CMRSS:::default_degrees(13, highest = 13), 13), 0.98)
})

test_that("default_degrees() raises the lowest value of zeta when the share it is given is above 0.375", {
  # Slide 7: with a share b of the units at the lowest outcome, the lowest
  # value of zeta is (1 + 1 / log(1 / b)) / 2 when that is above 1.01. The
  # deck gives 1.48 for 60 percent and 2.74 for 80 percent.
  expect_identical(CMRSS:::default_degrees(1000, tied_share = 0)[1], 1.01)
  expect_identical(CMRSS:::default_degrees(1000, tied_share = 0.2)[1], 1.01)
  # The lowest value of zeta starts to rise at a share of 0.375 and not at
  # one half. At 40 percent it is
  # (1 + 1 / log(1 / 0.4)) / 2 = (1 + 1.0913) / 2 = 1.0457, which is 1.05 to
  # two decimals (decision A, 2026-12-14). At 60 percent it is
  # (1 + 1.9576) / 2 = 1.4788, so 1.48, and at 80 percent
  # (1 + 4.4814) / 2 = 2.7407, so 2.74.
  expect_equal(CMRSS:::default_degrees(1000, tied_share = 0.4)[1], 1.05)
  expect_equal(CMRSS:::default_degrees(1000, tied_share = 0.6)[1], 1.48)
  expect_equal(CMRSS:::default_degrees(1000, tied_share = 0.8)[1], 2.74)
  # The set still ends at n / 2 and keeps its ratio before rounding at or
  # below 2.24 (decision of 2026-12-14 that the limit applies before
  # rounding).
  degrees <- CMRSS:::default_degrees(1000, tied_share = 0.8)
  expect_identical(degrees[length(degrees)], 500)
  expect_lte(ratio_before_rounding(degrees), largest_ratio + 1e-9)
})

test_that("two units get the single value zeta = 2, as a matched pair does", {
  # This is the team lead's reading, on 2026-12-14, of Jake's decision of
  # 2026-12-14 about matched pairs, for Jake to confirm: a completely
  # randomized experiment of 2 units is one pair, so it gets the single
  # value zeta = 2, as cmrss() gives every stratum of matched pairs. With
  # one of two units treated, every increasing score gives the same test, so
  # zeta changes no p-value. Before, this test asked for 1.01, the lowest
  # value of zeta, because n / 2 = 1 is below it.
  expect_identical(CMRSS:::default_degrees(2), 2)
})

test_that("when the lowest value of zeta from slide 7 reaches the highest, the set is the highest value of zeta alone", {
  # Decision B (2026-12-14). 10 units with 9 at the lowest outcome have
  # b = 0.9. Slide 7 gives (1 + 1 / log(1 / 0.9)) / 2 = 5.2456, which passes
  # the highest value of zeta, n / 2 = 5. So the set is 5 alone.
  expect_gt((1 + 1 / log(1 / 0.9)) / 2, 10 / 2)
  expect_identical(CMRSS:::default_degrees(10, tied_share = 0.9), 5)
  # When every outcome is the same, b = 1 and log(1 / b) = 0, so slide 7's
  # formula is infinite and passes every highest value of zeta.
  expect_identical((1 + 1 / log(1 / 1)) / 2, Inf)
  expect_identical(CMRSS:::default_degrees(10, tied_share = 1), 5)
})

test_that("cmrss() uses n / 2 alone when the user gives a share of 0.9 or of 1 for 10 units", {
  # Decision B (2026-12-14), through cmrss(). The two examples of the test
  # above, in a completely randomized experiment of 10 units with 5
  # treated, where n / 2 = 5. In the first, 9 of the 10 outcomes are the
  # lowest and the user says so. In the second every outcome is the same.
  set.seed(103)
  d <- data.frame(z = sample(rep(c(1, 0), c(5, 5))))
  d$y <- c(rep(0, 9), 1)
  fit <- suppressWarnings(cmrss(y ~ z, data = d, set = "treat", tied_share = 0.9,
                                nperm = 100, tol = 0.1))
  expect_identical(fit$s, 5)
  d$y <- rep(1, 10)
  fit <- suppressWarnings(cmrss(y ~ z, data = d, set = "treat", tied_share = 1,
                                nperm = 100, tol = 0.1))
  expect_identical(fit$s, 5)
})

test_that("without tied_share cmrss() starts at 1.01 when 9 of 10 outcomes, or all 10, are the lowest, and gives one warning", {
  # Decision F (2026-12-14). The data of the test above, with no
  # tied_share. cmrss() does not compute b from the outcomes, so the set is
  # the one for b = 0. The observed shares, 0.9 and 1, are above 0.38, so
  # cmrss() gives its warning, once.
  set.seed(103)
  d <- data.frame(z = sample(rep(c(1, 0), c(5, 5))))
  d$y <- c(rep(0, 9), 1)
  sent <- tied_share_warnings(fit <- cmrss(y ~ z, data = d, set = "treat",
                                           nperm = 100, tol = 0.1))
  expect_identical(fit$s, CMRSS:::default_degrees(10))
  expect_length(sent, 1)
  # With every outcome the same, cmrss() gives its ties warning once, as
  # for any tied outcomes, and the warning about tied_share once.
  d$y <- rep(1, 10)
  warned <- 0
  sent <- 0
  withCallingHandlers(
    fit <- cmrss(y ~ z, data = d, set = "treat", nperm = 100, tol = 0.1),
    cmrss_ties_warning = function(cnd) {
      warned <<- warned + 1
      invokeRestart("muffleWarning")
    },
    cmrss_tied_share_warning = function(cnd) {
      sent <<- sent + 1
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(fit$s, CMRSS:::default_degrees(10))
  expect_identical(warned, 1)
  expect_identical(sent, 1)
})

test_that("strata of 10, 50, and 100 units get the sets of slide 19", {
  # With the "strata first" rule each stratum's highest value of zeta is its
  # size, and every stratum has as many values of zeta as the largest
  # stratum needs, which is 8 here. The numbers are the ones the deck's
  # notes print for the right-hand plot of slide 19, to three digits, with
  # one change. The notes print 22.5 for the sixth value of zeta for the
  # stratum of 100 units. The rule gives 22.553 there, which is 22.6 to
  # three digits, and the script that draws the slide
  # (deck/figures_strata_sets.R) checks 22.6.
  sets <- CMRSS:::default_degrees_strata(c(10, 50, 100))
  expect_length(sets, 3)
  printed <- list(
    c(1.01, 1.27, 1.68, 2.29, 3.21, 4.62, 6.76, 10),
    c(1.01, 1.48, 2.38, 4.12, 7.47, 13.9, 26.2, 50),
    c(1.01, 1.58, 2.80, 5.39, 10.9, 22.6, 47.3, 100)
  )
  for (s in 1:3) {
    # We compare the values of zeta one by one, each within what
    # close_to_printed() allows. If we gave expect_equal() a tolerance
    # instead, we would compare the average difference over the eight values
    # of zeta, and a second value of 1.75 in place of 1.58 would pass beside
    # a highest value of 100. The values of zeta have two decimals (decision
    # A, 2026-12-14).
    expect_true(has_two_decimals(sets[[s]]), label = sprintf("two decimals, stratum %d", s))
    expect_true(close_to_printed(sets[[s]], printed[[s]]),
                label = sprintf("stratum %d", s))
    expect_identical(sets[[s]][8], c(10, 50, 100)[s])
  }
})

test_that("cmrss() uses the default values of zeta in a completely randomized experiment", {
  d <- default_cre()
  degrees <- CMRSS:::default_degrees(30)
  set.seed(1)
  fit <- cmrss(y ~ z, data = d, set = "treat", nperm = 500, alpha = 0.1)
  expect_identical(fit$s, degrees)
  set.seed(1)
  by_hand <- com_conf_quant_larger_cre(d$z, d$y, polynomial_list(degrees), nperm = 500,
                                       set = "treat", alpha = 0.1, tol = 0.01)
  expect_equal(fit$bounds$lower, by_hand)
})

test_that("with 60 percent of the outcomes at the lowest value, cmrss() starts at 1.01, and at 1.48 when the user gives tied_share = 0.6", {
  # Decision F (2026-12-14). 18 of 30 units, 60 percent, have the outcome
  # 0, the lowest. Without tied_share the set is the one for b = 0, and
  # cmrss() gives its warning because 0.6 is above 0.38.
  d <- default_cre()
  d$y <- c(rep(0, 18), seq_len(12))
  sent <- tied_share_warnings(fit <- cmrss(y ~ z, data = d, set = "treat",
                                           nperm = 200, tol = 0.1))
  expect_identical(fit$s, CMRSS:::default_degrees(30))
  expect_identical(fit$s[1], 1.01)
  expect_length(sent, 1)
  # The warning says that the lowest value of zeta stayed at 1.01, gives
  # the observed share, and points to the argument. How the warning
  # writes the share is not decided, so "60 percent", "0.60", and "0.6"
  # all pass.
  text <- conditionMessage(sent[[1]])
  expect_match(text, "1.01", fixed = TRUE)
  expect_match(text, "tied_share", fixed = TRUE)
  expect_match(text, "60|0\\.6")
  # Decision G: the warning gives the lowest value of zeta that slide 7
  # recommends for b = 0.6, (1 + 1 / log(1 / 0.6)) / 2 = 1.48, and the
  # argument that the user can copy.
  expect_match(text, "1.48", fixed = TRUE)
  expect_match(text, "tied_share = 0.6", fixed = TRUE)
  # The call that the warning offers uses a share computed from the
  # observed outcomes, which is the case where P(p <= alpha) can be above
  # alpha. The warning says so right after the call (Jake, 2026-12-17).
  expect_match(text, paste("tied_share = 0.6. This 0.6 comes from the observed",
                           "outcomes. With such a tied_share, we have proved"),
               fixed = TRUE)
  # With tied_share = 0.6 the set is the one slide 7 recommends for
  # b = 0.6, and cmrss() gives no warning.
  sent <- tied_share_warnings(fit <- cmrss(y ~ z, data = d, set = "treat",
                                           tied_share = 0.6, nperm = 200, tol = 0.1))
  expect_identical(fit$s, CMRSS:::default_degrees(30, tied_share = 0.6))
  expect_equal(fit$s[1], 1.48)
  expect_length(sent, 0)
  # A user who gives tied_share = 0 has chosen b, so cmrss() sends no
  # warning.
  sent <- tied_share_warnings(fit <- cmrss(y ~ z, data = d, set = "treat",
                                           tied_share = 0, nperm = 200, tol = 0.1))
  expect_identical(fit$s, CMRSS:::default_degrees(30))
  expect_length(sent, 0)
})

test_that("cmrss() gives no warning when the user gives s, when the scores are Stephenson scores, or when 30 percent or none of the outcomes are tied at the lowest value", {
  # Decision F (2026-12-14). The warning is for a user who let cmrss()
  # choose the values of zeta and whose data have a share above 0.38 at
  # the lowest outcome. The same 18 tied units of 30 as above.
  d <- default_cre()
  d$y <- c(rep(0, 18), seq_len(12))
  expect_length(tied_share_warnings(cmrss(y ~ z, data = d, set = "treat", s = c(2, 6),
                                          nperm = 200, tol = 0.1)), 0)
  expect_length(tied_share_warnings(cmrss(y ~ z, data = d, set = "treat",
                                          scores = "stephenson", nperm = 200, tol = 0.1)), 0)
  # 9 of 30 units, 30 percent, at the lowest outcome: below 0.38. The
  # formula of slide 7 passes 1.01 at b = exp(-1 / 1.02) = 0.3752, and the
  # warning is to come above 0.38. No test here has a share between those
  # two numbers.
  d$y <- c(rep(0, 9), seq_len(21))
  expect_length(tied_share_warnings(cmrss(y ~ z, data = d, set = "treat",
                                          nperm = 200, tol = 0.1)), 0)
  # No two outcomes the same.
  d <- default_cre()
  expect_length(tied_share_warnings(cmrss(y ~ z, data = d, set = "treat",
                                          nperm = 200, tol = 0.1)), 0)
})

test_that("cmrss() uses each stratum's own default values of zeta in a stratified experiment", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  d <- default_sre()
  sets <- CMRSS:::default_degrees_strata(c(5, 12, 13))
  set.seed(4)
  fit <- cmrss(y ~ z | site, data = d, set = "treat", nperm = 300,
               tol = 0.05, opt.method = "ILP_highs")
  expect_identical(fit$s, sets)
  # Statistic h uses the h-th value of zeta in each stratum's set.
  K <- length(sets[[1]])
  methods.list.all <- lapply(seq_len(K), function(h) {
    lapply(sets, function(degrees) {
      list(name = "Polynomial", r = degrees[h], std = TRUE, scale = FALSE)
    })
  })
  set.seed(4)
  by_hand <- com_block_conf_quant_larger(d$z, d$y, d$site, set = "treat",
                                         methods.list.all = methods.list.all,
                                         opt.method = "ILP_highs",
                                         null.max = 300, tol = 0.05,
                                         alpha = 0.05)
  expect_equal(fit$bounds$lower, by_hand)
})

test_that("in a stratified experiment cmrss() starts every stratum's set at 1.01 without tied_share, and uses the share that the user gives for each stratum", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # The notes for slide 19: the rule about the lowest outcome uses each
  # stratum's own units and that stratum's own lowest outcome. Four of the
  # five units of stratum a, 80 percent, get the outcome 10. That is the
  # lowest outcome of stratum a and not of the experiment, because every
  # outcome in strata b and c is below 3. In strata b and c one unit has
  # the lowest outcome, so tied_share_at_lowest() is 0 there (decision C,
  # 2026-12-14).
  d <- default_sre()
  d$y[d$site == "a"] <- c(10, 10, 10, 10, 11)
  shares <- vapply(split(d$y, d$site), CMRSS:::tied_share_at_lowest, numeric(1))
  expect_identical(unname(shares), c(0.8, 0, 0))
  # Decision F (2026-12-14): without tied_share every set starts at 1.01,
  # and cmrss() gives one warning because 0.8 is above 0.38.
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_identical(fit$s, CMRSS:::default_degrees_strata(c(5, 12, 13)))
  expect_length(sent, 1)
  # With the three shares given, the set of stratum a starts at 2.74 and
  # the sets of strata b and c start at 1.01. cmrss() gives no warning.
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           tied_share = c(0.8, 0, 0), nperm = 100,
                                           tol = 0.1, opt.method = "ILP_highs"))
  expect_identical(fit$s, CMRSS:::default_degrees_strata(c(5, 12, 13),
                                                         tied_share = c(0.8, 0, 0)))
  lowest <- vapply(fit$s, function(degrees) { degrees[1] }, numeric(1))
  expect_equal(round(lowest, 2), c(2.74, 1.01, 1.01))
  expect_length(sent, 0)
})

test_that("cmrss() gives one warning when two strata each have more than 38 percent of their units at the lowest outcome", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # Four of 5 units in stratum a and 6 of 12 in stratum b are at their
  # stratum's lowest outcome, shares of 0.8 and 0.5. One call sends one
  # warning, not one for each stratum.
  d <- default_sre()
  d$y[d$site == "a"] <- c(10, 10, 10, 10, 11)
  d$y[d$site == "b"] <- c(rep(-5, 6), seq_len(6))
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_length(sent, 1)
  expect_identical(fit$s, CMRSS:::default_degrees_strata(c(5, 12, 13)))
  # Decision G: the warning gives, for each of the two strata, the lowest
  # value of zeta that slide 7 recommends: (1 + 1 / log(1 / 0.8)) / 2 = 2.74
  # and (1 + 1 / log(1 / 0.5)) / 2 = 1.22. It gives a value of tied_share
  # with the block labels as names, which the user can copy. With that
  # value cmrss() uses the sets that slide 7 recommends and gives no
  # warning.
  text <- conditionMessage(sent[[1]])
  expect_match(text, "2.74", fixed = TRUE)
  expect_match(text, "1.22", fixed = TRUE)
  expect_match(text, "tied_share = c(a = 0.8, b = 0.5, c = 0)", fixed = TRUE)
  # As without blocks, the warning says that the shares in the call it
  # offers come from the observed outcomes.
  expect_match(text, paste("c = 0). These shares come from the observed outcomes.",
                           "With such a tied_share, we have proved"),
               fixed = TRUE)
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           tied_share = c(a = 0.8, b = 0.5, c = 0),
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_length(sent, 0)
  expect_identical(fit$s, CMRSS:::default_degrees_strata(c(5, 12, 13),
                                                         tied_share = c(0.8, 0.5, 0)))
})

test_that("a share just above 0.375 that leaves the lowest value of zeta at 1.01 after rounding gives no warning", {
  # Decision G (2026-12-14). With 377 of 1,000 units at the lowest outcome,
  # slide 7 gives (1 + 1 / log(1 / 0.377)) / 2 = 1.0125, which rounds to
  # 1.01. The set for b = 0.377 still differs from the set for b = 0 in a
  # middle value, by 0.01. The warning tells the user about a higher lowest
  # value of zeta, and here there is none, so cmrss() gives no warning.
  # warn_tied_share() is the function that cmrss() calls to warn.
  y <- c(rep(0, 377), seq_len(623))
  with_b <- CMRSS:::default_degrees(1000, tied_share = 0.377)
  expect_identical(with_b[1], 1.01)
  expect_false(identical(with_b, CMRSS:::default_degrees(1000)))
  expect_no_warning(CMRSS:::warn_tied_share(y, rep(1, 1000), 1000, NULL))
  # With 400 of 1,000 the lowest value is (1 + 1 / log(1 / 0.4)) / 2 = 1.05,
  # and cmrss() warns.
  y <- c(rep(0, 400), seq_len(600))
  expect_warning(CMRSS:::warn_tied_share(y, rep(1, 1000), 1000, NULL),
                 class = "cmrss_tied_share_warning")
})

test_that("with the default set = 'all' cmrss() gives its warning about tied_share once, not once for the treated units and once for the control units", {
  # Decision G (2026-12-14). With set = "all" cmrss() computes bounds for
  # the effects among the treated units and among the control units. The
  # user called cmrss() once, so the user gets one warning. The same 18
  # tied units of 30 as above. No units tie at the highest outcome, so the
  # one warning is about the treated units alone.
  d <- default_cre()
  d$y <- c(rep(0, 18), seq_len(12))
  sent <- tied_share_warnings(fit <- cmrss(y ~ z, data = d, nperm = 200, tol = 0.1))
  expect_identical(fit$set, "all")
  expect_length(sent, 1)
  expect_identical(fit$s, CMRSS:::default_degrees(30))
})

test_that("with matched pairs cmrss() gives no warning about tied_share, because the set is zeta = 2 whatever the share", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # Decision G (2026-12-14). Ten pairs. In the first four pairs both units
  # have the same outcome, so the share at the pair's lowest outcome is 1
  # there. With matched pairs every value of zeta gives the sign test and
  # cmrss() uses zeta = 2 alone (decision D), so no value of tied_share
  # would change the values of zeta, and a warning would ask the user to
  # set an argument that changes nothing.
  site <- factor(rep(seq_len(10), each = 2))
  d <- data.frame(site = site, z = rep(c(1, 0), 10),
                  y = c(rep(c(1, 2, 3, 4), each = 2), 5 + seq_len(12)))
  shares <- vapply(split(d$y, d$site), CMRSS:::tied_share_at_lowest, numeric(1))
  expect_identical(unname(shares), rep(c(1, 0), c(4, 6)))
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_length(sent, 0)
})

test_that("shares without names go to the blocks in the order of the sorted block labels, shares with names go to the blocks they name, and one share goes to every block", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # The rows of stratum c come first in the data, then b, then a. If
  # cmrss() gave the shares to the blocks in the order in which the blocks
  # appear in the data, 0.8 would go to stratum c. The strata have 5, 12,
  # and 13 units, so the sets would differ from the expected ones.
  d <- default_sre()
  d <- d[order(d$site, decreasing = TRUE), ]
  expect_identical(as.character(d$site[1]), "c")
  expected <- CMRSS:::default_degrees_strata(c(5, 12, 13), tied_share = c(0.8, 0, 0))
  fit <- cmrss(y ~ z | site, data = d, set = "treat", tied_share = c(0.8, 0, 0),
               nperm = 100, tol = 0.1, opt.method = "ILP_highs")
  expect_identical(fit$s, expected)
  # The set of stratum a, the first sorted label, starts at 2.74 and ends
  # at the size of stratum a.
  expect_identical(fit$s[[1]][c(1, length(fit$s[[1]]))], c(2.74, 5))
  # The same shares with names, in another order.
  fit <- cmrss(y ~ z | site, data = d, set = "treat",
               tied_share = c(c = 0, a = 0.8, b = 0),
               nperm = 100, tol = 0.1, opt.method = "ILP_highs")
  expect_identical(fit$s, expected)
  # One number is the share in every block.
  fit <- cmrss(y ~ z | site, data = d, set = "treat", tied_share = 0.6,
               nperm = 100, tol = 0.1, opt.method = "ILP_highs")
  expect_identical(fit$s, CMRSS:::default_degrees_strata(c(5, 12, 13),
                                                         tied_share = c(0.6, 0.6, 0.6)))
})

test_that("cmrss() stops when tied_share is not a number from 0 to 1, has the wrong length, or has names that are not the block labels", {
  # Each call must stop with a message that contains "tied_share must".
  # Before cmrss() had the argument, R stopped each of these calls with
  # "unused argument (tied_share = ...)". That message does not contain
  # "tied_share must", so this test fails until cmrss() checks the argument
  # itself. The rest of each message is not fixed here.
  d <- default_cre()
  stops <- function(tied_share, formula = y ~ z, data = d) {
    expect_error(cmrss(formula, data = data, set = "treat", tied_share = tied_share,
                       nperm = 50, tol = 0.5),
                 "tied_share must", fixed = TRUE)
  }
  # A share is a number from 0 to 1.
  stops(1.5)
  stops(-0.1)
  stops(NA_real_)
  stops("0.6")
  # A completely randomized experiment has one share.
  stops(c(0.6, 0.6))
  # Three strata take one share or three.
  ds <- default_sre()
  stops(c(0.8, 0), formula = y ~ z | site, data = ds)
  stops(c(0.8, 0, 0, 0), formula = y ~ z | site, data = ds)
  stops(c(0.8, 0, 1.5), formula = y ~ z | site, data = ds)
  # The strata are a, b, and c. There is no stratum d, and naming b twice
  # leaves stratum c without a share.
  stops(c(a = 0.8, b = 0, d = 0), formula = y ~ z | site, data = ds)
  stops(c(a = 0.8, b = 0, b = 0), formula = y ~ z | site, data = ds)
})

test_that("values of zeta that the user gives are used as given", {
  d <- default_cre()
  fit <- cmrss(y ~ z, data = d, set = "treat", s = c(2, 6), nperm = 200, tol = 0.1)
  expect_identical(fit$s, c(2, 6))
})

test_that("scores = 'stephenson' keeps the default of 2026-10-05", {
  # A Stephenson parameter has to be a whole number, and the deck's rule is
  # about zeta in polynomial scores. For 30 units with 15 treated the old
  # default is 2, 5, 15 (see test-cmrss.R).
  d <- default_cre()
  fit <- cmrss(y ~ z, data = d, set = "treat", scores = "stephenson",
               nperm = 200, tol = 0.1)
  expect_identical(fit$s, c(2, 5, 15))
})

test_that("the default values of zeta depend on the number of units and not on alpha or on the number treated", {
  # The default of 2026-10-05 used alpha and the number of treated units.
  # The deck's rule uses neither. For these 30 units with 15 treated the
  # default of 2026-10-05 was 2, 5, 15 at alpha = 0.05 and 2, 4, 10 at
  # alpha = 0.01. It was 2, 5, 15 at alpha = 0.10 as well, so comparing
  # 0.05 with 0.10 would not show us which default cmrss() used.
  d <- default_cre()
  fit_05 <- cmrss(y ~ z, data = d, set = "treat", alpha = 0.05, nperm = 200, tol = 0.1)
  fit_01 <- cmrss(y ~ z, data = d, set = "treat", alpha = 0.01, nperm = 200, tol = 0.1)
  expect_identical(fit_05$s, fit_01$s)
  # 10 treated of 30 in place of 15.
  d$z <- as.numeric(seq_len(30) <= 10)
  fit_10_treated <- cmrss(y ~ z, data = d, set = "treat", nperm = 200, tol = 0.1)
  expect_identical(fit_10_treated$s, fit_05$s)
})

test_that("default_degrees_strata() starts higher the set of a stratum whose given share is 0.8", {
  # The notes for slide 19: the rule about the lowest outcome applies to
  # each stratum separately. Here the share for the first stratum is 0.8
  # and the share for the second is 0.
  sets <- CMRSS:::default_degrees_strata(c(10, 50), tied_share = c(0.8, 0))
  expect_equal(round(sets[[1]][1], 2), 2.74)
  expect_identical(sets[[2]][1], 1.01)
  expect_identical(length(sets[[1]]), length(sets[[2]]))
  expect_identical(c(sets[[1]][length(sets[[1]])], sets[[2]][length(sets[[2]])]), c(10, 50))
})

test_that("every stratum gets as many values of zeta as the stratum that needs the most, which is not always the largest stratum", {
  # 80 percent of the stratum of 100 units share its lowest outcome, so its
  # set starts at 2.74 and needs 6 values of zeta to reach 100. The stratum
  # of 50 units has no ties, so its set starts at 1.01 and needs 7 values of
  # zeta to reach 50. Both strata get 7. With 6 values of zeta the stratum
  # of 50 would have the ratio (99 / 1.02)^(1 / 5) = 2.50, above the largest
  # allowed. With no ties the stratum of 100 would need 8.
  sets <- CMRSS:::default_degrees_strata(c(50, 100), tied_share = c(0, 0.8))
  expect_identical(lengths(sets), c(7L, 7L))
  # Decision of 2026-12-14: the limit of 2.24 applies before rounding.
  highest_ratio <- max(vapply(sets, function(degrees) { ratio_before_rounding(degrees) }, numeric(1)))
  expect_lte(highest_ratio, largest_ratio + 1e-9)
})

test_that("a stratum whose set is its highest value of zeta alone repeats it as many times as the other strata have values of zeta", {
  # This is the team lead's reading, on 2026-12-14, of Jake's decisions, for
  # Jake to confirm. Slide 19 gives every stratum the same number of values
  # of zeta, the largest that any stratum needs. In a stratum of 10 units
  # where every outcome is the same, b = 1, so slide 7's lowest value of
  # zeta is infinite and the set is the stratum's highest value of zeta, 10,
  # alone (decision B, 2026-12-14). The stratum of 50 units with no ties
  # needs 7 values of zeta: from 1.01 to 50 the ratio of 2 * zeta - 1 is
  # 99 / 1.02 = 97.06, and log(97.06) / log(2.2406) = 5.67 ratios round up
  # to 6, so 7 values of zeta. So the stratum of 10 gets 10 seven times.
  sets <- CMRSS:::default_degrees_strata(c(10, 50), tied_share = c(1, 0))
  expect_identical(sets[[1]], rep(10, 7))
  expect_length(sets[[2]], 7)
})

test_that("with every assignment listed, no two outcomes the same, and no effects, the default combined test rejects at level t at most a share t of the time", {
  # The promise of the test, for the set of values of zeta that a user gets
  # without choosing. Eight units with four treated have 70 assignments. No
  # unit has an effect, so the outcomes are the same whichever assignment
  # happened. Each assignment in turn is the observed one and gets a
  # combined p-value. For every p-value t that occurs, the share of the 70
  # assignments whose p-value is at most t must be at most t.
  degrees <- CMRSS:::default_degrees(8)
  Z.all <- assign_CRE(8, 4, Inf)
  y <- c(0.3, 1.9, -0.4, 2.2, 0.8, -1.1, 1.4, 0.1)
  p <- vapply(seq_len(ncol(Z.all)), function(j) {
    comb_p_val_cre(Z.all[, j], y, k = 8, c = 0, methods.list = polynomial_list(degrees),
                   Z.perm = Z.all, nperm = ncol(Z.all))
  }, numeric(1))
  share_at_most <- vapply(p, function(t) { sum(p <= t) / length(p) }, numeric(1))
  expect_true(all(share_at_most <= p + 1e-12))
})

# The p-value of the default combined test at every assignment of a
# completely randomized experiment, for the hypothesis H_{n,0} that no
# unit has an effect above 0. Unit i has the outcome y0[i] as a control
# unit and y0[i] + tau[i] as a treated unit. Each assignment in turn is the
# observed one. cmrss() chooses the values of zeta from the observed data,
# as it does for a user who gives neither s nor tied_share.
#
# cmrss(quantile = 1, c = 0, set = "treat") tests H_{n,0}: with m treated
# units it calls comb_p_val_cre() with k = n - m + m = n. But cmrss() draws
# its assignments and has no argument that takes a list of them. So this
# function takes the values of zeta from the fit's $s and calls
# comb_p_val_cre() with k = n, c = 0, and every assignment in Z.perm. The
# confidence limits that cmrss() also computes are not used, so nperm is
# small and tol is large.
default_p_at_every_assignment <- function(y0, tau, m) {
  n <- length(y0)
  Z.all <- assign_CRE(n, m, Inf)
  sets <- vector("list", ncol(Z.all))
  p <- numeric(ncol(Z.all))
  for (j in seq_len(ncol(Z.all))) {
    d <- data.frame(z = Z.all[, j])
    d$y <- y0 + d$z * tau
    # The outcomes are tied, so cmrss() warns, and at some assignments it
    # gives the warning about tied_share.
    fit <- suppressMessages(suppressWarnings(
      cmrss(y ~ z, data = d, set = "treat", nperm = 20, tol = 1)
    ))
    sets[[j]] <- fit$s
    p[j] <- suppressWarnings(
      comb_p_val_cre(d$z, d$y, k = n, c = 0, methods.list = polynomial_list(fit$s),
                     Z.perm = Z.all, nperm = ncol(Z.all))
    )
  }
  list(p = p, sets = sets)
}

# The number of assignments whose p-value is at most t. A p-value is a
# count divided by the number of assignments, and R stores most such
# fractions rounded to about 16 digits, so two p-values that are equal on
# paper can differ in the last digit. 1e-12 is far below the smallest
# difference between two different p-values, 1 / 924 here.
number_at_most <- function(p, t) {
  sum(p <= t + 1e-12)
}

test_that("with 10 units, two effects below 0 that make and break ties at the lowest outcome, and every assignment listed, the default test of H_{10,0} has P(p <= t) <= t", {
  # Decision F (2026-12-14) and the example that led to it. Ten units, five
  # treated, 252 assignments. Unit 1 has the effect -6 and unit 10 has the
  # effect -1. No other unit has an effect, so H_{10,0}, that no effect is
  # above 0, is true. When unit 1 is treated its outcome -6 is alone at the
  # lowest value (126 assignments). Otherwise the lowest outcome is 0, and
  # 6 units have it when unit 10 is a control unit (56 assignments) and 7
  # when unit 10 is treated (70 assignments). So the share at the lowest
  # outcome is 0, 0.6, or 0.7, depending on the assignment.
  #
  # When cmrss() computed b from the observed outcomes, the lowest value of
  # zeta was 1.01, 1.48, or 1.9 over those assignments, and 38 of the 252
  # assignments had p <= 37/252: P(p <= 37/252) = 38/252
  # (Memos/cmrss_memos/test_review_2026-12-14_check/size_case.R).
  y0 <- c(0, 0, 0, 6, 0, 0, 5, 2, 0, 1)
  tau <- c(-6, 0, 0, 0, 0, 0, 0, 0, 0, -1)
  out <- default_p_at_every_assignment(y0, tau, m = 5)
  expect_length(out$p, 252)
  # The proof that P(p <= alpha) <= alpha under H_{k,c} uses one set of
  # values of zeta at every assignment.
  same_set <- vapply(out$sets, function(set) { identical(set, out$sets[[1]]) }, logical(1))
  expect_true(all(same_set))
  expect_identical(out$sets[[1]], CMRSS:::default_degrees(10))
  # For every p-value t that occurs, the share of the 252 assignments whose
  # p-value is at most t is at most t.
  share_at_most <- vapply(out$p, function(t) { number_at_most(out$p, t) / 252 }, numeric(1))
  expect_true(all(share_at_most <= out$p + 1e-12))
  # The level at which the test with b from the observed outcomes failed.
  expect_lte(number_at_most(out$p, 37 / 252), 37)
})

test_that("with 12 units, one unit that falls to the lowest outcome when treated, and every assignment listed, the default test of H_{12,0} has P(p <= t) <= t", {
  # About 30 seconds: 924 calls to cmrss().
  skip_on_cran()
  # Decision F (2026-12-14). Twelve units, six treated, 924 assignments.
  # Ten units have the outcome 0 whatever the assignment. Unit 12 has the
  # outcome 1 as a control unit and the effect -1, so it joins the ten at 0
  # when treated. No other unit has an effect, and H_{12,0} is true. The
  # lowest outcome is 0 at every assignment, and 10 or 11 of the 12 units
  # have it.
  #
  # When cmrss() computed b from the observed outcomes, 95 of the 924
  # assignments had p <= 90/924: P(p <= 90/924) = 95/924
  # (Memos/cmrss_memos/zeta_proof_search_2026-12-14_check/floor_case.R).
  y0 <- c(0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 1)
  tau <- c(rep(0, 11), -1)
  out <- default_p_at_every_assignment(y0, tau, m = 6)
  expect_length(out$p, 924)
  same_set <- vapply(out$sets, function(set) { identical(set, out$sets[[1]]) }, logical(1))
  expect_true(all(same_set))
  expect_identical(out$sets[[1]], CMRSS:::default_degrees(12))
  share_at_most <- vapply(out$p, function(t) { number_at_most(out$p, t) / 924 }, numeric(1))
  expect_true(all(share_at_most <= out$p + 1e-12))
  expect_lte(number_at_most(out$p, 90 / 924), 90)
})

# A stratified experiment whose first stratum is a pair, for decisions C
# and D. Each stratum has half its units treated, rounded up.
pair_sre <- function(sizes) {
  set.seed(104)
  site <- factor(rep(letters[seq_along(sizes)], sizes))
  z <- unlist(lapply(sizes, function(nb) {
    sample(rep(c(1, 0), c(ceiling(nb / 2), floor(nb / 2))))
  }))
  data.frame(site = site, z = z, y = rnorm(sum(sizes)) + 2 * z)
}

test_that("one unit alone at the lowest outcome is not a tie: tied_share_at_lowest() returns 0 and cmrss() gives no warning", {
  # Decision C (2026-12-14). The share counts the units at the lowest
  # outcome only when at least two units have it.
  expect_identical(CMRSS:::tied_share_at_lowest(c(3, 1, 2, 4)), 0)
  expect_identical(CMRSS:::tied_share_at_lowest(c(1, 2)), 0)
  expect_identical(CMRSS:::tied_share_at_lowest(c(1, 1)), 1)
  expect_identical(CMRSS:::tied_share_at_lowest(c(0, 0, 1, 2, 3)), 2 / 5)
  # Ties above the lowest outcome do not count.
  expect_identical(CMRSS:::tied_share_at_lowest(c(0, 1, 1, 1, 1)), 0)

  skip_if_not(solver_available("highs"), "HiGHS not available")
  # In a pair with different outcomes one unit has the lowest outcome.
  # Counting that one unit would give a share of 1 / 2, which is above
  # 0.38, and cmrss() would give its warning. The strata of 12 and 13 units
  # have no ties.
  sizes <- c(2, 12, 13)
  d <- pair_sre(sizes)
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_length(sent, 0)
  expect_identical(fit$s, CMRSS:::default_degrees_strata(sizes, tied_share = c(0, 0, 0)))
  expect_identical(fit$s[[1]][1], 1.01)
  # In a pair with equal outcomes both units have the lowest outcome, a
  # share of 2 / 2 = 1. cmrss() gives its warning and keeps the sets for
  # b = 0 (decision F, 2026-12-14).
  d$y[1:2] <- min(d$y) - 1
  sent <- tied_share_warnings(fit <- cmrss(y ~ z | site, data = d, set = "treat",
                                           nperm = 100, tol = 0.1,
                                           opt.method = "ILP_highs"))
  expect_length(sent, 1)
  expect_identical(fit$s, CMRSS:::default_degrees_strata(sizes, tied_share = c(0, 0, 0)))
  # When the user gives b = 1 for the pair, the pair's set is its highest
  # value of zeta, 2, alone (decision B). The team lead's reading of Jake's
  # decisions, for Jake to confirm: the pair repeats 2 as many times as the
  # other strata have values of zeta. The stratum of 13 needs 5 (the test
  # of pairs mixed with larger strata).
  fit <- suppressWarnings(cmrss(y ~ z | site, data = d, set = "treat",
                                tied_share = c(1, 0, 0), nperm = 100,
                                tol = 0.1, opt.method = "ILP_highs"))
  expect_identical(fit$s, CMRSS:::default_degrees_strata(sizes, tied_share = c(1, 0, 0)))
  expect_identical(fit$s[[1]], rep(2, 5))
})

test_that("with matched pairs cmrss() uses zeta = 2 alone and print() says why", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # Decision D (2026-12-14). In a pair with one treated unit, the treated
  # unit has rank 1 or 2 within the pair. Every pair has the same scores, so
  # with any increasing score the statistic is the number of pairs in which
  # the treated unit has the higher outcome, times one positive number, plus
  # another number. That is the sign test, whatever the value of zeta. So
  # cmrss() uses one value, zeta = 2, in every pair, whether it keeps one
  # set or one set per pair.
  d <- pair_sre(rep(2, 8))
  set.seed(5)
  fit <- cmrss(y ~ z | site, data = d, set = "treat", nperm = 200, tol = 0.1,
               opt.method = "ILP_highs")
  expect_identical(unique(unlist(fit$s)), 2)
  expect_true(all(lengths(fit$s) == 1))
  set.seed(5)
  by_hand <- com_block_conf_quant_larger(d$z, d$y, d$site, set = "treat",
                                         methods.list.all = list(polynomial_list(rep(2, 8))),
                                         opt.method = "ILP_highs", null.max = 200,
                                         tol = 0.1, alpha = 0.05)
  expect_equal(fit$bounds$lower, by_hand)
  out <- paste(capture.output(print(fit)), collapse = " ")
  expect_match(out, "every value of zeta gives the sign test", fixed = TRUE)
})

test_that("pairs mixed with larger strata keep the full set of values of zeta", {
  skip_if_not(solver_available("highs"), "HiGHS not available")
  # Decision D (2026-12-14). Two pairs beside strata of 12 and 13 units. The
  # stratum of 13 needs 5 values of zeta: from 1.01 to 13 the ratio of
  # 2 * zeta - 1 is 25 / 1.02 = 24.5, and log(24.5) / log(2.2406) = 3.97
  # ratios round up to 4, so 5 values of zeta. Every stratum gets 5, the
  # pairs included.
  sizes <- c(2, 2, 12, 13)
  d <- pair_sre(sizes)
  fit <- cmrss(y ~ z | site, data = d, set = "treat", nperm = 100, tol = 0.1,
               opt.method = "ILP_highs")
  expect_identical(fit$s, CMRSS:::default_degrees_strata(sizes, tied_share = rep(0, 4)))
  expect_identical(lengths(fit$s), rep(5L, 4))
})

test_that("print() reports the values of zeta so that a person can read them", {
  # Decision E (2026-12-14): print() says "values of zeta". Without
  # strata it gives how many, and the lowest and the highest. For 30 units
  # the set runs from 1.01 to 15, and 2 * 15 - 1 = 29 over 1.02 is 28.4,
  # which needs log(28.4) / log(2.2406) = 4.15 ratios, rounded up to 5, so
  # 6 values.
  d <- default_cre()
  fit <- cmrss(y ~ z, data = d, set = "treat", nperm = 200, tol = 0.1)
  out <- paste(capture.output(print(fit)), collapse = " ")
  expect_match(out, "6 values of zeta from 1.01 to 15", fixed = TRUE)

  # With strata each stratum has its own set. When every set runs from 1.01
  # to the block's size, print() keeps one line. The strata have 5, 12, and
  # 13 units, and the stratum of 13 needs 5 values (see the test of pairs
  # mixed with larger strata).
  skip_if_not(solver_available("highs"), "HiGHS not available")
  ds <- default_sre()
  fit <- cmrss(y ~ z | site, data = ds, set = "treat", nperm = 100, tol = 0.1,
               opt.method = "ILP_highs")
  out <- paste(capture.output(print(fit)), collapse = " ")
  expect_match(out, "5 values of zeta in each block, from 1.01 to the size of the block",
               fixed = TRUE)

  # A block whose set starts higher gets a line of its own, with its range.
  # Four of the five units of block a share its lowest outcome, and the
  # user gives b = 0.8 for block a (decision F, 2026-12-14), so its set
  # runs from 2.74 to 5 (the test of the share for each stratum above).
  # The wording of the reason is not fixed here. This is
  # the team lead's reading, on 2026-12-14, of Jake's decision of
  # 2026-12-14 about print(), for Jake to confirm: print() keeps the
  # one-line summary, ends it with ", except:", and then gives one line for
  # each block that differs.
  ds$y[ds$site == "a"] <- c(10, 10, 10, 10, 11)
  fit <- suppressWarnings(cmrss(y ~ z | site, data = ds, set = "treat",
                                tied_share = c(0.8, 0, 0), nperm = 100,
                                tol = 0.1, opt.method = "ILP_highs"))
  lines <- capture.output(print(fit))
  expect_match(paste(lines, collapse = " "), "except", fixed = TRUE)
  block_a <- grep("2.74", lines, fixed = TRUE, value = TRUE)
  expect_length(block_a, 1)
  expect_match(block_a, "from 2.74 to 5", fixed = TRUE)
  expect_match(block_a, "\\ba\\b")
})
