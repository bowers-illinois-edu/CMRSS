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
#      in helper-default-degrees.R).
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
#      assignment in test-cmrss-default-degrees-every-assignment.R have
#      examples in which P(p <= t) was above t with b from the observed
#      outcomes.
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
# Every test of the default values of zeta uses set = "treat", except the
# test of one warning with set = "all". tied_share sets the values of zeta for treated units. Since
# 2026-12-17 the share at the highest outcome, tied_share_highest, sets
# them for control units: see test-cmrss-tied-share-highest.R.
#
# The tests are in four files. This file tests the rule itself, mostly
# through default_degrees() and default_degrees_strata().
# test-cmrss-default-degrees-tied-share.R tests the argument tied_share and
# the warning. test-cmrss-default-degrees-in-cmrss.R tests what cmrss() and
# print() do with the values of zeta, with matched pairs among them.
# test-cmrss-default-degrees-every-assignment.R tests the default combined
# test at every assignment of small experiments. The functions that more
# than one of these files calls are in helper-default-degrees.R.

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
  # This is what the largest ratio is for (lowest_correlation()
  # in helper-default-degrees.R). The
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
