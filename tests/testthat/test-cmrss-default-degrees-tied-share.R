# Tests of the argument tied_share of cmrss(): the share b of the units at
# the lowest outcome, which sets the lowest default value of zeta for
# treated units, and of the warning that cmrss() gives when the user gives
# neither tied_share nor s and many outcomes tie at the lowest value.
# The rule for the default values of zeta and the decisions A to G that
# the comments cite are stated at the top of test-cmrss-default-degrees.R.
# The functions that more than one file calls are in helper-default-degrees.R.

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
