# Tests of what cmrss() does with its default values of zeta: in completely
# randomized and stratified experiments, when the user gives the values or
# chooses Stephenson scores, with matched pairs (decisions C and D), and in
# what print() reports (decision E).
# The rule for the default values of zeta and the decisions A to G that
# the comments cite are stated at the top of test-cmrss-default-degrees.R.
# The functions that more than one file calls are in helper-default-degrees.R.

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
  # runs from 2.74 to 5 (the test of the share for each stratum in
  # test-cmrss-default-degrees-tied-share.R).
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
