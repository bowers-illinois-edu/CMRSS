# Two C++ functions for Stephenson scores in completely randomized
# experiments.
#
# whole_sums_at_ranks(ranks, scores) adds the scores at the ranks of the
# treated units, once for each set of scores, and returns a list of whole
# numbers in RIQITE's form. whole_share_at_least(stat.null, stat.min) returns
# the share of the null statistics that are at least as large as the observed
# statistic. That share is the p-value of one rank statistic.
#
# RIQITE stores a whole number as digits in base 2^32, one digit to a column
# and the lowest digit first. A mistake in carrying from one column to the
# next, or in comparing the columns, changes which statistics count as at
# least as large as the observed one, so it gives a wrong p-value. The tests
# therefore use large numbers that differ by a small amount or in one digit.
#
# The expected values come from the gmp package, which adds and compares
# whole numbers of any size without rounding, or from listing every
# assignment. The R version of the second function stays in the package as
# whole_share_at_least_r(), so that the two can be compared.

stephenson_list <- function(s) {
  lapply(s, function(value) {
    list(name = "Stephenson", s = value, scale = FALSE)
  })
}

# TRUE when a number in RIQITE's form equals a gmp number or an R number.
same_whole <- function(x, value) {
  RIQITE::whole_compare(x, RIQITE::as_whole(value)) == 0
}

test_that("sums of scores carry into a new digit, separately for each set of scores", {
  # The scores at ranks 1 and 3 are added. The first sum is 2^96, so it
  # carries through three columns into a fourth. The second sum is 0, so a
  # carry left over from the first would show. The last two sums differ by 1.
  skip_if_not_installed("gmp")
  high <- gmp::as.bigz(2)^96
  scores <- lapply(list(c(high - 1, high - 3, gmp::as.bigz(1)),
                        c(0, 9, 0),
                        high + gmp::as.bigz(c(0, -1, 0)),
                        high + gmp::as.bigz(c(0, -1, 1))), RIQITE::as_whole)
  expected <- list(high, 0, high * 2, high * 2 + 1)
  sums <- CMRSS:::whole_sums_at_ranks(c(3L, 1L), scores)
  expect_length(sums, 4)
  for (j in seq_along(expected)) {
    expect_true(same_whole(sums[[j]], expected[[j]]), label = paste("sum", j))
  }

  # Two scores carry at most 1. Five scores can carry 4, so code that always
  # wrote 1 in the new column would fail here.
  largest <- gmp::as.bigz(2)^c(32, 64) - 1
  sums <- CMRSS:::whole_sums_at_ranks(1:5, list(RIQITE::as_whole(rep(largest[1], 6)),
                                                RIQITE::as_whole(rep(largest[2], 6))))
  expect_true(same_whole(sums[[1]], 5 * largest[1]))
  expect_true(same_whole(sums[[2]], 5 * largest[2]))
})

test_that("ranks that cannot belong to the treated units stop with an error", {
  # A repeated rank would count one treated unit twice. A rank outside 1 to
  # n would make the C++ code read memory that does not hold a score.
  scores <- list(RIQITE::as_whole(c(1, 2, 3)), RIQITE::as_whole(c(0, 1, 4)))
  expect_length(CMRSS:::whole_sums_at_ranks(c(1, 2), scores), 2)
  for (bad in list(c(1, 1), 0, -1, 4, NA_integer_, 1.5)) {
    expect_error(CMRSS:::whole_sums_at_ranks(bad, scores), "rank")
  }
  # Every set of scores must have one score for each unit.
  scores[[2]] <- RIQITE::as_whole(c(0, 1))
  expect_error(CMRSS:::whole_sums_at_ranks(c(1, 2), scores), "scores")
})

test_that("every null statistic equal to the observed one counts in the p-value", {
  # The observed values fall below, at, between and above the null
  # statistics.
  compare <- function(null.values, observed.values) {
    null <- CMRSS:::whole_null(RIQITE::as_whole(null.values), NULL)
    for (observed in observed.values) {
      expected <- sum(null.values >= observed) / length(null.values)
      value <- RIQITE::as_whole(observed)
      expect_identical(CMRSS:::whole_share_at_least(null, value), expected)
      expect_identical(CMRSS:::whole_share_at_least_r(null, value), expected)
    }
  }
  compare(c(5, 2, 8, 5, 2, 8, 5), 0:9)
  compare(4, 3:5)
  compare(rep(4, 14), 3:5)
  compare(c(2, rep(1, 998), 0), 0:3)
  # A digit above 2^31 is negative in code that reads it as a signed number.
  compare(c(0, 2^32 - 1), 1)
})

test_that("large statistics that differ by a small amount are not treated as equal", {
  skip_if_not_installed("gmp")
  share <- function(null.values, observed) {
    null <- CMRSS:::whole_null(RIQITE::as_whole(null.values), NULL)
    value <- RIQITE::as_whole(observed)
    from_cpp <- CMRSS:::whole_share_at_least(null, value)
    expect_identical(from_cpp, CMRSS:::whole_share_at_least_r(null, value))
    from_cpp
  }
  # These null statistics differ by at most 5. R rounds whole numbers near
  # 2^96 to multiples of at least 2^43, so as ordinary numbers all six would
  # be equal.
  base <- gmp::as.bigz(2)^32
  high <- base^3
  lowest <- high + gmp::as.bigz(c(-2, -1, 0, 0, 1, 3))
  for (offset in -3:4) {
    expect_identical(share(lowest, high + offset), sum(lowest >= high + offset) / 6)
  }
  # Only the second or the third digit differs here.
  for (j in 1:2) {
    middle <- high + base^j * gmp::as.bigz(c(0, 1, 1, 2))
    expect_identical(share(middle, high + base^j), 3 / 4)
  }
  # The observed statistic can have more digits than every null statistic,
  # or fewer.
  expect_identical(share(c(0, 5, 5), high), 0)
  expect_identical(share(lowest, 5), 1)
  # 2^32 has a lowest digit of 0 and is still larger than 5.
  expect_identical(share(c(1, 4, 2^32), 5), 1 / 3)
})

test_that("four Stephenson scores give the p-values of all 4950 assignments", {
  # Two of 100 units are treated, at ranks 31 and 100. With s = 30 the
  # statistics for ranks 31 and 100 and for ranks 1 and 100 are the same
  # number once R rounds them, and 71/4950 is the p-value without rounding
  # (test-whole-number-cre.R). The values of s are out of order so that code
  # that sorted them, or that expected the longest scores last, would fail.
  skip_if_not_installed("gmp")
  s.values <- c(30, 2, 10, 6)
  scores <- lapply(stephenson_list(s.values), function(method) {
    CMRSS:::whole_rank_score(100, method)
  })
  observed <- CMRSS:::whole_sums_at_ranks(c(31, 100), scores)
  pairs <- combn(100, 2)
  for (j in seq_along(s.values)) {
    points <- gmp::chooseZ(0:99, s.values[j] - 1)
    totals <- points[pairs[1, ]] + points[pairs[2, ]]
    expected <- sum(totals >= points[31] + points[100]) / ncol(pairs)
    expect_true(same_whole(observed[[j]], points[31] + points[100]))
    null <- CMRSS:::whole_null(RIQITE::as_whole(totals), scores[[j]])
    expect_identical(CMRSS:::whole_share_at_least(null, observed[[j]]), expected)
    if (s.values[j] == 30) {
      expect_identical(expected, 71 / 4950)
    }
  }
})
