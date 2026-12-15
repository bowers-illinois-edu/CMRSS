# What each way of adding polynomial scores returns when each of the 1770
# assignments of two treated units among 60 is taken in turn as the observed
# one. The memo memos/three_ways_to_add_scores.qmd reports the totals.
#
# Run from the root of the repository:
#   Rscript memos/three_ways_to_add_scores_check/every_assignment.R
#   python3 memos/three_ways_to_add_scores_check/test_numbers.py
# The first command writes every_assignment.csv beside this file. The second
# finds the number that the test gives with 120-digit arithmetic, which this
# file cannot do, and prints the comparison.

library(gmp)
source("memos/three_ways_to_add_scores_check/whole_roots.R")

n <- 60
m <- 2
eps <- .Machine$double.eps
pairs <- combn(n, 2)
low <- pairs[1, ]
high <- pairs[2, ]

# The seven degrees of the memo of 2026-12-13 on degrees that are not whole
# numbers, and 1.5, at which some statistics are equal by hand.
degrees <- c(1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, 1.5)

# For each statistic, the number of statistics at least as large, with
# equal statistics counted as equal and no tolerance.
number_at_least <- function(x) { length(x) - rank(x, ties.method = "min") + 1 }

# The small tolerance is (degree + m) * eps times the statistic. R computes
# a score in two steps, the division rank / (n + 1) and the power, and the
# power multiplies the rounding of the division by degree - 1. So a stored
# score is within (degree + 1) / 2 * eps of its size of the score by hand,
# the m - 1 additions add (m - 1) / 2 * eps, and two statistics that are
# equal by hand end at most (degree + m) * eps times their size apart.
one_degree <- function(degree) {
  s <- (1:n / (n + 1))^(degree - 1)
  stat <- s[low] + s[high]
  whole <- round(s / eps)
  stored <- as.bigq(s)
  stored_stat <- stored[low] + stored[high]
  # The last column compares two assignments only on the ranks that one of
  # them treats and the other does not. The memo mentions this as a way
  # that nobody has worked out for CMRSS.
  unshared <- sapply(seq_along(low), function(i) {
    # as.numeric() around each test, because R reads a * !b + c as
    # a * !(b + c).
    observed_only <- s[low[i]] * as.numeric(low[i] != low & low[i] != high) +
      s[high[i]] * as.numeric(high[i] != low & high[i] != high)
    other_only <- s[low] * as.numeric(low != low[i] & low != high[i]) +
      s[high] * as.numeric(high != low[i] & high != high[i])
    sum(other_only >= observed_only * (1 - (degree + m) * eps))
  })
  # The degree as a fraction of thousandths, in lowest terms.
  power <- as.bigq(round((degree - 1) * 1000), 1000)
  rooted <- whole_scores(n, m, as.integer(numerator(power)),
                         as.integer(denominator(power)))
  rooted_stat <- rooted[low] + rooted[high]
  data.frame(
    degree = degree, low = low, high = high,
    whole_roots = sapply(seq_along(low), function(i) {
      sum(rooted_stat >= rooted_stat[i])
    }),
    tolerance_1e9 = sapply(stat, function(observed) {
      sum(stat >= observed - 1e-9 * max(1, observed))
    }),
    whole_numbers = number_at_least(whole[low] + whole[high]),
    stored_fractions = sapply(seq_along(low), function(i) {
      sum(stored_stat >= stored_stat[i])
    }),
    small_tolerance = sapply(stat, function(observed) {
      sum(stat >= observed * (1 - (degree + m) * eps))
    }),
    unshared_ranks = unshared
  )
}

out <- do.call(rbind, lapply(degrees, one_degree))
write.csv(out, "memos/three_ways_to_add_scores_check/every_assignment.csv",
          row.names = FALSE)
