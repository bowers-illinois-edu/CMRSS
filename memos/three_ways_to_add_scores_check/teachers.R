# Do the three ways of adding polynomial scores ever disagree in an
# experiment the size of the paper's teacher data, 233 units with 164
# treated? The memo memos/three_ways_to_add_scores.qmd reports the answer.
#
# Run from the root of the repository:
#   Rscript memos/three_ways_to_add_scores_check/teachers.R
#
# We draw 100,000 assignments. At each degree we sort their statistics as R
# adds them and look at each statistic and the next larger one. If every
# such pair differs by more than the small tolerance, and the whole numbers
# and the stored fractions both put every pair in the same order, then the
# three ways return the same number whichever assignment is the observed
# one.

library(gmp)

n <- 233
m <- 164
eps <- .Machine$double.eps

# The deck's rule for 233 units: eight degrees from 1.01 to 233 / 2, with
# the same ratio of 2 * degree - 1 between consecutive degrees.
ratio <- ((2 * (n / 2) - 1) / (2 * 1.01 - 1))^(1 / 7)
degrees <- (1 + (2 * 1.01 - 1) * ratio^(0:7)) / 2

set.seed(1)
draws <- 100000
# Row i holds the rank of the i-th treated unit of each assignment.
treated <- replicate(draws, sample(n, m))

# Adds, without rounding, the gmp numbers x[rank] over the treated ranks
# of each assignment.
exact_sums <- function(x) {
  Reduce(`+`, lapply(seq_len(m), function(i) { x[treated[i, ]] }))
}

one_degree <- function(degree) {
  s <- (1:n / (n + 1))^(degree - 1)
  stat <- colSums(matrix(s[treated], nrow = m))
  ascending <- order(stat)
  smaller <- ascending[-draws]
  larger <- ascending[-1]
  whole <- round(s / eps)
  whole_stat <- exact_sums(as.bigz(whole))
  stored_stat <- exact_sums(as.bigq(s))
  c(degree = degree,
    scores_rounded_to_0 = sum(whole == 0),
    within_1e9 = sum(stat[larger] - stat[smaller] <= 1e-9 * stat[larger]),
    within_small_tolerance =
      sum(stat[larger] - stat[smaller] <= (degree + m) * eps * stat[larger]),
    whole_not_in_that_order = sum(!(whole_stat[larger] > whole_stat[smaller])),
    stored_not_in_that_order = sum(!(stored_stat[larger] > stored_stat[smaller])))
}

options(width = 120)
print(t(sapply(degrees, one_degree)), digits = 6)
