# How far is the score that R stores from the score by hand? The memo
# memos/three_ways_to_add_scores.qmd bounds that distance by
# (degree + 1) / 2 times eps times the size of the score, and this script
# measures it at three degrees.
#
# Run from the root of the repository:
#   Rscript memos/three_ways_to_add_scores_check/score_rounding.R
#
# At degree 29.5 the score by hand is (r / 61)^28.5, which is not a
# fraction, but its square (r / 61)^57 is one, and gmp holds it without
# rounding. Write the stored score as the score by hand times 1 + d. Then
# the stored score squared is the score by hand squared times
# 1 + 2 * d + d^2, and d^2 is too small to matter. So we divide the two
# squares, subtract 1, and divide by 2 to get d. We print d as a multiple
# of eps. The same works at any degree for which twice the power is a
# whole number.

library(gmp)

n <- 60
eps <- .Machine$double.eps
score <- function(degree) { (1:n / (n + 1))^(degree - 1) }

distance <- function(degree) {
  twice_power <- 2 * (degree - 1)
  stored <- as.bigq(score(degree))
  by_hand_squared <- as.bigq(1:n, n + 1)^twice_power
  d <- as.numeric(stored^2 / by_hand_squared - 1) / 2 / eps
  c(degree = degree, bound = (degree + 1) / 2, largest = max(abs(d)))
}

print(t(sapply(c(1.5, 2.5, 29.5), distance)), digits = 3)
