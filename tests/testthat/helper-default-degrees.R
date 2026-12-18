# Functions for the tests of the default values of zeta in
# test-cmrss-default-degrees.R and in the three files whose names begin with
# test-cmrss-default-degrees-. testthat runs every file whose name begins
# with helper before it runs the tests. The rule and the decisions A to G
# that the comments cite are stated at the top of
# test-cmrss-default-degrees.R.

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
