# Scores as whole numbers, built from the degree read as a decimal fraction.
# A simulated numerical analyst (an agent Claude asked on 2026-12-13) wrote
# these two functions, and Claude reran them. The summary
# memos/summary_degrees_that_are_not_whole_numbers.qmd describes the idea.
#
# Read the degree 1.503 as 1503/1000, so that degree - 1 is the fraction
# a/q = 503/1000. The division by n + 1 is left out, because it multiplies
# every score by the same number. Write the rank r as a product of primes
# and split r^(a/q) into a whole number t times the q-th root of a whole
# number k that holds no q-th power: at a/q = 1/2, rank 8 = 2^3 gives
# t = 2 and k = 2, which is 2 * sqrt(2). The root of each k is computed
# once, as the whole part of 2^G times the root, by arithmetic on whole
# numbers alone. Ranks with the same k then share one rounded root, so two
# sums that are equal on paper are the same whole number.

library(gmp)
# Largest whole number x with x^q <= N, found by halving an interval.
# Only whole-number arithmetic, so every machine returns the same x.
whole_root <- function(N, q) {
  lo <- as.bigz(0)
  hi <- as.bigz(2)^(sizeinbase(N, 2) %/% q + 1)
  while (hi - lo > 1) {
    mid <- (lo + hi) %/% 2
    if (mid^q <= N) { lo <- mid } else { hi <- mid }
  }
  lo
}
# Whole-number scores for ranks 1..n at power a/q (the degree minus 1, in
# lowest terms). r^(a/q) = t * k^(1/q) with t and k whole and k free of
# q-th powers. The score is t * floor(2^G * k^(1/q)), and ranks that share
# k share one rounded root, so sums equal by hand are equal whole numbers.
whole_scores <- function(n, m, a, q) {
  G <- 128 + ceiling(a / q * log2(n)) + ceiling(log2(m))
  roots <- list()
  out <- as.bigz(rep(0, n))
  for (r in 1:n) {
    t <- as.bigz(1); k <- as.bigz(1)
    if (r > 1) {
      f <- table(as.character(factorize(r)))
      for (p in names(f)) {
        e <- a * as.integer(f[[p]])
        t <- t * as.bigz(p)^(e %/% q); k <- k * as.bigz(p)^(e %% q)
      }
    }
    key <- as.character(k)
    if (is.null(roots[[key]])) { roots[[key]] <- whole_root(k * as.bigz(2)^(q * G), q) }
    out[r] <- t * roots[[key]]
  }
  out
}
