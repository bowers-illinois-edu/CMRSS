# Comparing two rank sums of polynomial scores without rounding error.
#
# A test statistic here is the sum of w(r) = (r / n)^(a / q) over a set of
# ranks (exact_keys.R), where zeta - 1 = a / q in lowest terms. Two
# statistics are compared through the ranks that one set holds and the
# other does not. Call those A and B. Ranks in both sets add the same
# amount to both sums, so they cancel exactly. exact_sign_disjoint() then
# tries four steps, cheapest first, and stops at the first that decides.
#   1. Two rules that need no arithmetic, from the statistician's prototype
#      (Memos/cmrss_memos/three_ways_to_add_scores_check/exact_order_statistics/). If
#      A's ranks, sorted, each exceed B's in the same place and A has at
#      least as many, A's sum is larger, because every score is positive
#      and increases with the rank. And if the largest rank d in A or B is
#      at most zeta, the side holding d is larger: the sum of j^p over
#      j < d is below d^(p + 1) / (p + 1), which is at most d^p when
#      d <= p + 1 = zeta.
#   2. The keys of A and B, logs of their sums with a proven error bound.
#   3. When zeta is a whole number (q = 1) and the scores r^a are short
#      enough, the sums of the whole numbers r^a themselves.
#   4. Whole numbers lo and hi with lo <= 2^G (r / d)^(a / q) <= hi for each
#      rank, from whole-number arithmetic alone, added for A and for B. When
#      the interval for the difference excludes 0, it gives the sign. When
#      it holds 0, Besicovitch's theorem says whether the sums are equal on
#      paper, and if they are not, G doubles until the interval excludes 0.
#      This step is in exact_whole_bits.R.
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)
#
# Besicovitch (1940, J. London Math. Soc. 15: 3-6, Theorem 2 on p. 4 and
# Corollary 1 on p. 6): q-th roots of different whole numbers with no q-th
# power as a factor are linearly independent over the rational numbers.
# Write r = w u^q with w free of q-th powers. Then r^(a / q) = u^a w^(a / q),
# and two sums are equal on paper exactly when, for every w, the sums of u^a
# over the ranks with that w are equal. When 2^q exceeds every rank, every
# u is 1, every rank is its own w, and two sets with no rank in common
# cannot have equal sums.

#' The exponent zeta - 1 of a polynomial score as a fraction a / q
#'
#' CMRSS reads the degree zeta as a decimal with at most three decimals, so
#' that zeta - 1 = a / q with q dividing 1000. A degree with more decimals
#' stops with an error: Jake decided on 2026-12-14 that the user should then
#' choose the test, for example 2.472 for 2.47213595.
#'
#' @param degree The degree zeta, one finite number.
#' @return A list with a and q, whole numbers stored as doubles, in lowest
#'   terms, q > 0.
#' @keywords internal
polynomial_fraction <- function(degree) {
  thousandths <- round(degree * 1000)
  # A degree typed with three decimals is the double nearest to that
  # decimal, which is thousandths / 1000 computed in R. A degree computed by
  # a formula may differ from it in the last binary digit, so a few units
  # in the last place are allowed.
  if (abs(degree - thousandths / 1000) > 8 * .Machine$double.eps * abs(degree)) {
    stop(sprintf(paste0(
      "The polynomial degree %s has more than three decimals. In a ",
      "completely randomized experiment CMRSS computes the scores ",
      "(rank / (n + 1))^(degree - 1) without rounding error, which needs a ",
      "degree with at most three decimals. Round the degree, for example ",
      "to %s."), format(degree, digits = 15), format(thousandths / 1000)))
  }
  power <- gmp::as.bigq(thousandths - 1000, 1000)
  list(a = as.numeric(gmp::numerator(power)), q = as.numeric(gmp::denominator(power)))
}

#' What the comparisons need to know about one degree
#'
#' @param n Number of units.
#' @param degree The polynomial degree zeta.
#' @return A list with n, a, q, the double e = a / q, and the degree.
#' @keywords internal
exact_context <- function(n, degree) {
  f <- polynomial_fraction(degree)
  list(n = n, a = f$a, q = f$q, e = f$a / f$q, degree = degree)
}

#' Sign of the sum over S1 minus the sum over S2, on paper
#'
#' @param S1,S2 Sets of ranks.
#' @param ctx From exact_context().
#' @return -1, 0, or 1.
#' @keywords internal
exact_sign <- function(S1, S2, ctx) {
  exact_sign_disjoint(S1[!(S1 %in% S2)], S2[!(S2 %in% S1)], ctx)
}

#' Sign of the sum over A minus the sum over B, for A and B with no rank in
#' common
#'
#' @inheritParams exact_sign
#' @param A,B Disjoint sets of ranks.
#' @keywords internal
exact_sign_disjoint <- function(A, B, ctx) {
  if (!length(A) && !length(B)) {
    return(0L)
  }
  if (!length(B)) {
    return(1L)
  }
  if (!length(A)) {
    return(-1L)
  }
  rule <- exact_cheap_rule(A, B, ctx)
  if (!is.na(rule)) {
    return(rule)
  }
  ka <- exact_key_one(A, ctx$e, ctx$n)
  kb <- exact_key_one(B, ctx$e, ctx$n)
  if (ka[["L"]] - ka[["eps"]] > kb[["L"]] + kb[["eps"]]) {
    return(1L)
  }
  if (kb[["L"]] - kb[["eps"]] > ka[["L"]] + ka[["eps"]]) {
    return(-1L)
  }
  # At a whole degree the scores are the whole numbers r^a. While they
  # have at most about 4,000 binary digits, gmp adds them faster than the
  # bounds of step 4 can be computed.
  if (ctx$q == 1 && ctx$a * log2(max(A, B)) <= 4096) {
    difference <- sum(gmp::as.bigz(A)^ctx$a) - sum(gmp::as.bigz(B)^ctx$a)
    if (difference > 0) {
      return(1L)
    }
    if (difference < 0) {
      return(-1L)
    }
    return(0L)
  }
  exact_sign_bits(A, B, ctx)
}

#' The two rules that need no arithmetic
#'
#' @inheritParams exact_sign_disjoint
#' @return 1 or -1 when a rule decides, NA otherwise.
#' @keywords internal
exact_cheap_rule <- function(A, B, ctx) {
  As <- sort(A, decreasing = TRUE)
  Bs <- sort(B, decreasing = TRUE)
  if (length(As) >= length(Bs) && all(As[seq_along(Bs)] > Bs)) {
    return(1L)
  }
  if (length(Bs) >= length(As) && all(Bs[seq_along(As)] > As)) {
    return(-1L)
  }
  # d <= zeta = 1 + a / q, in whole numbers.
  d <- max(As[1], Bs[1])
  if (ctx$q * d <= ctx$q + ctx$a) {
    if (As[1] == d) {
      return(1L)
    }
    return(-1L)
  }
  NA_integer_
}
