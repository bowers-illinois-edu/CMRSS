# Approximate values of rank sums of polynomial scores, with a proven bound
# on their error.
#
# The polynomial score of rank r is (r / (n + 1))^(zeta - 1). Every
# assignment has the same number of treated units, so a factor that all
# ranks share changes no comparison, and the files exact_*.R work with
# w(r) = (r / n)^e, where e = zeta - 1 = a / q in lowest terms
# (exact_compare.R). A test statistic is then the sum of w(r) over a set S
# of ranks.
#
# Sorting the drawn statistics needs one number for each of them. A sum
# of R's doubles cannot be that number: at zeta = 50,000 and n = 100,000
# the score of the rank 250 below the top is below 10^-54 of the top score,
# so a double sum keeps only the top few hundred ranks. The number used here
# is the log of the sum, written with the top rank R of S as
#
#   L(S) = e log(R / n) + log(1 + s),  s = sum over r in S, r < R, of (r / R)^e.
#
# A log keeps its relative precision however small the sum is. Each key
# comes with a bound eps(S) on its error, derived below, so that two keys
# whose intervals [L - eps, L + eps] do not overlap order their sums as on
# paper. Two sums whose intervals overlap go to the whole-number comparison
# in exact_compare.R. A bound that is too large only sends more pairs there;
# it never makes an order wrong.
#
# The bound. Write u = 2^-53, and assume R's log, log1p, and exp are off by
# at most 2 units in the last place.
#   1. exact_term_log() computes v = e log(r / R) for r <= R. When r >= R / 2
#      it takes log1p((r - R) / R): r - R is exact, the division and e (a
#      double near a / q) each add a relative u, log1p adds 2u, and the
#      rounding of the argument adds at most 2u, because |log1p(x)| >= |x|
#      for x in [-1/2, 0]. That is 6u relative to v. When r < R / 2 it takes
#      e (log r - log R): the two logs are off by 2u log r and 2u log R, and
#      the subtraction and product add 3u |v|. Since |v| >= e log 2, the
#      total is below (3 + 4 log2(R)) u |v|. So
#      exact_term_err(n) = 4 log2(n) + 10 bounds both, in units of u |v|.
#   2. exp(v) is then off by at most (term_err |v| + 2) u relative to w(r).
#   3. The terms are added in about sqrt(m) blocks of about sqrt(m) terms,
#      which adds at most (b + nb) u s, where b and nb are the block counts.
#   4. log1p(s) adds the error of s divided by 1 + s, plus 2u log1p(s), and
#      the last addition adds u |L|.
# The key's bound is exact_safety = 50 times the total, which leaves room
# for a math library 50 times less accurate than assumed and for the terms
# of second order. The numerical analyst's prototype
# (Memos/cmrss_memos/three_ways_to_add_scores_check/exact_order_numerics/) checked
# 24,000 keys against decimal arithmetic. Every key was within 0.005 of
# its bound. That prototype used the fixed value 90 in place of
# exact_term_err(n). Step 1 above gives 3 + 4 log2(n), and this file uses
# 4 log2(n) + 10: 76 at n = 100,000 and 90 at n = 1,000,000.
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)

exact_u <- 2^-53
exact_safety <- 50

#' Relative error of exact_term_log() in units of 2^-53 times its value
#'
#' @param n Number of units, the largest rank.
#' @return A number: 4 log2(n) + 10.
#' @keywords internal
exact_term_err <- function(n) {
  4 * log2(max(n, 2)) + 10
}

#' e log(r / R) for ranks r at most R, computed accurately
#'
#' @param r Ranks.
#' @param R Ranks at least as large, recycled to the length of r.
#' @param e The exponent zeta - 1 as a double.
#' @return A numeric vector of values at most 0.
#' @keywords internal
exact_term_log <- function(r, R, e) {
  R <- rep_len(R, length(r))
  near <- r >= R / 2
  out <- numeric(length(r))
  out[near] <- e * log1p((r[near] - R[near]) / R[near])
  out[!near] <- e * (log(r[!near]) - log(R[!near]))
  out
}

#' Bound on the error of a key, from the parts that the derivation names
#'
#' @param lt The key's first term, e log(R / n).
#' @param L The key.
#' @param s The sum of (r / R)^e below the top rank.
#' @param pe The sum of the terms' own bounds, w(r) (term_err |v| + 2).
#' @param adds b + nb, the bound on the error of adding the terms, in units
#'   of u s.
#' @param term_err exact_term_err(n).
#' @keywords internal
exact_key_bound <- function(lt, L, s, pe, adds, term_err) {
  exact_safety * exact_u *
    (term_err * abs(lt) + 3 * (abs(L) + abs(lt)) + (pe + adds * s) / (1 + s) + 1)
}

#' Keys of the sums over many sets of ranks at once
#'
#' @param X An integer matrix of ranks. Each column holds one set, sorted
#'   from largest to smallest.
#' @param e The exponent zeta - 1 as a double.
#' @param n Number of units.
#' @param from For each column, the first row that counts. Rows above it
#'   are left out, which is how a block of sets that share their top ranks
#'   is keyed on the ranks after those (exact_order.R).
#' @param m_total The number of ranks in each full set. When X holds only
#'   the largest nrow(X) of them, each of the m_total - nrow(X) ranks not
#'   held is below the last one held, and the bound grows by their largest
#'   possible sum.
#' @return A list with the keys L and their bounds eps, one for each column.
#' @keywords internal
exact_keys_matrix <- function(X, e, n, from = rep(1L, ncol(X)), m_total = nrow(X)) {
  m <- nrow(X)
  D <- ncol(X)
  term_err <- exact_term_err(n)
  b <- max(1L, as.integer(ceiling(sqrt(m))))
  nb <- as.integer(ceiling(m / b))
  L <- numeric(D)
  eps <- numeric(D)
  # Columns go through in groups that keep each temporary matrix near two
  # million numbers, so that 50,000 treated units do not need gigabytes.
  per <- max(1L, as.integer(2e6 %/% max(m, 1L)))
  for (start in seq.int(1L, D, by = per)) {
    cols <- start:min(D, start + per - 1L)
    Xc <- X[, cols, drop = FALSE]
    f <- from[cols]
    top <- Xc[cbind(f, seq_along(cols))]
    v <- exact_term_log(as.vector(Xc), rep(top, each = m), e)
    w <- exp(v)
    # The top itself, and the rows above it, add nothing to s.
    w[as.vector(row(Xc)) <= rep(f, each = m)] <- 0
    pe <- colSums(matrix(w * (term_err * abs(v) + 2), nrow = m))
    w <- matrix(w, nrow = m)
    if (b * nb > m) {
      w <- rbind(w, matrix(0, b * nb - m, ncol(w)))
    }
    s <- colSums(matrix(colSums(matrix(w, nrow = b)), nrow = nb))
    lt <- exact_term_log(top, n, e)
    Lc <- lt + log1p(s)
    L[cols] <- Lc
    eps[cols] <- exact_key_bound(lt, Lc, s, pe, b + nb, term_err)
    if (m_total > m) {
      # log(1 + s + tail) - log(1 + s) <= tail / (1 + s).
      tail <- (m_total - m) * exp(exact_term_log(Xc[m, ], top, e))
      eps[cols] <- eps[cols] + 2 * tail / (1 + s)
    }
  }
  list(L = L, eps = eps)
}

#' Key of the sum over one set of ranks, plus copies of one more term
#'
#' @param ranks The ranks, in any order.
#' @param e,n As in exact_keys_matrix().
#' @param extra A rank whose term is added `count` times, to bound terms
#'   that are not known individually; NULL for none.
#' @param count How many times the term of `extra` is added.
#' @return A numeric vector with elements L and eps.
#' @keywords internal
exact_key_one <- function(ranks, e, n, extra = NULL, count = 0) {
  r <- c(ranks, extra)
  coef <- c(rep(1, length(ranks)), rep(count, length(extra)))
  top <- max(r)
  v <- exact_term_log(r, top, e)
  terms <- coef * exp(v)
  total <- sum(terms)
  term_err <- exact_term_err(n)
  pe <- sum(terms * (term_err * abs(v) + 2))
  lt <- exact_term_log(top, n, e)
  L <- lt + log(total)
  # As exact_key_bound(), with total = 1 + s and the sum of all
  # length(r) terms off by at most length(r) u total.
  eps <- exact_safety * exact_u *
    (term_err * abs(lt) + 3 * (abs(L) + abs(lt)) + (pe + length(r) * total) / total + 1)
  c(L = L, eps = eps)
}

#' Sort keys and find where the order between neighbors is proven
#'
#' @param L Keys.
#' @param eps Their bounds.
#' @return A list with `order`, the permutation that sorts L, and `block`,
#'   which numbers the runs of the sorted keys. Every sum in one block is
#'   below every sum in a later block. Within a block the keys do not
#'   decide.
#' @keywords internal
exact_certified_blocks <- function(L, eps) {
  o <- order(L)
  k <- length(o)
  if (k <= 1L) {
    return(list(order = o, block = rep(1L, k)))
  }
  lo <- (L - eps)[o]
  hi <- (L + eps)[o]
  # A cut after position i is proven when the largest upper end up to i is
  # below the smallest lower end after i.
  before <- cummax(hi)[-k]
  after <- rev(cummin(rev(lo)))[-1L]
  list(order = o, block = cumsum(c(TRUE, before < after)))
}
