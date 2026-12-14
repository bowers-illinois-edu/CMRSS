# Whole-number arithmetic for the comparisons of exact_compare.R: bounds on
# (r / d)^(a / q) from whole numbers alone, the comparison they give, and
# the test of Besicovitch's theorem for sums equal on paper. The top of
# exact_compare.R states the method and the theorem.

#' Largest whole number x with x^q <= N, for each element of N
#'
#' @param N Whole numbers (bigz), at least 1.
#' @param q The root, a whole number.
#' @param approx The root of N / 2^(q W) in doubles, which only sets the
#'   starting point.
#' @param W As in exact_enclose().
#' @return Whole numbers (bigz).
#' @keywords internal
exact_iroot <- function(N, q, approx, W) {
  if (q == 1) {
    return(N)
  }
  top <- min(W, 52)
  x <- gmp::as.bigz(floor(approx * 2^top)) * gmp::as.bigz(2)^(W - top) + 1
  newton <- function(x) {
    ((q - 1) * x + N %/% x^(q - 1)) %/% q
  }
  # By the inequality of means one step from any positive start lands no
  # more than 1 below the root, so one step plus 1 is at or above it. From
  # there each step goes down until it would pass the root.
  x <- newton(x) + 1
  repeat {
    y <- newton(x)
    down <- which(y < x)
    if (length(down) == 0) {
      break
    }
    x[down] <- y[down]
  }
  # The check, in whole numbers, is what makes the result exact.
  if (!all(x^q <= N & (x + 1)^q > N)) {
    stop("exact_iroot(): the check of a whole-number root failed.")
  }
  x
}

#' Whole numbers lo and hi with lo <= 2^G (r / d)^(a / q) <= hi
#'
#' @param r Ranks, each at most d.
#' @param d Ranks, recycled to the length of r.
#' @param a,q The exponent a / q.
#' @param G Binary digits.
#' @return A list of bigz vectors lo and hi.
#' @keywords internal
exact_enclose <- function(r, d, a, q, G) {
  d <- rep_len(d, length(r))
  # Working digits: raising to the power a multiplies the error of the root
  # by at most a, and each of the about 2 log2(a) roundings adds one unit.
  W <- G + ceiling(log2(a + 1)) + 10
  two_W <- gmp::as.bigz(2)^W
  rb <- gmp::as.bigz(r)
  db <- gmp::as.bigz(d)
  if (q == 1) {
    y_lo <- (rb * two_W) %/% db
    y_hi <- (rb * two_W + db - 1) %/% db
  } else {
    num <- rb * gmp::as.bigz(2)^(q * W)
    n_lo <- num %/% db
    n_hi <- (num + db - 1) %/% db
    approx <- (r / d)^(1 / q)
    y_lo <- exact_iroot(n_lo, q, approx, W)
    y_hi <- exact_iroot(n_hi, q, approx, W)
    up <- which(y_hi^q < n_hi)
    if (length(up) > 0) {
      y_hi[up] <- y_hi[up] + 1
    }
  }
  # Raise to the power a by repeated squaring. Products of lower bounds of
  # positive numbers are lower bounds, and rounding them down keeps them
  # so. The same holds for upper bounds rounded up.
  res_lo <- rep(two_W, length(r))
  res_hi <- rep(two_W, length(r))
  b_lo <- y_lo
  b_hi <- y_hi
  power <- a
  while (power > 0) {
    if (power %% 2 == 1) {
      res_lo <- (res_lo * b_lo) %/% two_W
      res_hi <- (res_hi * b_hi + two_W - 1) %/% two_W
    }
    power <- power %/% 2
    if (power > 0) {
      b_lo <- (b_lo * b_lo) %/% two_W
      b_hi <- (b_hi * b_hi + two_W - 1) %/% two_W
    }
  }
  shift <- gmp::as.bigz(2)^(W - G)
  list(lo = res_lo %/% shift, hi = (res_hi + shift - 1) %/% shift)
}

#' Sign of the sum over A minus the sum over B from whole-number bounds
#'
#' @inheritParams exact_sign_disjoint
#' @param G Binary digits to start with.
#' @keywords internal
exact_sign_bits <- function(A, B, ctx, G = 128) {
  a <- ctx$a
  q <- ctx$q
  d <- max(A, B)
  zero <- gmp::as.bigz(0)
  sum_or_zero <- function(x) {
    if (length(x) == 0) {
      return(zero)
    }
    sum(x)
  }
  tested_tie <- FALSE
  repeat {
    # Ranks whose term is below 2^-(G + 8) of d's go into a tail, bounded
    # together by the upper end for the highest of them, since the term
    # rises with the rank. The cut is computed in doubles. It only chooses
    # which ranks go in the tail, and the bound holds whichever they are.
    cut <- d * 2^(-(G + 8) / ctx$e)
    A_win <- A[A > cut]
    B_win <- B[B > cut]
    nA_tail <- sum(A <= cut)
    nB_tail <- sum(B <= cut)
    ranks <- c(A_win, B_win)
    if (nA_tail + nB_tail > 0) {
      ranks <- c(ranks, max(A[A <= cut], B[B <= cut]))
    }
    enc <- exact_enclose(ranks, d, a, q, G)
    iA <- seq_along(A_win)
    iB <- length(A_win) + seq_along(B_win)
    hi_tail <- if (nA_tail + nB_tail > 0) { enc$hi[length(ranks)] } else { zero }
    lo <- sum_or_zero(enc$lo[iA]) - sum_or_zero(enc$hi[iB]) - nB_tail * hi_tail
    hi <- sum_or_zero(enc$hi[iA]) - sum_or_zero(enc$lo[iB]) + nA_tail * hi_tail
    if (lo > 0) {
      return(1L)
    }
    if (hi < 0) {
      return(-1L)
    }
    if (!tested_tie) {
      tested_tie <- TRUE
      if (exact_tie_on_paper(A, B, ctx)) {
        return(0L)
      }
    }
    G <- 2 * G
    if (G > 2^16) {
      stop("exact_sign_bits(): two sums that differ on paper were not ",
           "separated with 65,536 binary digits.")
    }
  }
}

#' TRUE when the sums over A and B are equal on paper
#'
#' @inheritParams exact_sign_disjoint
#' @keywords internal
exact_tie_on_paper <- function(A, B, ctx) {
  a <- ctx$a
  q <- ctx$q
  # Every u is 1 when 2^q exceeds every rank, and then disjoint sets
  # cannot tie (see the top of this file).
  if (q > 1 && 2^q > max(A, B)) {
    return(FALSE)
  }
  split_w_u <- function(r) {
    if (q == 1) {
      return(list(w = rep(1, length(r)), u = r))
    }
    u <- rep(1, length(r))
    largest <- floor(max(r)^(1 / q) + 1e-9)
    if (largest >= 2) {
      # The largest v with v^q dividing r is u; the loop ends on it.
      for (v in 2:largest) {
        u[r %% v^q == 0] <- v
      }
    }
    list(w = r / u^q, u = u)
  }
  wa <- split_w_u(A)
  wb <- split_w_u(B)
  groups <- union(wa$w, wb$w)
  # A w that only one side holds gives that side a positive term that the
  # other cannot match.
  if (!all(groups %in% wa$w) || !all(groups %in% wb$w)) {
    return(FALSE)
  }
  # Sums that are equal are equal modulo any prime, so a difference modulo
  # one prime proves the sums differ. This avoids the whole numbers u^a,
  # which can have hundreds of thousands of digits.
  primes <- list(gmp::as.bigz(2)^61 - 1, gmp::as.bigz(2)^89 - 1, gmp::as.bigz(2)^107 - 1)
  for (P in primes) {
    for (g in groups) {
      sA <- sum(gmp::powm(gmp::as.bigz(wa$u[wa$w == g]), a, P)) %% P
      sB <- sum(gmp::powm(gmp::as.bigz(wb$u[wb$w == g]), a, P)) %% P
      if (sA != sB) {
        return(FALSE)
      }
    }
  }
  for (g in groups) {
    if (sum(gmp::as.bigz(wa$u[wa$w == g])^a) != sum(gmp::as.bigz(wb$u[wb$w == g])^a)) {
      return(FALSE)
    }
  }
  TRUE
}
