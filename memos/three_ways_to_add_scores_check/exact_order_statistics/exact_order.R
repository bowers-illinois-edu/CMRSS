# Exact order of rank-sum statistics with transformed ranks r^(a/q).
#
# Written 2026-12-14 for the team lead, as a prototype of the comparison
# that CMRSS could use when zeta is not a whole number or is very large.
# Nothing here is package code.
#
# The statistic of a set S of treated ranks is T(S) = sum over r in S of
# r^p, p = zeta - 1 = a / q in lowest terms. The factor (n + 1)^(-p) that
# phi(r / (n + 1)) carries is the same for every rank and is left out.
#
# Two statistics are compared through the ranks that one set treats and the
# other does not: shared ranks add the same amount to both sums and cancel
# exactly. Write A for the ranks only in S1, B for the ranks only in S2, and
# d for the largest rank in A or B. Then T(S1) - T(S2) = s_d * Delta, with
#   Delta = sum over A of (r / d)^p - sum over B of (r / d)^p.
# The comparison
#   (1) settles some pairs with no arithmetic: when one side's ranks, sorted,
#       are each above the other side's, or when d <= zeta (then s_d is
#       larger than all lower scores together);
#   (2) otherwise encloses Delta between two numbers computed with whole
#       numbers only, rounding every step down for the lower number and up
#       for the upper one, and returns the sign when 0 is outside;
#   (3) when 0 is inside, tests whether Delta is 0 on paper (Besicovitch
#       1940, Theorem 2 on p. 4 and Corollary 1 on p. 6), and if it is not,
#       encloses again with twice the digits.

suppressMessages(library(gmp))

# p = zeta - 1 as a / q in lowest terms, with zeta read to `places` decimals.
zeta_fraction <- function(zeta, places = 2) {
  den <- 10^places
  num <- round((zeta - 1) * den)
  g <- as.numeric(gcd.bigz(as.bigz(num), as.bigz(den)))
  list(a = num / g, q = den / g, p = num / den)
}

# Largest whole number x with x^q <= N, for each element of N (bigz). The
# start comes from ordinary arithmetic and only sets the speed; the check
# at the end, x^q <= N < (x + 1)^q in whole numbers, is what makes the
# result exact.
iroot_floor <- function(N, q, approx, W) {
  # approx: (r / d)^(1/q) in doubles; the root is about approx * 2^W
  top <- min(W, 52)
  x <- as.bigz(floor(approx * 2^top)) * as.bigz(2)^(W - top) + 1
  newton <- function(x) {
    ((q - 1) * x + N %/% x^(q - 1)) %/% q
  }
  # One step from any positive start lands at or above the floor root less
  # one (the step is at least N^(1/q) - 1/q by the inequality of means), so
  # one more unit puts it at or above the floor root.
  x <- newton(x) + 1
  repeat {
    y <- newton(x)
    down <- which(y < x)
    if (length(down) == 0) {
      break
    }
    x[down] <- y[down]
  }
  ok <- (x^q <= N) & ((x + 1)^q > N)
  if (!all(ok)) {
    stop("iroot_floor: the root check failed")
  }
  x
}

# Lower and upper whole numbers lo, hi with
#   lo * 2^-G <= (r / d)^(a / q) <= hi * 2^-G
# for each pair of ranks r <= d. Only whole-number arithmetic is used.
enclose_powers <- function(r, d, a, q, G) {
  # Working digits: the power a multiplies the error of the root by at most
  # a, and each of the about 2 log2(a) roundings adds one unit.
  W <- G + ceiling(log2(a + 1)) + 10
  two_W <- as.bigz(2)^W
  rb <- as.bigz(r)
  db <- as.bigz(d)
  if (q == 1) {
    num <- rb * two_W
    y_lo <- num %/% db
    y_hi <- (num + db - 1) %/% db
  } else {
    num <- rb * as.bigz(2)^(q * W)
    n_lo <- num %/% db
    n_hi <- (num + db - 1) %/% db
    approx <- (r / d)^(1 / q)
    y_lo <- iroot_floor(n_lo, q, approx, W)
    y_hi <- iroot_floor(n_hi, q, approx, W)
    # ceiling of the root of n_hi
    up <- which(y_hi^q < n_hi)
    if (length(up) > 0) {
      y_hi[up] <- y_hi[up] + 1
    }
  }
  # Raise to the power a by repeated squaring. Products of lower bounds of
  # nonnegative numbers are lower bounds, and rounding them down keeps them
  # so; the same holds for upper bounds rounded up.
  res_lo <- rep(two_W, length(r))
  res_hi <- rep(two_W, length(r))
  b_lo <- y_lo
  b_hi <- y_hi
  e <- a
  while (e > 0) {
    if (e %% 2 == 1) {
      res_lo <- (res_lo * b_lo) %/% two_W
      res_hi <- (res_hi * b_hi + two_W - 1) %/% two_W
    }
    e <- e %/% 2
    if (e > 0) {
      b_lo <- (b_lo * b_lo) %/% two_W
      b_hi <- (b_hi * b_hi + two_W - 1) %/% two_W
    }
  }
  shift <- as.bigz(2)^(W - G)
  list(lo = res_lo %/% shift, hi = (res_hi + shift - 1) %/% shift)
}

# Rules that need no arithmetic. A and B are disjoint rank sets, not both
# empty. Returns 1 when T(A) > T(B), -1 when T(A) < T(B), NA otherwise.
cheap_rule <- function(A, B, a, q) {
  As <- sort(A, decreasing = TRUE)
  Bs <- sort(B, decreasing = TRUE)
  # Each of B's ranks, largest first, is below the A rank in the same
  # place, and A may have more: every score is positive and increasing.
  if (length(As) >= length(Bs) && all(As[seq_along(Bs)] > Bs)) {
    return(1)
  }
  if (length(Bs) >= length(As) && all(Bs[seq_along(As)] > As)) {
    return(-1)
  }
  # The sum of j^p over j < d is below d^(p+1) / (p+1), which is at most
  # d^p when d <= p + 1 = zeta. So the side holding d is larger. In whole
  # numbers: d <= 1 + a/q  <=>  q d <= q + a.
  d <- max(c(As, Bs))
  if (q * d <= q + a) {
    if (d %in% As) {
      return(1)
    }
    return(-1)
  }
  NA
}

# The pieces of Delta at precision G for disjoint A and B: ranks within
# about G bits of d are enclosed one by one; all lower ranks are bounded
# together by the upper end for the highest of them, since (r/d)^p rises
# with r.
difference_terms <- function(A, B, a, q, G) {
  p <- a / q
  d <- max(c(A, B))
  # (r/d)^p < 2^-(G + 8)  <=>  r < d 2^(-(G + 8)/p). Computed in doubles; it
  # only chooses which ranks go in the tail, and the tail bound below is
  # exact whichever ranks those are.
  r_cut <- d * 2^(-(G + 8) / p)
  A_win <- A[A > r_cut]
  B_win <- B[B > r_cut]
  A_tail <- A[A <= r_cut]
  B_tail <- B[B <= r_cut]
  tail_top <- if (length(A_tail) + length(B_tail) > 0) { max(c(A_tail, B_tail)) } else { NA }
  list(d = d, A_win = A_win, B_win = B_win, nA_tail = length(A_tail),
       nB_tail = length(B_tail), tail_top = tail_top)
}

# Exact test of T(A) = T(B) for disjoint A, B (Besicovitch 1940, Theorem 2,
# p. 4, and Corollary 1, p. 6).
# Write r = w u^q with w free of q-th powers. Then r^(a/q) = u^a w^(a/q),
# and w^(a/q) = t_w k_w^(1/q) with k_w free of q-th powers; distinct w give
# distinct k_w because a and q share no factor. The q-th roots of distinct
# q-th-power-free whole numbers are linearly independent over the
# rationals: each is a product of q-th roots of distinct primes with every
# exponent below q, which is the case Theorem 2 covers (each a_i prime,
# each n_i = q). So T(A) = T(B) exactly when, for every w, the sum of u^a over
# the A ranks with that w equals the sum over the B ranks with that w.
w_u <- function(r, q) {
  u <- rep(1, length(r))
  if (q == 1) {
    return(list(w = rep(1, length(r)), u = r))
  }
  umax <- floor(max(r)^(1 / q) + 1e-9)
  if (umax >= 2) {
    for (v in 2:umax) {
      u[r %% v^q == 0] <- v
    }
  }
  list(w = r / u^q, u = u)
}

tie_on_paper <- function(A, B, a, q) {
  if (length(A) == 0 && length(B) == 0) {
    return(TRUE)
  }
  wa <- w_u(A, q)
  wb <- w_u(B, q)
  groups <- union(wa$w, wb$w)
  # A root that only one side holds has a positive multiple on that side.
  if (!all(groups %in% wa$w) || !all(groups %in% wb$w)) {
    return(FALSE)
  }
  # Cheap screen: the sums must agree modulo any prime.
  primes <- list(as.bigz(2)^61 - 1, as.bigz(2)^89 - 1, as.bigz(2)^107 - 1)
  for (P in primes) {
    for (g in groups) {
      sA <- sum(powm(as.bigz(wa$u[wa$w == g]), a, P)) %% P
      sB <- sum(powm(as.bigz(wb$u[wb$w == g]), a, P)) %% P
      if (sA != sB) {
        return(FALSE)
      }
    }
  }
  for (g in groups) {
    if (sum(as.bigz(wa$u[wa$w == g])^a) != sum(as.bigz(wb$u[wb$w == g])^a)) {
      return(FALSE)
    }
  }
  TRUE
}

# Sign of T(A) - T(B) for disjoint A and B, exactly. `G` is the starting
# precision in bits. Returns the sign and the precision that settled it.
compare_disjoint <- function(A, B, a, q, G = 128, G_max = 2^20) {
  if (length(A) == 0 && length(B) == 0) {
    return(list(sign = 0, how = "same set"))
  }
  rule <- cheap_rule(A, B, a, q)
  if (!is.na(rule)) {
    return(list(sign = rule, how = "rule"))
  }
  tested_tie <- FALSE
  repeat {
    pieces <- difference_terms(A, B, a, q, G)
    r <- c(pieces$A_win, pieces$B_win)
    if (!is.na(pieces$tail_top)) {
      r <- c(r, pieces$tail_top)
    }
    enc <- enclose_powers(r, rep(pieces$d, length(r)), a, q, G)
    nA <- length(pieces$A_win)
    nB <- length(pieces$B_win)
    iA <- seq_len(nA)
    iB <- nA + seq_len(nB)
    hi_tail <- if (is.na(pieces$tail_top)) { as.bigz(0) } else { enc$hi[length(r)] }
    zero <- as.bigz(0)
    sum_or_0 <- function(x) {
      if (length(x) == 0) {
        return(zero)
      }
      sum(x)
    }
    lo <- sum_or_0(enc$lo[iA]) - sum_or_0(enc$hi[iB]) - pieces$nB_tail * hi_tail
    hi <- sum_or_0(enc$hi[iA]) - sum_or_0(enc$lo[iB]) + pieces$nA_tail * hi_tail
    if (lo > 0) {
      return(list(sign = 1, how = paste0("bits ", G)))
    }
    if (hi < 0) {
      return(list(sign = -1, how = paste0("bits ", G)))
    }
    if (!tested_tie) {
      tested_tie <- TRUE
      if (tie_on_paper(A, B, a, q)) {
        return(list(sign = 0, how = "equal on paper"))
      }
    }
    G <- 2 * G
    if (G > G_max) {
      stop("compare_disjoint: no decision at G_max bits")
    }
  }
}

# Sign of T(S1) - T(S2) for any two rank sets.
compare_sets <- function(S1, S2, a, q, G = 128) {
  compare_disjoint(S1[!(S1 %in% S2)], S2[!(S2 %in% S1)], a, q, G)$sign
}

# Signs of T(X[[i]]) - T(Y[[i]]) for many pairs. The first pass encloses
# every pair at G1 = 40 bits and adds the enclosures as whole numbers held
# in doubles, which is exact while the sums stay below 2^53; pairs it cannot
# settle go to compare_disjoint() one at a time.
compare_many <- function(X, Y, a, q, G1 = 40) {
  K <- length(X)
  out <- rep(NA_real_, K)
  how <- rep(NA_character_, K)
  pending <- vector("list", K)
  for (k in seq_len(K)) {
    A <- X[[k]][!(X[[k]] %in% Y[[k]])]
    B <- Y[[k]][!(Y[[k]] %in% X[[k]])]
    if (length(A) == 0 && length(B) == 0) {
      out[k] <- 0
      how[k] <- "same set"
      next
    }
    rule <- cheap_rule(A, B, a, q)
    if (!is.na(rule)) {
      out[k] <- rule
      how[k] <- "rule"
      next
    }
    pending[[k]] <- list(A = A, B = B, pieces = difference_terms(A, B, a, q, G1))
  }
  todo <- which(is.na(out))
  # Pairs with more terms than the doubles can add exactly skip the first pass.
  n_terms <- vapply(todo, function(k) {
    pc <- pending[[k]]$pieces
    length(pc$A_win) + length(pc$B_win) + pc$nA_tail + pc$nB_tail
  }, numeric(1))
  first <- todo[n_terms < 4000]
  if (length(first) > 0) {
    # One small table per pair, joined once (growing vectors with c() in
    # the loop would copy them again at every pair).
    parts <- lapply(first, function(k) {
      pc <- pending[[k]]$pieces
      has_tail <- !is.na(pc$tail_top)
      rk <- c(pc$A_win, pc$B_win, if (has_tail) { pc$tail_top } else { numeric(0) })
      list(pair = rep(k, length(rk)),
           side = c(rep(1L, length(pc$A_win)), rep(-1L, length(pc$B_win)),
                    rep(0L, as.integer(has_tail))),
           r = rk, d = rep(pc$d, length(rk)))
    })
    pair <- unlist(lapply(parts, function(x) { x$pair }))
    side <- unlist(lapply(parts, function(x) { x$side }))
    r <- unlist(lapply(parts, function(x) { x$r }))
    d <- unlist(lapply(parts, function(x) { x$d }))
    enc <- enclose_powers(r, d, a, q, G1)
    lo <- as.numeric(enc$lo)
    hi <- as.numeric(enc$hi)
    f <- factor(pair, levels = first)
    s_lo_A <- tapply(ifelse(side == 1L, lo, 0), f, sum)
    s_hi_A <- tapply(ifelse(side == 1L, hi, 0), f, sum)
    s_lo_B <- tapply(ifelse(side == -1L, lo, 0), f, sum)
    s_hi_B <- tapply(ifelse(side == -1L, hi, 0), f, sum)
    h_tail <- tapply(ifelse(side == 0L, hi, 0), f, sum)
    nA_tail <- vapply(first, function(k) { pending[[k]]$pieces$nA_tail }, numeric(1))
    nB_tail <- vapply(first, function(k) { pending[[k]]$pieces$nB_tail }, numeric(1))
    d_lo <- s_lo_A - s_hi_B - nB_tail * h_tail
    d_hi <- s_hi_A - s_lo_B + nA_tail * h_tail
    if (max(abs(c(d_lo, d_hi, s_hi_A, s_hi_B))) >= 2^52) {
      stop("compare_many: first-pass sums too large for exact doubles")
    }
    out[first[d_lo > 0]] <- 1
    out[first[d_hi < 0]] <- -1
    how[first[d_lo > 0 | d_hi < 0]] <- paste0("bits ", G1)
  }
  for (k in which(is.na(out))) {
    res <- compare_disjoint(pending[[k]]$A, pending[[k]]$B, a, q)
    out[k] <- res$sign
    how[k] <- res$how
  }
  list(sign = out, how = how)
}

# log T(S) in doubles, used only to propose an order.
log_stat <- function(S, p, drop = 0) {
  if (drop > 0) {
    S <- S[-seq_len(drop)]
  }
  if (length(S) == 0) {
    return(-Inf)
  }
  v <- p * log(S)
  mx <- max(v)
  mx + log(sum(exp(v - mx)))
}

# Merge two lists of draw ids, each in increasing order of T, with the
# exact comparison.
merge_exact <- function(x, y, sets, a, q) {
  out <- integer(0)
  while (length(x) > 0 && length(y) > 0) {
    if (compare_sets(sets[[x[1]]], sets[[y[1]]], a, q) <= 0) {
      out <- c(out, x[1])
      x <- x[-1]
    } else {
      out <- c(out, y[1])
      y <- y[-1]
    }
  }
  c(out, x, y)
}

# Propose an order for draws that share their top j ranks: sort by log of
# the sum of the ranks below those j; where neighbours agree to about 1e-9
# (closer than doubles can tell apart), split the run by the next rank and
# recurse, and merge the pieces with the exact comparison.
propose_order <- function(ids, sets, a, q, j = 0) {
  if (length(ids) < 2) {
    return(ids)
  }
  p <- a / q
  key <- vapply(ids, function(i) { log_stat(sets[[i]], p, drop = j) }, numeric(1))
  o <- order(key)
  ids <- ids[o]
  key <- key[o]
  # Two empty remainders (-Inf and -Inf) differ by NaN: they are close.
  gaps <- diff(key)
  gaps[is.nan(gaps)] <- 0
  close <- c(FALSE, gaps <= 1e-9 * pmax(1, abs(key[-1])))
  run_id <- cumsum(!close)
  runs <- split(seq_along(ids), run_id)
  pieces <- lapply(runs, function(pos) {
    members <- ids[pos]
    if (length(members) < 2) {
      return(members)
    }
    nxt <- vapply(members, function(i) {
      s <- sets[[i]]
      if (length(s) > j) { s[j + 1] } else { NA_real_ }
    }, numeric(1))
    if (all(is.na(nxt))) {
      return(members)  # the same set of ranks: tied
    }
    groups <- split(members, ifelse(is.na(nxt), -1, nxt))
    sorted <- lapply(groups, function(g) { propose_order(g, sets, a, q, j + 1) })
    Reduce(function(x, y) { merge_exact(x, y, sets, a, q) }, sorted)
  })
  unlist(pieces, use.names = FALSE)
}

# Sort draws by T exactly. `sets` is a list of rank vectors, each sorted
# from largest to smallest. Returns the order, the certified signs between
# neighbours, and for each draw the number of draws with T at least as large.
exact_sort <- function(sets, a, q) {
  N <- length(sets)
  ord <- propose_order(seq_len(N), sets, a, q)
  repairs <- 0
  repeat {
    cmp <- compare_many(sets[ord[-1]], sets[ord[-N]], a, q)
    bad <- which(cmp$sign < 0)
    if (length(bad) == 0) {
      break
    }
    # Should not happen; if it does, insert each misplaced draw where the
    # exact comparison puts it and certify again.
    repairs <- repairs + length(bad)
    for (i in rev(bad)) {
      pos <- i + 1
      while (pos > 1 && compare_sets(sets[[ord[pos]]], sets[[ord[pos - 1]]], a, q) < 0) {
        tmp <- ord[pos - 1]
        ord[pos - 1] <- ord[pos]
        ord[pos] <- tmp
        pos <- pos - 1
      }
    }
  }
  # A sorted list in which every neighbour is at least as large as the one
  # before it is in increasing order, and equal statistics sit together.
  starts_run <- c(TRUE, cmp$sign != 0)
  run_start <- which(starts_run)[cumsum(starts_run)]
  at_least <- integer(N)
  at_least[ord] <- N - run_start + 1L
  list(order = ord, sign = cmp$sign, how = cmp$how, at_least = at_least,
       repairs = repairs)
}

# Number of draws with T at least T(S_obs), by halving the sorted list with
# the exact comparison: about log2(N) comparisons.
count_at_least <- function(S_obs, sorted, sets, a, q) {
  ord <- sorted$order
  below <- 0
  upper <- length(ord)
  while (below < upper) {
    middle <- (below + upper) %/% 2 + 1
    if (compare_sets(sets[[ord[middle]]], S_obs, a, q) < 0) {
      below <- middle
    } else {
      upper <- middle - 1
    }
  }
  length(ord) - below
}
