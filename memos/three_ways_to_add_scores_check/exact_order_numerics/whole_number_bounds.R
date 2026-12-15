# Whole-number arithmetic for exact_order.R: bounds on (r / R)^(a/q) by
# whole numbers, the exact parts t and k of r^(a/q) = t k^(1/q), and the
# exact comparison of two statistics. Needs gmp. Sourced by exact_order.R.


# floor(N^(1/q)) for a vector of nonnegative whole numbers, by Newton's
# method from above. The start is the root from log2(N) raised by a relative
# 2^-30, far more than the error of a double, so it is above the root.
iroot_floor <- function(N, q) {
  if (q == 1) {
    return(N)
  }
  x <- as.bigz(rep(0, length(N)))
  pos <- N > 0
  if (!any(pos)) {
    return(x)
  }
  Np <- N[pos]
  f <- as.numeric(log2.bigz(Np)) / q
  whole <- floor(f)
  start <- as.bigz(rep(0, length(Np)))
  small <- whole < 50
  if (any(small)) {
    start[small] <- as.bigz(ceiling(2^f[small] * (1 + 2^-30))) + 2
  }
  if (any(!small)) {
    mant <- as.bigz(ceiling(2^(f[!small] - whole[!small] + 50) * (1 + 2^-30)))
    start[!small] <- mant * as.bigz(2)^(whole[!small] - 50) + 2
  }
  y <- start
  active <- rep(TRUE, length(Np))
  repeat {
    ya <- y[active]
    nxt <- ((q - 1) * ya + Np[active] %/% ya^(q - 1)) %/% q
    moved <- nxt < ya
    idx <- which(active)
    y[idx[moved]] <- nxt[moved]
    active[idx[!moved]] <- FALSE
    if (!any(active)) {
      break
    }
  }
  x[pos] <- y
  x
}

# Keep about `keep` bits of each mantissa, rounding down or up.
trim_bits <- function(M, E, keep, up) {
  s <- sizeinbase(M, 2) - keep
  big <- s > 0
  if (any(big)) {
    div <- as.bigz(2)^s[big]
    if (up) {
      M[big] <- -((-M[big]) %/% div)
    } else {
      M[big] <- M[big] %/% div
    }
    E[big] <- E[big] + s[big]
  }
  list(M = M, E = E)
}

# (y 2^-Pp)^a as M 2^E, every product rounded down (up = FALSE) or up.
pow_chain <- function(y, a, Pp, up) {
  keep <- Pp + 8
  rM <- as.bigz(rep(1, length(y)))
  rE <- rep(0, length(y))
  bM <- y
  bE <- rep(-Pp, length(y))
  while (a > 0) {
    if (a %% 2 == 1) {
      t <- trim_bits(rM * bM, rE + bE, keep, up)
      rM <- t$M
      rE <- t$E
    }
    a <- a %/% 2
    if (a > 0) {
      t <- trim_bits(bM * bM, 2 * bE, keep, up)
      bM <- t$M
      bE <- t$E
    }
  }
  list(M = rM, E = rE)
}

# M 2^s as a whole number, rounded down or up.
shift_round <- function(M, s, up) {
  out <- M
  neg <- s < 0
  if (any(!neg)) {
    out[!neg] <- M[!neg] * as.bigz(2)^s[!neg]
  }
  if (any(neg)) {
    tiny <- neg & (-s > sizeinbase(M, 2) + 1)
    mid <- neg & !tiny
    if (any(tiny)) {
      out[tiny] <- if (up) { 1 } else { 0 }
    }
    if (any(mid)) {
      div <- as.bigz(2)^(-s[mid])
      out[mid] <- if (up) { -((-M[mid]) %/% div) } else { M[mid] %/% div }
    }
  }
  out
}

# Whole numbers lo <= 2^P (r / R)^(a/q) <= hi, for ranks r <= R.
pow_interval <- function(r, R, ctx, P) {
  a <- ctx$a
  q <- ctx$q
  lo <- as.bigz(rep(0, length(r)))
  hi <- as.bigz(rep(1, length(r)))
  # Ranks whose value is below 2^-(P + 8) keep [0, 1] without computing:
  # the double estimate of log2 is off by far less than 8.
  keepr <- ctx$e * log2(r / R) >= -(P + 8)
  if (!any(keepr)) {
    return(list(lo = lo, hi = hi))
  }
  rk <- r[keepr]
  Pp <- P + ceiling(log2(R)) + ceiling(log2(a + 1)) + 20
  N <- (as.bigz(rk) * as.bigz(2)^(q * Pp)) %/% R
  y <- iroot_floor(N, q)
  # 2^Pp (r / R)^(1/q) lies in [y, y + 2).
  low <- pow_chain(y, a, Pp, up = FALSE)
  high <- pow_chain(y + 2, a, Pp, up = TRUE)
  lo[keepr] <- shift_round(low$M, low$E + P, up = FALSE)
  hi[keepr] <- shift_round(high$M, high$E + P, up = TRUE)
  list(lo = lo, hi = hi)
}

# Exponents of the primes in each rank: a list of (prime, exponent) pairs.
factor_rank <- function(r, spf) {
  p <- integer(0)
  ex <- integer(0)
  while (r > 1) {
    s <- spf[r]
    k <- 0L
    while (r %% s == 0) {
      r <- r %/% s
      k <- k + 1L
    }
    p <- c(p, s)
    ex <- c(ex, k)
  }
  list(p = p, ex = ex)
}

# r^(a/q) = t k^(1/q) with t, k whole and k free of q-th powers. With
# exact = FALSE only k is returned (t may be too large to hold).
kernel_parts <- function(r, ctx, exact = TRUE) {
  k <- as.bigz(rep(1, length(r)))
  t <- as.bigz(rep(1, length(r)))
  for (i in seq_along(r)) {
    f <- factor_rank(r[i], ctx$spf)
    if (length(f$p)) {
      E <- ctx$a * f$ex
      k[i] <- prod(as.bigz(f$p)^(E %% ctx$q))
      if (exact) {
        t[i] <- prod(as.bigz(f$p)^(E %/% ctx$q))
      }
    }
  }
  list(k = k, t = t)
}

# Sign of sum_A r^(a/q) - sum_B r^(a/q) from the exact t_r and k_r.
cmp_kernels <- function(A, B, ctx) {
  count_stat(ctx, "kernel_path")
  pa <- kernel_parts(A, ctx)
  pb <- kernel_parts(B, ctx)
  keys <- c(as.character(pa$k), as.character(pb$k))
  tt <- c(pa$t, -pb$t)
  ukeys <- unique(keys)
  coef <- as.bigz(rep(0, length(ukeys)))
  for (j in seq_along(ukeys)) {
    coef[j] <- sum(tt[keys == ukeys[j]])
  }
  nz <- coef != 0
  if (!any(nz)) {
    count_stat(ctx, "ties_on_paper")
    return(0L)
  }
  coef <- coef[nz]
  kk <- as.bigz(ukeys[nz])
  if (all(coef > 0)) {
    return(1L)
  }
  if (all(coef < 0)) {
    return(-1L)
  }
  # Mixed signs: bound sum coef_k k^(1/q) with roots to G bits.
  G <- 64
  repeat {
    root <- iroot_floor(kk * as.bigz(2)^(ctx$q * G), ctx$q)
    pos <- coef > 0
    lo <- sum(c(coef[pos] * root[pos], coef[!pos] * (root[!pos] + 1)))
    hi <- sum(c(coef[pos] * (root[pos] + 1), coef[!pos] * root[!pos]))
    if (lo > 0) {
      return(1L)
    }
    if (hi < 0) {
      return(-1L)
    }
    G <- 2 * G
    count_stat(ctx, "kernel_doublings")
  }
}

# Does arithmetic modulo three primes prove that some group total differs?
# If two statistics are equal on paper, every group total agrees, so it
# agrees modulo any prime; a disagreement modulo one prime is a proof.
residues_refute <- function(A, B, ctx) {
  primes <- as.bigz(c(2147483647, 2147483629, 2147483587))
  r <- c(A, B)
  sgn <- c(rep(1, length(A)), rep(-1, length(B)))
  kparts <- kernel_parts(r, ctx, exact = FALSE)
  keys <- as.character(kparts$k)
  for (pm in seq_along(primes)) {
    P <- primes[pm]
    tm <- as.bigz(rep(1, length(r)))
    for (i in seq_along(r)) {
      f <- factor_rank(r[i], ctx$spf)
      if (length(f$p)) {
        ex <- (ctx$a * f$ex) %/% ctx$q
        tm[i] <- prod(powm(as.bigz(f$p), as.bigz(ex), P)) %% P
      }
    }
    for (kk in unique(keys)) {
      sel <- keys == kk
      if (sum(sgn[sel] * tm[sel]) %% P != 0) {
        return(TRUE)
      }
    }
  }
  FALSE
}

# Sign of sum_A - sum_B with bounds on 2^P (r / R)^(a/q), P doubling.
cmp_numeric <- function(A, B, ctx, P = 128) {
  count_stat(ctx, "numeric_path")
  R <- max(A, B)
  refuted <- ctx$singleton
  repeat {
    ia <- pow_interval(A, R, ctx, P)
    ib <- pow_interval(B, R, ctx, P)
    if (sum(ia$lo) > sum(ib$hi)) {
      return(1L)
    }
    if (sum(ib$lo) > sum(ia$hi)) {
      return(-1L)
    }
    if (!refuted) {
      if (residues_refute(A, B, ctx)) {
        refuted <- TRUE
      } else {
        # Every residue agrees: decide with the exact whole numbers,
        # however large.
        return(cmp_kernels(A, B, ctx))
      }
    }
    P <- 2 * P
    count_stat(ctx, "numeric_doublings")
  }
}

# Whole-number bounds lo_r <= 2^TABLE_BITS (r / n)^(a/q) <= lo_r + width_r,
# computed for a rank the first time exact_cmp() needs it and kept for the
# zeta of ctx (all 100,000 ranks take 0.1 to 17 s).
TABLE_BITS <- 128
rank_bounds <- function(r, ctx) {
  tb <- get0("table", envir = ctx$stats, inherits = FALSE)
  if (is.null(tb)) {
    tb <- list(lo = as.bigz(rep(0, ctx$n)), width = rep(NA_real_, ctx$n))
  }
  missing <- unique(r[is.na(tb$width[r])])
  if (length(missing)) {
    b <- pow_interval(missing, ctx$n, ctx, TABLE_BITS)
    tb$lo[missing] <- b$lo
    tb$width[missing] <- as.numeric(b$hi - b$lo)
    assign("table", tb, envir = ctx$stats)
    count_stat(ctx, "table_ranks", length(missing))
  }
  list(lo = tb$lo[r], width = tb$width[r])
}

# Exact comparison of two statistics given as sets of treated ranks:
# -1, 0, or 1 as sum_S1 is below, equal to, or above sum_S2 on paper.
exact_cmp <- function(S1, S2, ctx, t_budget = 2^26, use_table = TRUE) {
  count_stat(ctx, "exact_cmp")
  A <- setdiff(S1, S2)
  B <- setdiff(S2, S1)
  if (!length(A) && !length(B)) {
    return(0L)
  }
  if (!length(B)) {
    return(1L)
  }
  if (!length(A)) {
    return(-1L)
  }
  ka <- key_one(A, ctx$e, ctx$n)
  kb <- key_one(B, ctx$e, ctx$n)
  if (ka[["L"]] - ka[["eps"]] > kb[["L"]] + kb[["eps"]]) {
    return(1L)
  }
  if (kb[["L"]] - kb[["eps"]] > ka[["L"]] + ka[["eps"]]) {
    return(-1L)
  }
  # Whole-number bounds from the table of all ranks, relative to the
  # largest score w(n). They settle near ties among sets whose top ranks are
  # near n, which the keys in doubles leave when m is large and zeta small.
  if (use_table) {
    ta <- rank_bounds(A, ctx)
    tb <- rank_bounds(B, ctx)
    a_lo <- sum(ta$lo)
    b_lo <- sum(tb$lo)
    if (a_lo > b_lo + sum(tb$width)) {
      return(1L)
    }
    if (b_lo > a_lo + sum(ta$width)) {
      return(-1L)
    }
    count_stat(ctx, "table_undecided")
  }
  t_bits <- ctx$e * log2(max(A, B)) + 1
  if (t_bits * (length(A) + length(B)) <= t_budget) {
    return(cmp_kernels(A, B, ctx))
  }
  cmp_numeric(A, B, ctx)
}
