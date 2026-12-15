# Order test statistics exactly as they are ordered on paper.
#
# Prototype for the problem of 2026-12-14: in a completely randomized
# experiment with n units and m treated, a test statistic is the sum over the
# treated units of (r / (n + 1))^(zeta - 1), r the unit's rank. The common
# factor (n + 1)^-(zeta - 1) changes no comparison, so this file works with
# w(r) = (r / n)^e, e = zeta - 1 = a / q in lowest terms.
#
# The design, in four steps.
#
# 1. A key for every statistic. For a set S of ranks with top rank r1, the
#    key is L(S) = e log(r1 / n) + log(1 + sum_{r in S, r < r1} (r / r1)^e),
#    the log of the sum, computed in ordinary doubles, with a proven bound
#    eps(S) on its error. Because the key is a log, it keeps its relative
#    precision however small the sum is. This is what the stored "60 digits
#    of the largest score" lacked.
#
# 2. Sort the keys with order(). Cut the sorted list wherever every key
#    before the cut is certainly below every key after it (largest upper end
#    so far < smallest lower end from here on). Between pieces the order is
#    proven. A piece with one statistic is done.
#
# 3. A piece with several statistics is settled by settle(): the ranks that
#    all its members share at the top cancel exactly, so they are dropped and
#    the members are keyed again on what is left, relative to the new top.
#    With few treated units and large zeta, this is what separates draws that
#    share their top treated unit.
#
# 4. A piece that the keys cannot split goes to exact_cmp()
#    (whole_number_bounds.R), which drops the ranks two statistics share and
#    decides with whole numbers.
#
# Storage. Each draw keeps its K largest ranks (all of them when K >= m) and
# the state of the random number generator before its chunk of draws, so
# that its full set can be drawn again when settle() or exact_cmp() needs
# it. When m > n/2 the store keeps the control units instead: every
# treated sum is the same total minus the control sum, so the order of the
# treated sums is the reverse of the order of the control sums.

suppressMessages(library(gmp))

# The error bound on a key. Write u = 2^-53 and assume log, log1p, and exp
# accurate to 2 units in the last place. Then term_log() is off by at most
# TERM_ERR u of itself (70u for n <= 10^5, 85u for n <= 10^6, the larger
# figure from the branch r < R/2, where two logs of size up to log n are
# subtracted; 5.5u when r >= R/2). So a term exp(v) is off by at most
# exp(v) (TERM_ERR |v| + 2) u, and the sum of these, pe, is computed with
# the terms. A sum of k numbers added one after another is off by at most
# (k - 1) u times the sum; the terms are added in about sqrt(m) blocks of
# about sqrt(m), so (b + nb) u s bounds that. log1p and the last addition
# add at most 3 u (|L| + |lt|). The key's bound eps is SAFETY times the
# total, which leaves room for a math library 50 times less accurate. A
# larger bound only makes more pieces to settle; it never makes an order
# wrong.
U <- 2^-53
TERM_ERR <- 90
SAFETY <- 50

key_bound <- function(lt, L, s, pe, adds) {
  SAFETY * U * (TERM_ERR * abs(lt) + 3 * (abs(L) + abs(lt)) + (pe + adds * s) / (1 + s) + 1)
}

# Column sums added in blocks of b rows (nb blocks per column).
blocked_colsums <- function(w, b, nb) {
  m <- nrow(w)
  k <- ncol(w)
  if (b * nb > m) {
    w <- rbind(w, matrix(0, b * nb - m, k))
  }
  inner <- colSums(matrix(w, nrow = b))
  colSums(matrix(inner, nrow = nb))
}

# a / q from zeta given with `digits` decimals.
power_fraction <- function(zeta, digits = 2) {
  num <- round((zeta - 1) * 10^digits)
  den <- 10^digits
  g <- as.numeric(gcd(as.bigz(num), as.bigz(den)))
  c(a = num / g, q = den / g)
}

# Smallest prime factor of 1..n, for factoring ranks.
spf_sieve <- function(n) {
  spf <- seq_len(n)
  if (n >= 4) {
    for (p in 2:floor(sqrt(n))) {
      if (spf[p] == p) {
        multiples <- seq.int(p * p, n, by = p)
        unset <- multiples[spf[multiples] == multiples]
        spf[unset] <- p
      }
    }
  }
  spf
}

make_context <- function(n, zeta, digits = 2) {
  aq <- power_fraction(zeta, digits)
  list(n = n, a = unname(aq["a"]), q = unname(aq["q"]),
       e = unname(aq["a"] / aq["q"]),
       spf = spf_sieve(n),
       # Every rank up to n is its own group (k_r determines r) when q is
       # above the largest exponent of a prime in a number up to n.
       singleton = unname(aq["q"]) > floor(log2(n)),
       stats = new.env())
}

count_stat <- function(ctx, name, by = 1) {
  old <- get0(name, envir = ctx$stats, inherits = FALSE, ifnotfound = 0)
  assign(name, old + by, envir = ctx$stats)
}

get_stat <- function(ctx, name) {
  get0(name, envir = ctx$stats, inherits = FALSE, ifnotfound = 0)
}

max_stat <- function(ctx, name, value) {
  if (value > get_stat(ctx, name)) {
    assign(name, value, envir = ctx$stats)
  }
}

# e * log(r / R) for r <= R, accurately: log1p of an exactly computed
# difference when r / R >= 1/2, a difference of logs otherwise.
term_log <- function(r, R, e) {
  near <- r >= R / 2
  out <- numeric(length(r))
  Rn <- rep_len(R, length(r))
  out[near] <- e * log1p((r[near] - Rn[near]) / Rn[near])
  out[!near] <- e * (log(r[!near]) - log(Rn[!near]))
  out
}

# Keys of the residual statistics of many sets at once. Rm is a matrix whose
# columns are ranks sorted from largest to smallest; for column d the
# residual is rows from[d] onward. When the columns hold only the largest
# nrow(Rm) of m_total ranks, each of the m_total - nrow(Rm) ranks not held
# is below the last one held, and the bound on the error grows by their
# largest possible sum.
keys_matrix <- function(Rm, from, e, n, m_total = nrow(Rm), chunk = 2000L) {
  m <- nrow(Rm)
  D <- ncol(Rm)
  b <- max(1L, as.integer(ceiling(sqrt(m))))
  nb <- as.integer(ceiling(m / b))
  L <- numeric(D)
  eps <- numeric(D)
  for (start in seq.int(1L, D, by = chunk)) {
    cols <- start:min(D, start + chunk - 1L)
    X <- Rm[, cols, drop = FALSE]
    f <- from[cols]
    top <- X[cbind(f, seq_along(cols))]
    v <- term_log(as.vector(X), rep(top, each = m), e)
    w <- exp(v)
    # The top itself and the dropped rows contribute nothing to the sum
    # of ratios below the top.
    w[as.vector(row(X)) <= rep(f, each = m)] <- 0
    pe <- colSums(matrix(w * (TERM_ERR * abs(v) + 2), nrow = m))
    dim(w) <- dim(X)
    s <- blocked_colsums(w, b, nb)
    lt <- term_log(top, n, e)
    Lc <- lt + log1p(s)
    L[cols] <- Lc
    eps[cols] <- key_bound(lt, Lc, s, pe, b + nb)
    if (m_total > m) {
      # log(1 + s + tail) - log(1 + s) <= tail / (1 + s).
      tail <- (m_total - m) * exp(term_log(X[m, ], top, e))
      eps[cols] <- eps[cols] + 2 * tail / (1 + s)
    }
  }
  list(L = L, eps = eps)
}

# Key of one set of ranks, plus `count` copies of a term w(extra) when
# extra is given (a bound on terms that are not known).
key_one <- function(ranks, e, n, extra = NULL, count = 0) {
  r <- c(ranks, extra)
  coef <- c(rep(1, length(ranks)), rep(count, length(extra)))
  top <- max(r)
  v <- term_log(r, top, e)
  terms <- coef * exp(v)
  total <- sum(terms)
  pe <- sum(terms * (TERM_ERR * abs(v) + 2))
  lt <- term_log(top, n, e)
  L <- lt + log(total)
  # As key_bound(), with the sum of all length(r) terms off by at most
  # length(r) u total.
  eps <- SAFETY * U * (TERM_ERR * abs(lt) + 3 * (abs(L) + abs(lt)) +
                         (pe + length(r) * total) / total + 1)
  c(L = L, eps = eps)
}

# Sort keys and cut where the order across the cut is proven.
certified_blocks <- function(L, eps) {
  o <- order(L)
  k <- length(o)
  if (k == 1L) {
    return(list(order = o, block = 1L))
  }
  lo <- (L - eps)[o]
  hi <- (L + eps)[o]
  before <- cummax(hi)[-k]
  after <- rev(cummin(rev(lo)))[-1L]
  list(order = o, block = cumsum(c(TRUE, before < after)))
}

source("whole_number_bounds.R")

# ---------------------------------------------------------------------------
# The store of drawn assignments.

# One chunk of draws, made as CMRSS makes them (one sample.int(n, m) per
# draw), returned as ranks sorted from largest to smallest: the treated
# ranks, or the control ranks when flip is TRUE.
draw_chunk <- function(n, m, size, flip) {
  idx <- matrix(replicate(size, sample.int(n, m, replace = FALSE)), nrow = m)
  if (flip) {
    idx <- vapply(seq_len(size), function(j) {
      which(tabulate(idx[, j], nbins = n) == 0L)
    }, integer(n - m))
    idx <- matrix(idx, nrow = n - m)
  }
  k <- nrow(idx)
  matrix(idx[order(rep(seq_len(size), each = k), -idx, method = "radix")], nrow = k)
}

# Draw D assignments and keep, for each, its K largest ranks and its key at
# each zeta in ctxs (computed from the full set while it is at hand).
draw_store <- function(n, m, D, ctxs, K = Inf, chunk_size = 1000L) {
  flip <- m > n / 2
  mm <- if (flip) { n - m } else { m }
  Kk <- as.integer(min(mm, K))
  nchunks <- ceiling(D / chunk_size)
  seeds <- vector("list", nchunks)
  R <- matrix(0L, Kk, D)
  keys <- lapply(ctxs, function(ctx) { list(L = numeric(D), eps = numeric(D)) })
  for (ci in seq_len(nchunks)) {
    first <- (ci - 1L) * chunk_size + 1L
    size <- min(chunk_size, D - first + 1L)
    cols <- first:(first + size - 1L)
    seeds[[ci]] <- get(".Random.seed", envir = globalenv())
    X <- draw_chunk(n, m, size, flip)
    R[, cols] <- X[seq_len(Kk), , drop = FALSE]
    for (h in seq_along(ctxs)) {
      k <- keys_matrix(X, rep(1L, size), ctxs[[h]]$e, n)
      keys[[h]]$L[cols] <- k$L
      keys[[h]]$eps[cols] <- k$eps
    }
  }
  list(n = n, m_treated = m, m = mm, flip = flip, K = Kk, D = D, R = R,
       keys = keys, seeds = seeds, chunk_size = chunk_size,
       cache = new.env(), redraws = new.env(), wanted = new.env())
}

# A store from a matrix of ranks already in hand (every rank kept).
matrix_store <- function(n, Rm, ctxs) {
  keys <- lapply(ctxs, function(ctx) { keys_matrix(Rm, rep(1L, ncol(Rm)), ctx$e, n) })
  list(n = n, m_treated = nrow(Rm), m = nrow(Rm), flip = FALSE, K = nrow(Rm),
       D = ncol(Rm), R = Rm, keys = keys, cache = new.env(), redraws = new.env(),
       wanted = new.env())
}

# Full sets of ranks of draws ids, drawing their chunks again when only the
# K largest are kept. The generator's state is put back afterwards.
full_ranks <- function(store, ids) {
  if (store$K >= store$m) {
    return(store$R[, ids, drop = FALSE])
  }
  keys <- as.character(ids)
  need <- ids[!vapply(keys, exists, logical(1), envir = store$cache, inherits = FALSE)]
  if (length(need)) {
    saved <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    cs <- store$chunk_size
    chunk_of <- (need - 1L) %/% cs + 1L
    for (ci in unique(chunk_of)) {
      assign(".Random.seed", store$seeds[[ci]], envir = globalenv())
      first <- (ci - 1L) * cs + 1L
      size <- min(cs, store$D - first + 1L)
      X <- draw_chunk(store$n, store$m_treated, size, store$flip)
      old <- get0("chunks", envir = store$redraws, inherits = FALSE, ifnotfound = 0)
      assign("chunks", old + 1, envir = store$redraws)
      # Keep the draws asked for, and every other draw of this chunk that
      # order_exact() marked as likely to be asked for (members of pieces),
      # so that a chunk is drawn again once rather than once per member.
      in_chunk <- first:(first + size - 1L)
      # The extra draws are kept only while the cache holds fewer than
      # 2.5e8 ranks (1 GB).
      marked <- get0("v", envir = store$wanted, inherits = FALSE)
      extra <- if (is.null(marked)) { integer(0) } else { in_chunk[marked[in_chunk]] }
      held <- get0("held", envir = store$redraws, inherits = FALSE, ifnotfound = 0)
      if (held + length(extra) * store$m > 2.5e8) {
        extra <- integer(0)
      }
      for (d in unique(c(need[chunk_of == ci], extra))) {
        if (!exists(as.character(d), envir = store$cache, inherits = FALSE)) {
          assign(as.character(d), X[, d - first + 1L], envir = store$cache)
          held <- held + store$m
        }
      }
      assign("held", held, envir = store$redraws)
    }
    if (!is.null(saved)) {
      assign(".Random.seed", saved, envir = globalenv())
    }
  }
  out <- vapply(keys, function(s) { get(s, envir = store$cache) }, integer(store$m))
  matrix(out, nrow = store$m)
}

# ---------------------------------------------------------------------------
# Ordering the draws.

# Binary insertion of each member into a list of tie blocks.
fallback_sort <- function(ids, ctx, store) {
  count_stat(ctx, "fallback_groups")
  count_stat(ctx, "fallback_members", length(ids))
  X <- full_ranks(store, ids)
  blocks <- list(1L)
  for (i in seq_along(ids)[-1L]) {
    lo <- 1L
    hi <- length(blocks)
    placed <- FALSE
    while (lo <= hi) {
      mid <- (lo + hi) %/% 2L
      cc <- exact_cmp(X[, i], X[, blocks[[mid]][1L]], ctx)
      if (cc == 0L) {
        blocks[[mid]] <- c(blocks[[mid]], i)
        placed <- TRUE
        break
      }
      if (cc < 0L) { hi <- mid - 1L } else { lo <- mid + 1L }
    }
    if (!placed) {
      blocks <- append(blocks, list(i), after = lo - 1L)
    }
  }
  lapply(blocks, function(b) { ids[b] })
}

# Settle a piece: its members as a list of tie blocks, smallest first.
settle <- function(ids, ctx, store, depth = 1L, full = FALSE) {
  if (length(ids) == 1L) {
    return(list(ids))
  }
  count_stat(ctx, "settle_calls")
  max_stat(ctx, "max_depth", depth)
  X <- if (full) { full_ranks(store, ids) } else { store$R[, ids, drop = FALSE] }
  truncated <- nrow(X) < store$m
  differs <- rowSums(X != X[, 1L]) > 0
  first <- which(differs)[1L]
  if (is.na(first)) {
    if (truncated) {
      return(settle(ids, ctx, store, depth, full = TRUE))
    }
    count_stat(ctx, "identical_sets", length(ids) - 1L)
    return(list(ids))
  }
  max_stat(ctx, "max_shared_rows", first - 1L)
  k <- keys_matrix(X, rep(first, length(ids)), ctx$e, ctx$n, m_total = store$m)
  b <- certified_blocks(k$L, k$eps)
  nb <- max(b$block)
  if (nb == 1L) {
    if (truncated) {
      return(settle(ids, ctx, store, depth, full = TRUE))
    }
    return(fallback_sort(ids, ctx, store))
  }
  out <- vector("list", 0)
  for (j in seq_len(nb)) {
    sub <- ids[b$order[b$block == j]]
    out <- c(out, settle(sub, ctx, store, depth + 1L, full))
  }
  out
}

# Exact order of the draws at the zeta of ctx (the h-th zeta of the store).
# Returns grp, one whole number per draw, larger exactly when the treated
# sum is larger on paper and equal exactly when the treated sums are equal.
order_exact <- function(store, ctx, h = 1L) {
  D <- store$D
  L <- store$keys[[h]]$L
  eps <- store$keys[[h]]$eps
  t0 <- proc.time()[["elapsed"]]
  b <- certified_blocks(L, eps)
  sizes <- tabulate(b$block)
  starts <- c(1L, cumsum(sizes)[-length(sizes)] + 1L)
  major <- integer(D)
  minor <- integer(D)
  major[b$order] <- b$block
  multi <- which(sizes > 1L)
  # Members of pieces are the draws whose full sets may be needed; when one
  # of their chunks is drawn again, all of them in it are kept.
  marked <- rep(FALSE, D)
  marked[b$order[b$block %in% multi]] <- TRUE
  assign("v", marked, envir = store$wanted)
  assign("pieces_level0", length(multi), envir = ctx$stats)
  assign("draws_in_pieces_level0", sum(sizes[multi]), envir = ctx$stats)
  assign("largest_piece_level0", if (length(multi)) { max(sizes[multi]) } else { 1L }, envir = ctx$stats)
  for (j in multi) {
    pos <- b$order[starts[j]:(starts[j] + sizes[j] - 1L)]
    blocks <- settle(pos, ctx, store)
    for (i in seq_along(blocks)) {
      minor[blocks[[i]]] <- i
    }
  }
  o <- order(major, minor)
  newgrp <- c(TRUE, diff(major[o]) != 0 | diff(minor[o]) != 0)
  grp <- integer(D)
  grp[o] <- cumsum(newgrp)
  # grp orders the stored sums; with control units stored, reverse it.
  if (store$flip) {
    grp <- max(grp) + 1L - grp
  }
  list(grp = grp, seconds = proc.time()[["elapsed"]] - t0)
}

# For each draw, the number of draws at or above it on paper.
counts_at_least <- function(grp) {
  D <- length(grp)
  below <- c(0L, cumsum(tabulate(grp)))
  D - below[grp]
}

# ---------------------------------------------------------------------------
# An observed statistic against the sorted draws.

prepare_queries <- function(store, ord, h = 1L) {
  L <- store$keys[[h]]$L
  eps <- store$keys[[h]]$eps
  # The stored sums' order: grp, reversed back when control units are kept.
  sgrp <- if (store$flip) { max(ord$grp) + 1L - ord$grp } else { ord$grp }
  o <- order(L)
  list(store = store, sgrp = sgrp, L = L, eps = eps, Lsorted = L[o], o = o,
       max_eps = max(eps))
}

# Sign of (stored sum of draw d) - (sum over the set t), using the draw's K
# largest ranks when they settle it and its full set otherwise.
cmp_draw <- function(d, t, store, ctx) {
  if (store$K >= store$m) {
    return(exact_cmp(store$R[, d], t, ctx))
  }
  top <- store$R[, d]
  rK <- top[store$K]
  t_hi <- t[t >= rK]
  A <- setdiff(top, t_hi)
  B <- setdiff(t_hi, top)
  # draw - t = (sum A - sum B) + (draw's unseen part - t's ranks below rK).
  # Both last parts are sums of terms each below w(rK).
  slack <- max(store$m - store$K, length(t) - length(t_hi))
  if (length(A) || length(B)) {
    kA <- if (length(A)) { key_one(A, ctx$e, ctx$n) } else { c(L = -Inf, eps = 0) }
    kB <- if (length(B)) { key_one(B, ctx$e, ctx$n) } else { c(L = -Inf, eps = 0) }
    kAs <- key_one(A, ctx$e, ctx$n, extra = rK, count = slack)
    kBs <- key_one(B, ctx$e, ctx$n, extra = rK, count = slack)
    if (kA[["L"]] - kA[["eps"]] > kBs[["L"]] + kBs[["eps"]]) {
      return(1L)
    }
    if (kB[["L"]] - kB[["eps"]] > kAs[["L"]] + kAs[["eps"]]) {
      return(-1L)
    }
  }
  count_stat(ctx, "query_full_sets")
  exact_cmp(full_ranks(store, d)[, 1L], t, ctx)
}

# Number of draws whose stored sum is at least (strict = FALSE) or above
# (strict = TRUE) the sum over the set t.
count_stored <- function(t, prep, ctx, strict) {
  store <- prep$store
  kt <- key_one(t, ctx$e, ctx$n)
  t_lo <- kt[["L"]] - kt[["eps"]]
  t_hi <- kt[["L"]] + kt[["eps"]]
  D <- length(prep$sgrp)
  first <- findInterval(t_lo - prep$max_eps, prep$Lsorted, left.open = TRUE) + 1L
  last <- findInterval(t_hi + prep$max_eps, prep$Lsorted)
  above <- D - last
  if (last < first) {
    return(above)
  }
  cand <- prep$o[first:last]
  lo <- prep$L[cand] - prep$eps[cand]
  hi <- prep$L[cand] + prep$eps[cand]
  above <- above + sum(lo > t_hi)
  W <- cand[!(lo > t_hi) & !(hi < t_lo)]
  if (!length(W)) {
    return(above)
  }
  # W in exact order; find the first group at or above (or above) t.
  W <- W[order(prep$sgrp[W])]
  g <- unique(prep$sgrp[W])
  rep_of <- W[match(g, prep$sgrp[W])]
  lo_i <- 1L
  hi_i <- length(g)
  while (lo_i <= hi_i) {
    mid <- (lo_i + hi_i) %/% 2L
    cc <- cmp_draw(rep_of[mid], t, store, ctx)
    hit <- if (strict) { cc > 0L } else { cc >= 0L }
    if (hit) { hi_i <- mid - 1L } else { lo_i <- mid + 1L }
  }
  if (lo_i <= length(g)) {
    above <- above + sum(prep$sgrp[W] >= g[lo_i])
  }
  above
}

# Number of draws whose treated sum is at least that of the treated set t.
count_at_least <- function(t, prep, ctx) {
  store <- prep$store
  if (!store$flip) {
    return(count_stored(t, prep, ctx, strict = FALSE))
  }
  # Treated sum >= t's  <=>  control sum <= t's control sum.
  tc <- which(tabulate(t, nbins = store$n) == 0L)
  length(prep$sgrp) - count_stored(tc, prep, ctx, strict = TRUE)
}
