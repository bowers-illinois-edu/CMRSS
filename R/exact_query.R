# Comparisons of the null statistics of a polynomial score with an
# observed statistic, and the shares the p-values need. The order of the
# null statistics comes from exact_order.R, whose top states the method.

#' Sign of a draw's sum minus the sum over a set, both of the kept group
#'
#' @param x From exact_null_new().
#' @param d A draw.
#' @param S A set of ranks of the kept group.
#' @return -1, 0, or 1.
#' @keywords internal
exact_compare_draw <- function(x, d, S) {
  store <- x$store
  ctx <- x$ctx
  if (store$K >= store$mm) {
    return(exact_sign(store$sets[, d], S, ctx))
  }
  # Only the draw's top K ranks are kept, all of them at least rK. Split
  # both sums at rK: above it the ranks are known, and below it each sum
  # has at most `slack` terms, each below the term of rK.
  top <- store$sets[, d]
  rK <- top[store$K]
  S_high <- S[S >= rK]
  A <- top[!(top %in% S_high)]
  B <- S_high[!(S_high %in% top)]
  slack <- max(store$mm - store$K, length(S) - length(S_high))
  if (length(A) > 0 || length(B) > 0) {
    none <- c(L = -Inf, eps = 0)
    kA <- if (length(A) > 0) { exact_key_one(A, ctx$e, ctx$n) } else { none }
    kB <- if (length(B) > 0) { exact_key_one(B, ctx$e, ctx$n) } else { none }
    kA_plus <- exact_key_one(A, ctx$e, ctx$n, extra = rK, count = slack)
    kB_plus <- exact_key_one(B, ctx$e, ctx$n, extra = rK, count = slack)
    if (kA[["L"]] - kA[["eps"]] > kB_plus[["L"]] + kB_plus[["eps"]]) {
      return(1L)
    }
    if (kB[["L"]] - kB[["eps"]] > kA_plus[["L"]] + kA_plus[["eps"]]) {
      return(-1L)
    }
  }
  exact_sign(exact_store_full(store, d)[, 1L], S, ctx)
}

#' How many draws have a kept-group sum at least (or above) that of a set
#'
#' @param x From exact_null_new().
#' @param S A set of ranks of the kept group.
#' @param strict FALSE to count sums at least as large, TRUE for larger.
#' @keywords internal
exact_count_kept <- function(x, S, strict) {
  ctx <- x$ctx
  if (x$in_double) {
    # The exact sums: count those above S's sum, or at least as large.
    total <- sum(exact_power_double(S, ctx$a))
    return(x$D - findInterval(total, x$Lsorted, left.open = !strict))
  }
  key <- exact_key_one(S, ctx$e, ctx$n)
  t_lo <- key[["L"]] - key[["eps"]]
  t_hi <- key[["L"]] + key[["eps"]]
  # Draws whose key is below t_lo - max_eps are certainly below S, and
  # draws whose key is above t_hi + max_eps are certainly above it.
  first <- findInterval(t_lo - x$max_eps, x$Lsorted, left.open = TRUE) + 1L
  last <- findInterval(t_hi + x$max_eps, x$Lsorted)
  above <- x$D - last
  if (last < first) {
    return(above)
  }
  near <- x$o[first:last]
  lo <- x$L[near] - x$eps[near]
  hi <- x$L[near] + x$eps[near]
  above <- above + sum(lo > t_hi)
  W <- near[!(lo > t_hi) & !(hi < t_lo)]
  if (length(W) == 0) {
    return(above)
  }
  counts <- function(s) {
    if (strict) {
      return(s > 0L)
    }
    s >= 0L
  }
  # A few undecided draws are compared one by one, which spares a single
  # p-value the work of ordering every draw.
  if (is.null(x$grp) && length(W) <= 32) {
    s <- vapply(W, function(d) { exact_compare_draw(x, d, S) }, integer(1))
    return(above + sum(counts(s)))
  }
  grp <- exact_null_order(x)
  W <- W[order(grp[W])]
  g <- unique(grp[W])
  representative <- W[match(g, grp[W])]
  # Find the first group, in increasing order, whose sum counts, by halving.
  lo_i <- 1L
  hi_i <- length(g)
  while (lo_i <= hi_i) {
    mid <- (lo_i + hi_i) %/% 2L
    if (counts(exact_compare_draw(x, representative[mid], S))) {
      hi_i <- mid - 1L
    } else {
      lo_i <- mid + 1L
    }
  }
  if (lo_i <= length(g)) {
    above <- above + sum(grp[W] >= g[lo_i])
  }
  above
}

#' Share of the null statistics at least as large as an observed one
#'
#' @param x From exact_null_new().
#' @param treated The ranks of the treated units under the hypothesis.
#' @return A count divided by the number of draws, as
#'   whole_share_at_least() and share_at_least() return, so that equal
#'   counts give equal shares in the combined test.
#' @keywords internal
exact_share_at_least <- function(x, treated) {
  D <- x$D
  if (x$all_equal) {
    return(D / D)
  }
  store <- x$store
  if (!store$flip) {
    count <- exact_count_kept(x, sort(treated, decreasing = TRUE), strict = FALSE)
  } else {
    # A treated sum is at least the observed one exactly when its control
    # sum is at most the observed control sum.
    control <- rev(which(!(seq_len(store$n) %in% treated)))
    count <- D - exact_count_kept(x, control, strict = TRUE)
  }
  count / D
}

#' For each draw, the share of draws at least as large on paper
#'
#' @param x From exact_null_new().
#' @return Shares in the order of the draws.
#' @keywords internal
exact_tail_shares <- function(x) {
  grp <- exact_null_order(x)
  D <- x$D
  # up_to[g] is the number of draws whose group is at most g.
  up_to <- cumsum(tabulate(grp))
  if (!x$store$flip) {
    below <- c(0L, up_to)[grp]
    return((D - below) / D)
  }
  up_to[grp] / D
}
