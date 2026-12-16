# The order of the null statistics of a polynomial score on paper, and the
# share of them at least as large as an observed statistic.
#
# A p-value is the share of null statistics at least as large as the
# observed one, and the combined test needs, for each null statistic, the
# share at least as large as itself. Both need the order of the statistics
# on paper, ties included. The order is found once for a set of draws and
# kept, because the interval functions ask for thousands of p-values
# against one set of draws.
#
# The order comes in three steps.
#   1. The keys of exact_keys.R sort the statistics, and the sorted list is
#      cut wherever every key before the cut is certainly below every key
#      after it. Most pieces then hold one statistic.
#   2. In a piece with several statistics, the ranks that all of them hold
#      at the top cancel exactly. They are dropped, and the rest are keyed
#      again relative to their new top rank (the numerical analyst's
#      prototype). With few treated units and a large degree this
#      separates draws that share their top treated unit. The step repeats
#      on each smaller piece.
#   3. What the keys still cannot split is sorted by binary insertion with
#      the comparison of exact_compare.R, which also finds statistics that
#      are equal on paper.
# The result is grp, one whole number for each draw, ordered as the sums of
# the kept group are ordered on paper and equal exactly when those sums are
# equal. Every pair of neighbors in this order was settled by a proven key
# bound or by whole-number arithmetic, so the whole list is in order.
#
# An observed statistic is placed in the order by its key. The draws whose
# keys cannot be told from its key are few, and they are compared with it by
# the comparison of exact_compare.R, by halving when there are many.

#' Null statistics of one polynomial score, for exact comparisons
#'
#' @param store From exact_store_new(), filled.
#' @param h Which of the store's degrees.
#' @return An environment of class "cmrss_exact_null". The order of the
#'   draws (grp) is found when it is first needed and then kept.
#' @keywords internal
exact_null_new <- function(store, h) {
  x <- new.env(parent = emptyenv())
  x$store <- store
  x$h <- h
  x$ctx <- store$contexts[[h]]
  x$D <- store$D
  # With no unit in the kept group, or at degree 1 where every score is 1,
  # every statistic is the same.
  x$all_equal <- store$mm == 0 || x$ctx$a == 0
  # TRUE when L holds the exact sums (exact_store.R).
  x$in_double <- isTRUE(x$ctx$in_double)
  x$L <- store$L[, h]
  x$eps <- store$eps[, h]
  x$o <- order(x$L)
  x$Lsorted <- x$L[x$o]
  x$max_eps <- if (x$D > 0) { max(x$eps) } else { 0 }
  x$grp <- NULL
  class(x) <- "cmrss_exact_null"
  x
}

#' TRUE for null statistics kept for exact comparisons
#'
#' @param x Null statistics.
#' @keywords internal
is_exact_null <- function(x) {
  inherits(x, "cmrss_exact_null")
}

#' The order of the draws on paper
#'
#' @param x From exact_null_new().
#' @return grp, as described at the top of this file.
#' @keywords internal
exact_null_order <- function(x) {
  if (!is.null(x$grp)) {
    return(x$grp)
  }
  D <- x$D
  if (x$all_equal) {
    x$grp <- rep(1L, D)
    return(x$grp)
  }
  if (x$in_double) {
    x$grp <- match(x$L, x$Lsorted[!duplicated(x$Lsorted)])
    return(x$grp)
  }
  b <- exact_certified_blocks(x$L, x$eps)
  sizes <- tabulate(b$block)
  starts <- cumsum(c(1L, sizes))[seq_along(sizes)]
  major <- integer(D)
  minor <- integer(D)
  major[b$order] <- b$block
  for (j in which(sizes > 1L)) {
    members <- b$order[starts[j]:(starts[j] + sizes[j] - 1L)]
    tied <- exact_settle(members, x)
    for (i in seq_along(tied)) {
      minor[tied[[i]]] <- i
    }
  }
  o <- order(major, minor)
  new_value <- c(TRUE, diff(major[o]) != 0 | diff(minor[o]) != 0)
  grp <- integer(D)
  grp[o] <- cumsum(new_value)
  x$grp <- grp
  grp
}

#' Order a piece of draws whose keys overlap
#'
#' @param ids Draws.
#' @param x From exact_null_new().
#' @param full TRUE to use whole sets even when the store keeps only the
#'   top ranks.
#' @return A list of sets of draws equal on paper, from smallest to largest.
#' @keywords internal
exact_settle <- function(ids, x, full = FALSE) {
  if (length(ids) == 1L) {
    return(list(ids))
  }
  store <- x$store
  X <- if (full) { exact_store_full(store, ids) } else { store$sets[, ids, drop = FALSE] }
  truncated <- nrow(X) < store$mm
  differs <- rowSums(X != X[, 1L]) > 0
  first <- which(differs)[1L]
  if (is.na(first)) {
    if (truncated) {
      return(exact_settle(ids, x, full = TRUE))
    }
    # The same set of ranks: equal statistics.
    return(list(ids))
  }
  k <- exact_keys_matrix(X, x$ctx$e, store$n, from = rep(first, length(ids)),
                         m_total = store$mm)
  b <- exact_certified_blocks(k$L, k$eps)
  if (max(b$block) == 1L) {
    if (truncated) {
      return(exact_settle(ids, x, full = TRUE))
    }
    return(exact_insertion(ids, X, x$ctx))
  }
  out <- list()
  for (j in seq_len(max(b$block))) {
    out <- c(out, exact_settle(ids[b$order[b$block == j]], x, full))
  }
  out
}

#' Sort draws by binary insertion with the comparison on paper
#'
#' @param ids Draws.
#' @param X Their whole sets, one column each.
#' @param ctx From exact_context().
#' @return As exact_settle().
#' @keywords internal
exact_insertion <- function(ids, X, ctx) {
  # Each group is a set of positions in ids with equal statistics, and the
  # list of groups runs from smallest to largest. A new draw is compared
  # with one member of a group at a time, so draws equal to a group join it
  # after one comparison.
  groups <- list(1L)
  for (i in seq_along(ids)[-1L]) {
    lo <- 1L
    hi <- length(groups)
    placed <- FALSE
    while (lo <= hi) {
      mid <- (lo + hi) %/% 2L
      s <- exact_sign(X[, i], X[, groups[[mid]][1L]], ctx)
      if (s == 0L) {
        groups[[mid]] <- c(groups[[mid]], i)
        placed <- TRUE
        break
      }
      if (s < 0L) {
        hi <- mid - 1L
      } else {
        lo <- mid + 1L
      }
    }
    if (!placed) {
      groups <- append(groups, list(i), after = lo - 1L)
    }
  }
  lapply(groups, function(g) { ids[g] })
}
