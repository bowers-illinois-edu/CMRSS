# The assignments behind the null statistics of polynomial scores, kept so
# that two statistics can be compared without rounding error later.
#
# The comparisons in exact_compare.R need sets of ranks, not sums. So the
# store keeps, for each assignment, the ranks of one group of units, sorted
# from largest to smallest, and the keys of its sums at every degree
# (exact_keys.R), computed from the full set while it is at hand.
#
# Which group. When more than half the units are treated the store keeps
# the control units. Every treated sum is the sum over all units minus the
# control sum, so the order of the treated sums is the reverse of the order
# of the control sums, and the sets kept are never larger than n / 2.
#
# How much of each set. The store keeps whole sets while they need at most
# exact_store_budget integers in all (100 MB). With 100,000 units, 1,000
# treated, and 10,000 assignments that is 10^7 integers. Beyond the budget
# it keeps the largest K ranks of each set, as many as the budget allows
# and at least 64, together with what it needs to rebuild a whole set when
# a comparison cannot be settled from the top K ranks: the caller's matrix
# of assignments when there is one, or else the state of the random number
# generator before each chunk of draws, from which the chunk is drawn again
# exactly as before. A redraw puts the generator's state back afterwards,
# so the draws that follow are those of CMRSS 0.2.24. At 50,000 treated
# units and 10,000 assignments whole sets would take 2 GB. The transformed
# ranks themselves are never stored: at zeta = 50,000 one of them has
# 250,000 digits.

exact_store_budget <- 2.5e7

#' A new store for D assignments of m treated units among n
#'
#' @param n,m Numbers of units and of treated units.
#' @param D Number of assignments.
#' @param contexts One element of exact_context() for each degree.
#' @param chunk_size Assignments per chunk of draws.
#' @param Z.perm The caller's matrix of assignments, or NULL when CMRSS
#'   draws them.
#' @return An environment, so that the cache of rebuilt sets is shared by
#'   every degree that uses the store.
#' @keywords internal
exact_store_new <- function(n, m, D, contexts, chunk_size, Z.perm = NULL) {
  store <- new.env(parent = emptyenv())
  store$n <- n
  store$m <- m
  store$flip <- m > n / 2
  store$mm <- if (store$flip) { n - m } else { m }
  store$D <- D
  store$K <- if (store$mm * D <= exact_store_budget) {
    store$mm
  } else {
    as.integer(min(store$mm, max(64, exact_store_budget %/% D)))
  }
  store$sets <- matrix(0L, store$K, D)
  # At a whole degree whose scores r^a, added over the kept group, stay
  # below 2^52, R's doubles hold every sum exactly. Then the store keeps
  # the sums themselves in place of keys, and exact_order.R orders them
  # with no comparison of sets. Small whole degrees, such as 2, tie many
  # statistics, and without this every tied piece would need whole sets.
  store$contexts <- lapply(contexts, function(ctx) {
    ctx$in_double <- ctx$q == 1 && ctx$a >= 1 &&
      ctx$a * log2(n) + log2(max(store$mm, 1)) < 52
    ctx
  })
  H <- length(contexts)
  # The keys of exact_keys.R, or the exact sums when in_double is TRUE.
  store$L <- matrix(0, D, H)
  store$eps <- matrix(0, D, H)
  store$chunk_size <- chunk_size
  store$seeds <- list()
  # R does not copy the caller's matrix here. It is kept only when the
  # store cannot hold whole sets.
  store$Z.perm <- if (store$K < store$mm) { Z.perm } else { NULL }
  store$cache <- new.env(parent = emptyenv())
  store$cached <- 0
  store
}

#' Add the sets of a chunk of assignments, starting at column `first`
#'
#' @param store From exact_store_new().
#' @param X A matrix of the kept group's ranks, one column per assignment,
#'   each sorted from largest to smallest.
#' @param first The number of the chunk's first assignment.
#' @param seed The generator's state before the chunk was drawn, or NULL.
#' @keywords internal
exact_store_add <- function(store, X, first, seed = NULL) {
  cols <- first:(first + ncol(X) - 1L)
  for (h in seq_along(store$contexts)) {
    ctx <- store$contexts[[h]]
    # With no units in the kept group, or at degree 1, every statistic is
    # the same, and exact_order.R needs no keys.
    if (store$mm > 0 && ctx$a > 0) {
      if (ctx$in_double) {
        store$L[cols, h] <- colSums(matrix(exact_power_double(X, ctx$a), nrow = nrow(X)))
      } else {
        k <- exact_keys_matrix(X, ctx$e, store$n)
        store$L[cols, h] <- k$L
        store$eps[cols, h] <- k$eps
      }
    }
  }
  if (store$K > 0) {
    # store$sets[, cols] <- ... would copy the whole matrix at every chunk
    # (40 MB at 1,000 treated units and 10,000 draws). Taking the matrix
    # out of the store first leaves it with one owner, and R then changes
    # it in place.
    sets <- store$sets
    store$sets <- NULL
    sets[, cols] <- X[seq_len(store$K), , drop = FALSE]
    store$sets <- sets
  }
  if (!is.null(seed)) {
    store$seeds[[(first - 1L) %/% store$chunk_size + 1L]] <- seed
  }
  invisible(store)
}

#' Whole numbers raised to a whole power, exactly, below 2^53
#'
#' R's `^` calls the C library's pow(), which need not return a whole
#' number exactly. Repeated products of whole numbers below 2^53 are exact.
#'
#' @param x Whole numbers.
#' @param a A whole power, at least 1.
#' @keywords internal
exact_power_double <- function(x, a) {
  x <- as.numeric(x)
  out <- x
  for (i in seq_len(a - 1)) {
    out <- out * x
  }
  out
}

#' The kept group's ranks from drawn treated ranks
#'
#' @param indices A matrix with one column of m treated ranks for each
#'   assignment, as replicate() of sample.int() returns it.
#' @param store From exact_store_new().
#' @return A matrix with one column per assignment, sorted from largest to
#'   smallest.
#' @keywords internal
exact_sets_from_indices <- function(indices, store) {
  indices <- matrix(as.integer(indices), nrow = store$m)
  size <- ncol(indices)
  if (!store$flip) {
    by_column <- order(rep(seq_len(size), each = store$m), -indices, method = "radix")
    return(matrix(indices[by_column], nrow = store$m))
  }
  # The control units of each assignment, a few columns at a time, so that
  # the logical matrix stays near 5e6 entries at 100,000 units.
  X <- matrix(0L, store$mm, size)
  per <- max(1L, as.integer(5e6 %/% store$n))
  for (start in seq.int(1L, size, by = per)) {
    cols <- start:min(size, start + per - 1L)
    control <- matrix(TRUE, nrow = store$n, ncol = length(cols))
    control[cbind(as.vector(indices[, cols, drop = FALSE]),
                  rep(seq_along(cols), each = store$m))] <- FALSE
    rows <- (which(control) - 1L) %% store$n + 1L
    X[, cols] <- matrix(as.integer(rows), nrow = store$mm)[rev(seq_len(store$mm)), , drop = FALSE]
  }
  X
}

#' The kept group's ranks from a matrix of assignments
#'
#' @param Z A matrix of 0s and 1s with one column per assignment and one
#'   row per rank.
#' @param store From exact_store_new().
#' @return As exact_sets_from_indices().
#' @keywords internal
exact_sets_from_matrix <- function(Z, store) {
  n <- store$n
  mm <- store$mm
  size <- ncol(Z)
  X <- matrix(0L, mm, size)
  # A few columns at a time, so that the logical matrix stays near 5e6
  # entries at 100,000 units.
  per <- max(1L, as.integer(5e6 %/% n))
  for (start in seq.int(1L, size, by = per)) {
    cols <- start:min(size, start + per - 1L)
    kept <- if (store$flip) { Z[, cols, drop = FALSE] == 0 } else { Z[, cols, drop = FALSE] == 1 }
    # which() goes down each column in turn, so the rows come out in
    # increasing order within each column.
    rows <- (which(kept) - 1L) %% n + 1L
    X[, cols] <- matrix(as.integer(rows), nrow = mm)[rev(seq_len(mm)), , drop = FALSE]
  }
  X
}

#' Add every column of a matrix of assignments to the store
#'
#' @param store From exact_store_new().
#' @param Z.perm A matrix of 0s and 1s, one column per assignment.
#' @keywords internal
exact_store_fill_matrix <- function(store, Z.perm) {
  if (store$mm == 0) {
    return(invisible(store))
  }
  D <- ncol(Z.perm)
  for (first in seq.int(1L, D, by = store$chunk_size)) {
    cols <- first:min(D, first + store$chunk_size - 1L)
    exact_store_add(store, exact_sets_from_matrix(Z.perm[, cols, drop = FALSE], store), first)
  }
  invisible(store)
}

#' The generator's state before a chunk of draws, created if missing
#'
#' A fresh R session has no state until the first draw, which seeds the
#' generator from the clock. set.seed(NULL) does the same thing now, so
#' that the state before the first chunk can be kept.
#'
#' @keywords internal
exact_rng_state <- function() {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    set.seed(NULL)
  }
  get(".Random.seed", envir = globalenv(), inherits = FALSE)
}

#' Whole sets of the kept group for some assignments
#'
#' @param store From exact_store_new().
#' @param ids Numbers of assignments.
#' @return A matrix with one column per element of ids, sorted from largest
#'   to smallest.
#' @keywords internal
exact_store_full <- function(store, ids) {
  if (store$K >= store$mm) {
    return(store$sets[, ids, drop = FALSE])
  }
  if (!is.null(store$Z.perm)) {
    return(exact_sets_from_matrix(store$Z.perm[, ids, drop = FALSE], store))
  }
  names <- as.character(ids)
  need <- unique(ids[!vapply(names, exists, logical(1), envir = store$cache, inherits = FALSE)])
  if (length(need) > 0) {
    saved <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (is.null(saved)) {
        rm(".Random.seed", envir = globalenv())
      } else {
        assign(".Random.seed", saved, envir = globalenv())
      }
    }, add = TRUE)
    cs <- store$chunk_size
    chunk_of <- (need - 1L) %/% cs + 1L
    for (ci in unique(chunk_of)) {
      assign(".Random.seed", store$seeds[[ci]], envir = globalenv())
      first <- (ci - 1L) * cs + 1L
      size <- min(cs, store$D - first + 1L)
      # The same call as in null_stats_cre(), so the same assignments.
      indices <- replicate(size, sample.int(store$n, store$m, replace = FALSE), simplify = "matrix")
      wanted <- need[chunk_of == ci]
      X <- exact_sets_from_indices(matrix(indices, nrow = store$m)[, wanted - first + 1L, drop = FALSE],
                                   store)
      # The cache keeps rebuilt sets up to the budget, and starts again
      # when it is full.
      if (store$cached + length(X) > exact_store_budget) {
        store$cache <- new.env(parent = emptyenv())
        store$cached <- 0
      }
      for (j in seq_along(wanted)) {
        assign(as.character(wanted[j]), X[, j], envir = store$cache)
      }
      store$cached <- store$cached + length(X)
    }
  }
  out <- lapply(names, function(s) { get0(s, envir = store$cache, inherits = FALSE) })
  # A set dropped when the cache started again is rebuilt alone.
  missing <- which(vapply(out, is.null, logical(1)))
  for (j in missing) {
    out[[j]] <- exact_store_full(store, ids[j])[, 1]
  }
  matrix(unlist(out), nrow = store$mm)
}
