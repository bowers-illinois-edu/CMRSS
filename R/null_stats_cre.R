# Null statistics for several rank scores from one set of assignments, in a
# completely randomized experiment.
#
# Each score takes one of three routes.
#   - Polynomial scores, at any degree of at least 1 with at most three
#     decimals, go to the exact order of R/exact_order.R. The draws are kept
#     as sets of ranks (R/exact_store.R), and two statistics are compared
#     on paper when they are needed.
#   - Stephenson, Wilcoxon, TopCount, and Ramp scores, and scores that a
#     user supplies to pval_cre(), are added as whole numbers
#     (R/whole_sums.R).
#   - Other scores are added as ordinary numbers, and their comparisons
#     keep the tolerance of R/ties.R: a polynomial degree below 1, a
#     Stephenson s above n, and any score when a supplied matrix of
#     assignments has columns with unequal numbers of treated units.
#
# All routes use the same assignments. Without Z.perm they are drawn as
# CMRSS 0.2.24 drew them: one call of sample.int(n, m) for each assignment,
# in chunks of chunk_size, so that a seed gives the same assignments.

#' Null statistics for several rank scores from the same assignments
#'
#' @inheritParams null_dist_multiple
#' @param whole.supplied Whole-number scores from whole_supplied_score(). When
#'   given, methods.list is ignored and the result has one element, for
#'   these scores.
#'
#' @return A list with one element for each score: an object from
#'   \code{exact_null_new()} for a polynomial score, one from
#'   \code{whole_null()} for a score with whole numbers, and a numeric
#'   vector otherwise.
#'
#' @keywords internal
null_stats_cre <- function(n, m, methods.list, nperm = 10^5, Z.perm = NULL,
                           chunk_size = 1000, whole.supplied = NULL) {
  chunk_size <- max(1L, as.integer(chunk_size))
  # The whole numbers stand for the scores only when every assignment has
  # m treated units, and so does the exact order, which ignores std and
  # scale for the same reason. A supplied matrix in which some column has
  # another number keeps ordinary numbers, as before 0.2.24.
  equal_counts <- is.null(Z.perm) || all(colSums(Z.perm) == m)

  if (!is.null(whole.supplied)) {
    H <- 1L
    route <- "whole"
    scores <- list(NULL)
    whole.scores <- list(whole.supplied)
  } else {
    H <- length(methods.list)
    # rank_score() comes first so that a mistake in a method list stops with
    # rank_score()'s message.
    scores <- lapply(methods.list, function(method.list) {
      rank_score(n, method.list)
    })
    route <- vapply(methods.list, function(method.list) {
      cre_score_route(n, method.list, equal_counts)
    }, character(1))
    whole.scores <- lapply(seq_len(H), function(h) {
      if (route[h] != "whole") {
        return(NULL)
      }
      whole_rank_score(n, methods.list[[h]])
    })
    route[route == "whole" & vapply(whole.scores, is.null, logical(1))] <- "double"
  }
  exact <- which(route == "exact")

  # The statistics of one matrix of assignments, for a score added as
  # ordinary or whole numbers.
  from_matrix <- function(h, Z.mat) {
    if (route[h] == "double") {
      return(as.vector(crossprod(scores[[h]], Z.mat)))
    }
    # whole_sums() checks every entry of its matrix and makes copies of the
    # matrix as it does. So a large matrix goes through chunk_size columns
    # at a time: with 233 units and 100,000 assignments, one call for the
    # whole matrix raised peak memory by about 500 MB.
    firsts <- seq.int(1L, ncol(Z.mat), by = chunk_size)
    parts <- lapply(firsts, function(first) {
      columns <- Z.mat[, first:min(first + chunk_size - 1L, ncol(Z.mat)), drop = FALSE]
      # whole_sums() multiplies matrices, which needs doubles, and a user
      # may hand over a matrix of integers or of TRUE and FALSE.
      if (!is.double(columns)) {
        storage.mode(columns) <- "double"
      }
      RIQITE::whole_sums(columns, whole.scores[[h]])
    })
    # For whole numbers c() is RIQITE's method, which joins sets of them.
    do.call(c, parts)
  }
  # Wrap the statistics of score h for the comparisons that follow.
  finish <- function(h, stats) {
    if (route[h] == "exact") {
      return(exact_null_new(store, match(h, exact)))
    }
    if (route[h] == "whole") {
      return(whole_null(stats, whole.scores[[h]]))
    }
    stats
  }

  if (is.null(Z.perm) && !is.finite(nperm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  # With no unit or every unit treated there is one assignment, and
  # sample.int() cannot draw it in the form used below.
  if (is.null(Z.perm) && (m == 0 || m == n)) {
    Z.perm <- matrix(as.numeric(m == n), nrow = n, ncol = nperm)
  }
  D <- if (is.null(Z.perm)) { nperm } else { ncol(Z.perm) }
  store <- NULL
  if (length(exact) > 0) {
    contexts <- lapply(exact, function(h) { exact_context(n, methods.list[[h]]$r) })
    store <- exact_store_new(n, m, D, contexts, chunk_size, Z.perm)
  }

  if (!is.null(Z.perm)) {
    if (!is.null(store)) {
      exact_store_fill_matrix(store, Z.perm)
    }
    return(lapply(seq_len(H), function(h) {
      if (route[h] == "exact") {
        return(finish(h, NULL))
      }
      finish(h, from_matrix(h, Z.perm))
    }))
  }

  # Draw the assignments a chunk at a time, so that the matrix of all of
  # them is never held (0.2.5), and use each chunk for every score. The
  # matrix of 0s and 1s for one chunk is built only for scores added as
  # whole numbers: at 100,000 units it takes 800 MB.
  keep_seeds <- !is.null(store) && store$K < store$mm
  chunks <- lapply(seq_len(H), function(h) { list() })
  for (offset in seq.int(1L, nperm, by = chunk_size)) {
    size <- min(chunk_size, nperm - offset + 1L)
    seed <- if (keep_seeds) { exact_rng_state() } else { NULL }
    indices <- replicate(size, sample.int(n, m, replace = FALSE), simplify = "matrix")
    if (any(route == "whole")) {
      Z.chunk <- matrix(0, nrow = n, ncol = size)
      Z.chunk[cbind(as.vector(indices), rep(seq_len(size), each = m))] <- 1
    }
    for (h in seq_len(H)) {
      if (route[h] == "double") {
        # The same sum, in the same order, as null_dist_multiple() takes.
        stats <- colSums(matrix(scores[[h]][as.vector(indices)], nrow = m))
        chunks[[h]][[length(chunks[[h]]) + 1L]] <- stats
      }
      if (route[h] == "whole") {
        chunks[[h]][[length(chunks[[h]]) + 1L]] <- from_matrix(h, Z.chunk)
      }
    }
    if (!is.null(store)) {
      exact_store_add(store, exact_sets_from_indices(indices, store), offset, seed)
    }
  }
  lapply(seq_len(H), function(h) {
    if (route[h] == "exact") {
      return(finish(h, NULL))
    }
    finish(h, do.call(c, chunks[[h]]))
  })
}

#' Which route a score takes in null_stats_cre()
#'
#' A polynomial degree with more than three decimals stops with an error
#' here, whatever the route, because Jake decided on 2026-12-14 that CMRSS
#' reads every degree in a completely randomized experiment as a decimal
#' with at most three decimals.
#'
#' @param n Number of units.
#' @param method.list A score specification as in \code{\link{rank_score}}.
#' @param equal_counts TRUE when every assignment has the same number of
#'   treated units.
#' @return "exact", "whole", or "double".
#' @keywords internal
cre_score_route <- function(n, method.list, equal_counts) {
  if (identical(method.list$name, "Polynomial")) {
    degree <- method.list$r
    if (!is.numeric(degree) || length(degree) != 1L || !is.finite(degree)) {
      return("double")
    }
    polynomial_fraction(degree)
    if (equal_counts && degree >= 1) {
      return("exact")
    }
    return("double")
  }
  if (!equal_counts) {
    return("double")
  }
  "whole"
}
