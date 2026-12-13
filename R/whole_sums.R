# Rank sums of whole-number scores in completely randomized experiments,
# added and compared without rounding.
#
# A test statistic here is the sum of the rank scores of the treated units.
# A null statistic is the test statistic of one assignment that CMRSS draws
# or the user lists. The p-value is the share of null statistics at least as
# large as the observed statistic. This file exists because sums of ordinary
# numbers (doubles) cannot always say which of two statistics is the larger.
# Through 0.2.20 two sums that were equal on paper could
# differ in their last digit, and the p-value was too small. From 0.2.21 two
# sums within 1e-9 of each other counted as equal (R/ties.R), and then two
# sums that truly differ could count as equal, and the p-value was too
# large: with 60 units, Stephenson s = 10, and the units of ranks 11 and 60
# treated, CMRSS returned 75/1770 where adding the scores without rounding
# gives 65/1770 (tests/testthat/test-whole-number-cre.R).
#
# Every score that CMRSS builds from a specification such as
# list(name = "Stephenson", s = 10) is a whole number divided by one
# positive number, and with scale = TRUE also shifted by one number. Every
# assignment has the same number of treated units, so neither step changes
# which sums of scores are at least as large as another. So the functions
# here add the whole numbers themselves, and the comparison needs no
# tolerance.
#
# The arithmetic is RIQITE's. RIQITE keeps a whole number of any size in
# several doubles, and "RIQITE's form" below means whole numbers kept that
# way. Every call that CMRSS makes to RIQITE's whole-number functions is in
# this file, so that a change in those functions changes one file here.
#
# Two cases keep ordinary numbers and the tolerance of R/ties.R: scores or
# null statistics that a user supplies as ordinary numbers, and scores with
# no whole-number form (a polynomial degree such as 2.5).

#' Whole-number scores for a named rank score
#'
#' @param n Number of units.
#' @param method.list A score specification as in \code{\link{rank_score}}.
#'
#' @return Whole-number scores for ranks 1 to n in RIQITE's form, or
#'   \code{NULL} when the score has no whole-number form. The scores order
#'   every sum over a fixed number of treated units as
#'   \code{rank_score(n, method.list)} does.
#'
#' @keywords internal
whole_rank_score <- function(n, method.list) {
  is_whole_number <- function(x) {
    is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x)
  }
  name <- method.list$name
  if (is.null(name)) {
    return(NULL)
  }
  if (name == "Wilcoxon") {
    return(RIQITE::whole_scores(n, list(name = "Wilcoxon")))
  }
  if (name == "Stephenson") {
    s <- method.list$s
    # With s above n every score is 0, and rank_score() divides 0 by 0.
    # That case keeps the ordinary route so that it behaves as before.
    if (!is_whole_number(s) || s < 1 || s > n) {
      return(NULL)
    }
    return(RIQITE::whole_scores(n, list(name = "Stephenson", s = s)))
  }
  if (name == "Polynomial") {
    # (rank / (n + 1))^(r - 1) and rank^(r - 1) differ by one positive
    # factor, so std = TRUE and std = FALSE have the same whole numbers.
    degree <- method.list$r
    if (!is_whole_number(degree) || degree < 1) {
      return(NULL)
    }
    return(RIQITE::whole_power(seq_len(n), degree - 1))
  }
  if (name == "TopCount") {
    return(RIQITE::as_whole(as.numeric(seq_len(n) > n - method.list$j)))
  }
  if (name == "Ramp") {
    # Ramp scores are 1/j, ..., j/j over the top j ranks. Times j they are
    # 1, ..., j.
    return(RIQITE::as_whole(pmax(0, seq_len(n) - n + method.list$j)))
  }
  NULL
}

#' Null statistics for several rank scores from the same assignments
#'
#' The null statistics of each score, added without rounding where the
#' score has whole numbers and as in \code{\link{null_dist_multiple}}
#' where it does not. Without \code{Z.perm} the assignments are drawn as
#' \code{null_dist_multiple()} draws them, one call of
#' \code{sample.int(n, m)} for each assignment in chunks of
#' \code{chunk_size}, so a seed gives the same assignments as before 0.2.24.
#'
#' @inheritParams null_dist_multiple
#'
#' @return A list with one element for each score. For a score with whole
#'   numbers the element comes from \code{whole_null()}. For a score with no
#'   whole-number form it is a numeric vector.
#'
#' @keywords internal
null_stats_cre <- function(n, m, methods.list, nperm = 10^5, Z.perm = NULL,
                           chunk_size = 1000) {
  # rank_score() comes first so that a mistake in a method list stops with
  # rank_score()'s message.
  scores <- lapply(methods.list, function(method.list) {
    rank_score(n, method.list)
  })
  whole.scores <- lapply(methods.list, function(method.list) {
    whole_rank_score(n, method.list)
  })

  # The whole numbers give the same test as the scores only when every
  # assignment has m treated units. A supplied matrix in which some column
  # has another number keeps ordinary numbers, as before 0.2.24.
  if (!is.null(Z.perm) && any(colSums(Z.perm) != m)) {
    whole.scores <- lapply(methods.list, function(method.list) { NULL })
  }

  # The statistics of one matrix of assignments, for score h.
  from_matrix <- function(h, Z.mat) {
    if (is.null(whole.scores[[h]])) {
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
  H <- length(methods.list)
  chunk_size <- max(1L, as.integer(chunk_size))

  if (is.null(Z.perm) && !is.finite(nperm)) {
    Z.perm <- assign_CRE(n, m, nperm)
  }
  # With no unit or every unit treated there is one assignment, and
  # sample.int() cannot draw it in the form used below.
  if (is.null(Z.perm) && (m == 0 || m == n)) {
    Z.perm <- matrix(as.numeric(m == n), nrow = n, ncol = nperm)
  }
  # Wrap the statistics of score h for the comparisons that follow.
  finish <- function(h, stats) {
    if (is.null(whole.scores[[h]])) {
      return(stats)
    }
    whole_null(stats, whole.scores[[h]])
  }
  if (!is.null(Z.perm)) {
    return(lapply(seq_len(H), function(h) { finish(h, from_matrix(h, Z.perm)) }))
  }

  # Draw the assignments a chunk at a time, so that the matrix of all of
  # them is never held (0.2.5), and use each chunk for every score.
  chunks <- lapply(seq_len(H), function(h) { list() })
  for (offset in seq.int(1L, nperm, by = chunk_size)) {
    size <- min(chunk_size, nperm - offset + 1L)
    indices <- replicate(size, sample.int(n, m, replace = FALSE), simplify = "matrix")
    Z.chunk <- matrix(0, nrow = n, ncol = size)
    Z.chunk[cbind(as.vector(indices), rep(seq_len(size), each = m))] <- 1
    for (h in seq_len(H)) {
      if (is.null(whole.scores[[h]])) {
        # The same sum, in the same order, as null_dist_multiple() takes.
        stats <- colSums(matrix(scores[[h]][as.vector(indices)], nrow = m))
      } else {
        stats <- from_matrix(h, Z.chunk)
      }
      chunks[[h]][[length(chunks[[h]]) + 1L]] <- stats
    }
  }
  lapply(seq_len(H), function(h) { finish(h, do.call(c, chunks[[h]])) })
}

#' Whole-number null statistics, kept with what later comparisons need
#'
#' An interval function asks for the p-value at thousands of values of c
#' against one set of null statistics. So the null statistics are sorted
#' once here, and the scores they were added from are kept, and neither is
#' computed again for each p-value.
#'
#' @param stats Whole-number null statistics in RIQITE's form, one for each
#'   assignment.
#' @param whole.scores The whole-number scores they were added from.
#'
#' @return A list of class \code{"cmrss_whole_null"} with the statistics in
#'   the order of the assignments (\code{stats}), the permutation that sorts
#'   them from smallest to largest (\code{ascending}), the sorted statistics
#'   (\code{sorted}), and the scores (\code{scores}).
#'
#' @keywords internal
whole_null <- function(stats, whole.scores) {
  ascending <- RIQITE::whole_order(stats)
  structure(list(stats = stats, ascending = ascending,
                 sorted = stats[ascending], scores = whole.scores),
            class = "cmrss_whole_null")
}

#' Ranks of the treated units under the hypothesis
#'
#' The ranks that give the smallest rank sum when at most n - k units may
#' have effects above c: every treated outcome is lowered by c, and the
#' min(m, n - k) treated units with the largest outcomes, which may have any
#' effect, are lowered without limit and so take the lowest ranks.
#'
#' @inheritParams min_stat
#'
#' @return The ranks of the treated units, in the order of the units.
#'
#' @keywords internal
treated_ranks_under_hypothesis <- function(Z, Y, k, c, ind.sort.treat = NULL) {
  n <- length(Y)
  m <- sum(Z)
  if (is.null(ind.sort.treat)) {
    ind.sort.treat <- sort_treat(Y, Z)
  }
  xi <- rep(c, n)
  if (k < n) {
    xi[ind.sort.treat[(m + 1 - min(m, n - k)):m]] <- Inf
  }
  rank(Y - Z * xi, ties.method = "first")[Z == 1]
}

#' Smallest test statistic under the hypothesis, without rounding
#'
#' @inheritParams min_stat
#' @param whole.scores Whole-number scores from \code{whole_rank_score()}.
#'
#' @return One whole number in RIQITE's form.
#'
#' @keywords internal
whole_min_stat <- function(Z, Y, k, c, whole.scores, ind.sort.treat = NULL) {
  # The observed statistic goes through whole_sums() as every null
  # statistic does, with a one-column assignment whose rows are ranks.
  treated <- numeric(length(Y))
  treated[treated_ranks_under_hypothesis(Z, Y, k, c, ind.sort.treat)] <- 1
  RIQITE::whole_sums(matrix(treated, ncol = 1), whole.scores)
}

#' TRUE for null statistics kept as whole numbers
#'
#' @param x Null statistics: an object from \code{whole_null()} or a
#'   numeric vector.
#' @keywords internal
is_whole_null <- function(x) {
  inherits(x, "cmrss_whole_null")
}

#' Share of whole-number null statistics at or above a whole number
#'
#' @param stat.null Null statistics from \code{whole_null()}.
#' @param stat.min One whole number in RIQITE's form.
#'
#' @return The share of the null statistics at least as large as
#'   \code{stat.min}, with equal numbers tied and no others.
#'
#' @keywords internal
whole_share_at_least <- function(stat.null, stat.min) {
  nperm <- length(stat.null$ascending)
  # Find how many sorted statistics are below stat.min by halving the
  # range that can hold the answer. That takes about log2(nperm)
  # comparisons of two whole numbers, where comparing stat.min with every
  # statistic takes nperm of them. Throughout, the first `below` sorted
  # statistics are known to be smaller than stat.min, and the statistics
  # after position `upper` are known to be at least as large.
  below <- 0
  upper <- nperm
  while (below < upper) {
    middle <- (below + upper) %/% 2 + 1
    if (RIQITE::whole_compare(stat.null$sorted[middle], stat.min) < 0) {
      below <- middle
    } else {
      upper <- middle - 1
    }
  }
  # share_at_least() in R/ties.R, which handles ordinary numbers, also
  # returns a count divided by nperm. The combined test compares shares
  # from both functions, and equal counts then give equal shares.
  (nperm - below) / nperm
}

#' For each null statistic, the share of null statistics at or above it
#'
#' @param stat.null Null statistics from \code{whole_null()}.
#'
#' @return A numeric vector with one share for each statistic, in the order
#'   of the assignments.
#'
#' @keywords internal
whole_tail_shares <- function(stat.null) {
  ascending <- stat.null$ascending
  nperm <- length(ascending)
  sorted <- stat.null$sorted
  # A sorted statistic starts a new run of equal values when it differs
  # from the one before it. The statistics below it are those before its
  # run starts.
  starts.run <- rep(TRUE, nperm)
  if (nperm > 1) {
    starts.run[-1] <- RIQITE::whole_compare(sorted[-1], sorted[-nperm]) != 0
  }
  run.start <- which(starts.run)[cumsum(starts.run)]
  shares <- numeric(nperm)
  shares[ascending] <- (nperm - (run.start - 1)) / nperm
  shares
}
