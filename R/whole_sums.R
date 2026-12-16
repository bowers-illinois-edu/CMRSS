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
# this file, so that a change in those functions changes one file here. The
# C++ code in src/whole_numbers.cpp reads RIQITE's form directly, so it must
# change if that form does. Only this file calls it.
#
# Polynomial scores, at any degree, take another route (R/exact_order.R),
# because their whole numbers can be too long to keep: at zeta = 50,000 one
# of them has 250,000 digits. Scores that a user supplies through the
# argument `score` of pval_cre() come here as whole numbers too
# (whole_supplied_score()). Null statistics that a user supplies as
# ordinary numbers keep the tolerance of R/ties.R.

#' Whole-number scores for a named rank score
#'
#' @param n Number of units.
#' @param method.list A score specification as in \code{\link{rank_score}}.
#'
#' @return Whole-number scores for ranks 1 to n in RIQITE's form, or
#'   \code{NULL} when the score has no whole-number form here. The scores
#'   order every sum over a fixed number of treated units as
#'   \code{rank_score(n, method.list)} does. Polynomial scores return
#'   \code{NULL}, because they take the route of R/exact_order.R.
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

#' Whole numbers for scores that a user supplies as ordinary numbers
#'
#' Each score is read as the decimal that R prints for it with 15
#' significant digits, so 0.8 is read as 8/10 and not as the binary
#' fraction that R stores, which is slightly above 8/10. Every such decimal
#' is a whole number times a power of 10. Multiplying every score by one
#' power of 10 makes each a whole number, and multiplying every score by one
#' positive number changes no comparison between two sums. The whole
#' numbers are then added without rounding error and compared with no
#' tolerance. With the scores (1:10) / 10, the sums 0.8 + 0.9 and 0.7 + 1
#' are then equal, as they are on paper.
#'
#' RIQITE's whole numbers cannot be negative, so negative scores are raised
#' by the smallest score. That adds m times the same number to every sum of
#' m scores, and it changes no comparison when every assignment has m
#' treated units. A supplied matrix whose columns have unequal numbers of
#' treated units, together with a negative score, keeps the ordinary
#' numbers and the tolerance, as CMRSS 0.2.24 did.
#'
#' @param score The scores, one for each rank.
#' @param equal_counts TRUE when every assignment has the same number of
#'   treated units.
#' @return Whole numbers in RIQITE's form, or NULL when the scores keep the
#'   ordinary route: when a score is missing or infinite, or when a score
#'   is negative and \code{equal_counts} is FALSE.
#' @keywords internal
whole_supplied_score <- function(score, equal_counts) {
  score <- as.numeric(score)
  if (length(score) == 0 || any(!is.finite(score))) {
    return(NULL)
  }
  # Jake, 2026-12-14: supplied scores are read as their 15-significant-digit decimals.
  # sprintf("%.14e") prints the same 15 significant digits as
  # format(x, digits = 15) would round to, in the fixed form d.dddd...e+XX,
  # so each score is its 15 digits, read as a whole number, times
  # 10^(XX - 14).
  printed <- sprintf("%.14e", score)
  negative <- substr(printed, 1, 1) == "-"
  printed <- sub("^-", "", printed)
  digits <- gmp::as.bigz(sub(".", "", sub("e.*$", "", printed), fixed = TRUE))
  digits[negative] <- -digits[negative]
  power <- as.integer(sub("^.*e", "", printed)) - 14L
  # A score of 0 is 0 at any power, so it does not set the common power.
  lowest_power <- if (any(score != 0)) { min(power[score != 0]) } else { 0L }
  power[score == 0] <- lowest_power
  whole <- digits * gmp::as.bigz(10)^(power - lowest_power)
  lowest <- min(whole)
  if (lowest < 0) {
    if (!equal_counts) {
      return(NULL)
    }
    whole <- whole - lowest
  }
  RIQITE::as_whole(whole)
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

#' Sums of several sets of scores over the treated units, without rounding
#'
#' The confidence limits need the observed statistic of every score at
#' thousands of values of c. This C++ code adds the scores at the treated
#' ranks directly, where \code{RIQITE::whole_sums()} multiplies a whole
#' matrix of scores by a column of 0s and 1s for each score.
#'
#' @param ranks The ranks of the treated units, each a different whole number
#'   from 1 to the number of units.
#' @param scores A list of whole-number scores in RIQITE's form, each with
#'   one score for every rank.
#'
#' @return A list with one whole number in RIQITE's form for each element of
#'   \code{scores}, in the same order.
#'
#' @keywords internal
whole_sums_at_ranks <- function(ranks, scores) {
  .Call(C_whole_sums_at_ranks, ranks, scores)
}

#' Share of whole-number null statistics at or above a whole number
#'
#' @param stat.null Null statistics from \code{whole_null()}.
#' @param stat.min One whole number in RIQITE's form.
#'
#' @return The share of the null statistics at least as large as
#'   \code{stat.min}, with equal numbers tied and no others.
#'
#' @details The search is in C++, because finding the confidence limits needs
#'   it tens of thousands of times. \code{whole_share_at_least_r()} does the
#'   same search in R. The tests compare the two, and nothing else calls it.
#'
#' @keywords internal
whole_share_at_least <- function(stat.null, stat.min) {
  # share_at_least() in R/ties.R, which handles ordinary numbers, also
  # returns a count divided by nperm. The combined test compares shares
  # from both functions, and equal counts then give equal shares.
  .Call(C_whole_count_at_least, stat.null$sorted, stat.min) /
    length(stat.null$ascending)
}

#' @rdname whole_share_at_least
#' @keywords internal
whole_share_at_least_r <- function(stat.null, stat.min) {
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
