# Rank-score specifications for cmrss(): the default parameter values and
# the nested lists the stratified functions expect. The reasoning behind the
# default is in the section "Choosing s" of ?cmrss.

#' Fewest treated units whose effects could be detected at level alpha
#'
#' The smallest q for which the probability that the q largest outcomes all
#' belong to treated units, under no effect, is at most `alpha`:
#' (m/n)((m - 1)/(n - 1)) ... ((m - q + 1)/(n - q + 1)) <= alpha.
#'
#' @param n Number of units.
#' @param m Number of treated units.
#' @param alpha Level of the test.
#' @return An integer, or `NA` when no q up to m reaches `alpha`.
#' @keywords internal
min_detectable_treated <- function(n, m, alpha = 0.05) {
  probs <- cumprod((m - seq_len(m) + 1) / (n - seq_len(m) + 1))
  q <- which(probs <= alpha)
  if (length(q) == 0) NA_integer_ else q[1]
}

#' Default score parameters for cmrss(), polynomial zeta or Stephenson s
#'
#' Three values: 2, s_max = min(floor(4 m / q_min), floor(n / 2)), and their
#' geometric middle round(sqrt(2 s_max)).
#'
#' @inheritParams min_detectable_treated
#' @return A sorted integer vector of distinct values.
#' @keywords internal
default_score_parameters <- function(n, m, alpha = 0.05) {
  q_min <- min_detectable_treated(n, m, alpha)
  if (is.na(q_min)) {
    stop(sprintf(paste0(
      "With %d treated units of %d, no rank test can reach alpha = %s: even ",
      "the treated units holding all the top ranks is not that unlikely ",
      "under no effect. Supply s yourself only if you accept that."),
      m, n, format(alpha)))
  }
  s_max <- max(2, min(floor(4 * m / q_min), floor(n / 2)))
  sort(unique(c(2, round(sqrt(2 * s_max)), s_max)))
}

#' Stephenson score lists, one per statistic and block
#'
#' An s larger than a block's size is lowered to that size. The score
#' choose(r - 1, n_b - 1) is then 1 for the block's top rank and 0 below it,
#' so the block still counts instead of scoring 0 everywhere.
#'
#' @param s Stephenson parameters.
#' @param nb Block sizes (one value for a completely randomized experiment).
#' @return A list with one element per value of `s`, each a list with one
#'   score specification per block, the form `methods.list.all` takes.
#' @keywords internal
stephenson_methods <- function(s, nb) {
  lapply(s, function(sv) {
    lapply(nb, function(n_b) list(name = "Stephenson", s = min(sv, n_b),
                                  scale = FALSE))
  })
}

#' Polynomial score lists, one per statistic and block
#'
#' A polynomial score (r / (n_b + 1))^(zeta - 1) is never 0, so zeta is used
#' unchanged in every block.
#'
#' @param zeta Polynomial parameters.
#' @inheritParams stephenson_methods
#' @return A list in the form `methods.list.all` takes.
#' @keywords internal
polynomial_methods <- function(zeta, nb) {
  lapply(zeta, function(z) {
    lapply(nb, function(n_b) list(name = "Polynomial", r = z, std = TRUE,
                                  scale = FALSE))
  })
}

# The default values of zeta for polynomial scores.
#
# Jake decided on 2026-12-13 that cmrss() takes, for polynomial scores, the
# rule of the deck he sent to Xinran Li on 2026-12-11, and on 2026-12-14
# how the rule handles rounding, ties at the lowest outcome, and pairs.
# tests/testthat/test-cmrss-default-degrees.R states every part of the
# rule. In short: the values run from a lowest value to a highest value, n / 2
# without strata and the stratum's size with strata. The values are spaced
# so that 2 zeta - 1 grows by one ratio, and there are as few of them as
# keep that ratio at or below 2.24, so that under no effect every value of
# zeta between the lowest and the highest has correlation at least 0.98
# with the statistic at a value in the set. Each value is then rounded to
# two decimals, because CMRSS computes the scores without rounding error
# only for a zeta with at most three decimals (R/exact_compare.R).

# The largest ratio of 2 zeta - 1 between neighboring values (slide 16 of
# the deck): ((1 + sqrt(1 - 0.98^2)) / 0.98)^4 = 2.2406.
default_zeta_ratio <- ((1 + sqrt(1 - 0.98^2)) / 0.98)^4

#' The lowest value of zeta, and how many values a set needs
#'
#' @param highest The highest value of zeta.
#' @param tied_share The share b of the units at the lowest outcome, from
#'   tied_share_at_lowest().
#' @return A list with `lowest`, the lowest value of zeta before rounding,
#'   and `needed`, the number of values the set needs. `needed` is 1 when
#'   the set is the highest value alone.
#' @keywords internal
default_zeta_needs <- function(highest, tied_share) {
  # Slide 7: when a share b of the units share the lowest outcome, the
  # lowest value is (1 + 1 / log(1 / b)) / 2 if that is above 1.01. b = 1
  # makes it infinite.
  lowest <- 1.01
  if (tied_share > 0) {
    lowest <- max(lowest, (1 + 1 / log(1 / tied_share)) / 2)
  }
  # Decision of 2026-12-14: when the lowest value reaches the highest, the
  # set is the highest value alone.
  if (lowest >= highest) {
    return(list(lowest = lowest, needed = 1L))
  }
  # The smallest number of ratios whose common value, the span to the power
  # one over that number, is at most the largest ratio. ceiling() of the
  # quotient of logs can come out one too high when the quotient is a whole
  # number in exact arithmetic, so the guard below takes one fewer ratio
  # when that ratio is still allowed.
  span <- (2 * highest - 1) / (2 * lowest - 1)
  ratios <- max(1L, as.integer(ceiling(log(span) / log(default_zeta_ratio))))
  if (ratios > 1L && span^(1 / (ratios - 1L)) <= default_zeta_ratio) {
    ratios <- ratios - 1L
  }
  list(lowest = lowest, needed = ratios + 1L)
}

#' K values of zeta from a lowest to a highest, rounded to two decimals
#'
#' @param lowest,highest The ends, before rounding.
#' @param K The number of values.
#' @return K values. When the set is the highest value alone, that value is
#'   repeated K times, the team lead's reading (2026-12-14) of Jake's
#'   decision that every stratum has the same number of values.
#' @keywords internal
default_zeta_spaced <- function(lowest, highest, K) {
  # Block sizes come from table() as integers. The values of zeta are
  # doubles in every case, so that a set compares equal however it was made.
  highest <- as.numeric(highest)
  if (lowest >= highest) {
    return(rep(highest, K))
  }
  ratio <- ((2 * highest - 1) / (2 * lowest - 1))^(1 / (K - 1))
  values <- ((2 * lowest - 1) * ratio^(seq_len(K) - 1) + 1) / 2
  values[K] <- highest
  # Jake, 2026-12-14: the values are rounded to two decimals, and the limit
  # of 2.24 applies to the ratio before rounding.
  round(values, 2)
}

#' Default values of zeta for one set of units
#'
#' @param n Number of units.
#' @param highest The highest value of zeta: n / 2 without strata (slide 10
#'   of the deck).
#' @param tied_share The share b of the units at the lowest outcome, from
#'   tied_share_at_lowest().
#' @return The values of zeta, rounded to two decimals.
#' @keywords internal
default_degrees <- function(n, highest = n / 2, tied_share = 0) {
  # Two units are one pair. With one of them treated, every increasing
  # score gives the same test, the sign test, so the set is zeta = 2, as
  # for matched pairs (the team lead's reading, 2026-12-14). n / 2 is then
  # 1, below the lowest value 1.01.
  if (highest < 1.01) {
    return(2)
  }
  needs <- default_zeta_needs(highest, tied_share)
  default_zeta_spaced(needs$lowest, highest, needs$needed)
}

#' Default values of zeta for each stratum
#'
#' @param nb The sizes of the strata.
#' @param tied_share The share b of each stratum's units at that stratum's
#'   lowest outcome, recycled to the length of nb.
#' @return A list with one set of values for each stratum, all of the same
#'   length.
#' @keywords internal
default_degrees_strata <- function(nb, tied_share = 0) {
  tied_share <- rep_len(tied_share, length(nb))
  # Decision of 2026-12-14: when every stratum has 2 units, every set is
  # zeta = 2, because with matched pairs every value gives the sign test.
  # A stratum of 1 unit adds the same amount to every statistic, so it
  # does not change that.
  if (all(nb <= 2)) {
    return(lapply(nb, function(size) { 2 }))
  }
  # Slide 11: with strata first, a stratum's highest value is its size.
  # Slide 19: every stratum has the number of values that the stratum that
  # needs the most has.
  needs <- Map(default_zeta_needs, nb, tied_share)
  K <- max(vapply(needs, function(x) { x$needed }, integer(1)))
  Map(function(size, x) { default_zeta_spaced(x$lowest, size, K) }, nb, needs)
}

#' The share b of the units at the lowest outcome
#'
#' @param y Outcomes of one set of units: the experiment, or one stratum.
#' @return The number of units at the lowest outcome divided by the number
#'   of units, when at least two units share the lowest outcome, and 0
#'   otherwise (decision of 2026-12-14).
#' @keywords internal
tied_share_at_lowest <- function(y) {
  at_lowest <- sum(y == min(y))
  if (at_lowest < 2) {
    return(0)
  }
  at_lowest / length(y)
}

#' Polynomial score lists from one set of values of zeta for each block
#'
#' @param sets A list with one set of values of zeta for each block, all of
#'   the same length.
#' @return A list in the form `methods.list.all` takes: statistic h uses
#'   the h-th value of each block's set.
#' @keywords internal
polynomial_methods_sets <- function(sets) {
  lapply(seq_along(sets[[1]]), function(h) {
    lapply(sets, function(zeta) {
      list(name = "Polynomial", r = zeta[h], std = TRUE, scale = FALSE)
    })
  })
}
