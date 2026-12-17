# The argument tied_share of cmrss(), and the warning that cmrss() gives
# when the user might want to set it.
#
# Slide 7 of Jake's deck of 2026-12-11 recommends a lowest value of zeta
# above 1.01 when a share b above 38 percent of the units sit at the lowest
# outcome. cmrss() does not take b from the observed outcomes on its own.
# When some unit has an effect, the observed outcomes change with the
# assignment Z, so a b computed from them changes with Z, and so does the
# set of values of zeta. The proof that P(p <= alpha) <= alpha under
# H_{k,c} uses one set at every Z, and
# Memos/cmrss_memos/zeta_from_observed_outcomes_2026-12-14.qmd and
# Memos/cmrss_memos/zeta_proof_search_2026-12-14.qmd have experiments in which
# P(p <= t) was above t with b from the observed outcomes. So the lowest
# value is 1.01 unless the user gives b (Jake, 2026-12-14), and cmrss()
# warns so that the user can decide (Jake, 2026-12-14: "We need to warn the
# user so that they can change their lowest zeta in the presence of such
# ties").
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)

#' The share b that cmrss() uses for each block
#'
#' @param tied_share The argument of cmrss(): NULL, one number from 0 to 1,
#'   or one number for each block, in the order of the levels of the block
#'   factor or with the block labels as names.
#' @param nb The sizes of the blocks, or the number of units without blocks.
#' @param labels The block labels, in the order of nb, or NULL without
#'   blocks.
#' @return One share for each block. NULL gives 0 in every block.
#' @keywords internal
tied_share_for_blocks <- function(tied_share, nb, labels) {
  B <- length(nb)
  if (is.null(tied_share)) {
    return(rep(0, B))
  }
  if (!is.numeric(tied_share) || anyNA(tied_share) ||
      any(tied_share < 0 | tied_share > 1)) {
    stop("tied_share must be a number from 0 to 1, or one such number for each block.")
  }
  if (!(length(tied_share) %in% c(1L, B))) {
    stop(sprintf("tied_share must be one number or one number for each of the %d blocks.", B))
  }
  given_names <- names(tied_share)
  if (!is.null(given_names) && length(tied_share) > 1) {
    if (anyDuplicated(given_names) || !setequal(given_names, labels)) {
      stop("tied_share must have the block labels as its names, each once, or no names.")
    }
    tied_share <- tied_share[labels]
  }
  rep_len(unname(tied_share), B)
}

#' Warn that many units sit at the lowest outcome
#'
#' Called by cmrss() when the user gave neither tied_share nor s and the
#' scores are polynomial. It warns only when the shares in the observed
#' outcomes, given as tied_share, would change the values of zeta: with
#' matched pairs the set is zeta = 2 whatever the shares are.
#'
#' @param y Outcomes.
#' @param groups The block of each unit, or one value for every unit.
#' @param nb,labels As in tied_share_for_blocks().
#' @return The observed shares, invisibly. Called for its warning, which
#'   has class `"cmrss_tied_share_warning"`.
#' @keywords internal
warn_tied_share <- function(y, groups, nb, labels) {
  # Three decimals are enough for the lowest value of zeta, which cmrss()
  # rounds to two, and give the user a short number to copy.
  observed <- round(vapply(split(y, groups), tied_share_at_lowest, numeric(1),
                           USE.NAMES = FALSE), 3)
  blocked <- !is.null(labels)
  sets <- function(b) {
    if (blocked) { default_degrees_strata(nb, b) } else { default_degrees(nb, tied_share = b) }
  }
  recommended <- sets(observed)
  if (identical(recommended, sets(rep(0, length(nb))))) {
    return(invisible(observed))
  }
  # The blocks whose own share raises their lowest value of zeta.
  lowest <- if (blocked) {
    vapply(recommended, function(set) { set[1] }, numeric(1))
  } else {
    recommended[1]
  }
  raised <- which(observed > 0 & lowest > 1.01)
  # A share just above 0.375 can move a middle value of zeta by 0.01 while
  # the lowest still rounds to 1.01. The warning is about the lowest value,
  # so there is nothing to tell the user then.
  if (length(raised) == 0) {
    return(invisible(observed))
  }
  each <- function(x) { vapply(x, format, character(1)) }
  percent <- each(round(100 * observed[raised]))
  if (blocked) {
    what <- sprintf(paste(
      "%s have their block's lowest outcome. cmrss() used values of zeta that",
      "start at 1.01 in every block. For such shares we recommend a lowest",
      "zeta of %s, which had more power in our simulations. To use %s, call",
      "cmrss() with tied_share = c(%s). These shares come from the observed",
      "outcomes."),
      in_words(sprintf("%s percent of the units of block %s", percent, labels[raised])),
      in_words(sprintf("%s in block %s", each(lowest[raised]), labels[raised])),
      if (length(raised) == 1) { "it" } else { "them" },
      paste(sprintf("%s = %s", tied_share_name(labels), each(observed)), collapse = ", "))
  } else {
    what <- sprintf(paste(
      "%s percent of the units have the lowest outcome. cmrss() used values",
      "of zeta that start at 1.01. For such a share we recommend a lowest",
      "zeta of %s, which had more power in our simulations. To use it, call",
      "cmrss() with tied_share = %s. This %s comes from the observed",
      "outcomes."),
      percent, format(lowest), format(observed), format(observed))
  }
  msg <- paste(
    what,
    # The call offered above is itself the case that this sentence is about.
    "With such a tied_share, we have proved",
    "P(p <= alpha) <= alpha only if treatment moves no unit onto or off the",
    "lowest outcome. Otherwise P(p <= alpha) can be above alpha. See the",
    "section 'Choosing s' of ?cmrss.")
  warning(structure(class = c("cmrss_tied_share_warning", "warning", "condition"),
                    list(message = msg, call = sys.call(-1))))
  invisible(observed)
}

# A block label as the name of an element of c(): as it is when it is a
# name that R reads without quotes, and in backquotes otherwise.
tied_share_name <- function(labels) {
  ifelse(make.names(labels) == labels, labels, paste0("`", labels, "`"))
}

# "x", "x and y", or "x, y, and z".
in_words <- function(items) {
  K <- length(items)
  if (K < 3) {
    return(paste(items, collapse = " and "))
  }
  paste0(paste(items[-K], collapse = ", "), ", and ", items[K])
}
