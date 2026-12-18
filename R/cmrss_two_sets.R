# The two sets of values of zeta that cmrss() uses: one for effects among
# treated units and one for effects among control units.
#
# For effects among control units cmrss() calls the control units treated
# and ranks -y. The units at the lowest -y are the units at the highest y.
# Jake decided on 2026-12-17 that the share b which sets the lowest zeta for
# control units is the share at the highest y, given by the user in
# tied_share_highest, and that tied_share, the share at the lowest y, sets
# the lowest zeta for treated units only. CMRSS 0.3.0 used tied_share for
# both groups. In the simulation behind the decision
# (Memos/xinran_degrees_2026-12/deck/control_ties/report.md in
# combined_stephenson_tests, the private repository of the paper), with 80
# percent of 1,000 units at the lowest y, the test that no control unit had
# a positive effect had power 0.576 with the set from 1.01 and 0.100 with
# the set that 0.3.0 used.

#' The score parameters for one group
#'
#' @param s The argument of cmrss(), or NULL for the default.
#' @param share One share for each block: tied_share for treated units,
#'   tied_share_highest for control units.
#' @param scores,n,m,alpha,nb As in cmrss().
#' @param blocked Whether the experiment has blocks.
#' @return The values that the user gave, or the default for the scores:
#'   a vector, or with polynomial scores and blocks a list with one set for
#'   each block.
#' @keywords internal
cmrss_score_parameters <- function(s, share, scores, n, m, alpha, nb, blocked) {
  if (!is.null(s)) {
    return(s)
  }
  if (scores == "stephenson") {
    return(default_score_parameters(n, m, alpha))
  }
  if (!blocked) {
    return(default_degrees(n, tied_share = share))
  }
  default_degrees_strata(nb, share)
}

#' The rank statistics for one group, as the lower-level functions take them
#'
#' @param s Score parameters from cmrss_score_parameters(). A list holds
#'   one set of values of zeta for each block. A vector is used in every
#'   block.
#' @param scores,nb,blocked As in cmrss_score_parameters().
#' @return One specification per statistic without blocks, and one list of
#'   block specifications per statistic with blocks.
#' @keywords internal
cmrss_methods <- function(s, scores, nb, blocked) {
  if (scores == "stephenson") {
    by_block <- stephenson_methods(s, nb)
  } else if (is.list(s)) {
    by_block <- polynomial_methods_sets(s)
  } else {
    by_block <- polynomial_methods(s, nb)
  }
  # The completely randomized functions take one specification per statistic.
  if (blocked) { by_block } else { lapply(by_block, `[[`, 1) }
}

#' Warn that cmrss() did not use a share that the user gave
#'
#' CMRSS 0.3.0 used tied_share for control units, and its warning offered
#' tied_share to a user who called cmrss() with set = "control". Such a
#' user now gets other limits, so cmrss() says why.
#'
#' @param set The argument of cmrss().
#' @param given_lowest,given_highest Whether the user gave tied_share and
#'   tied_share_highest.
#' @return NULL, invisibly. Called for its warning, which has class
#'   `"cmrss_unused_share_warning"`.
#' @keywords internal
warn_unused_share <- function(set, given_lowest, given_highest) {
  if (set == "control" && given_lowest) {
    msg <- paste(
      "cmrss() did not use tied_share. With set = \"control\" the share of",
      "the units at the highest outcome, tied_share_highest, sets the lowest",
      "value of zeta. tied_share sets it for treated units.")
  } else if (set == "treat" && given_highest) {
    msg <- paste(
      "cmrss() did not use tied_share_highest. With set = \"treat\" the share",
      "of the units at the lowest outcome, tied_share, sets the lowest value",
      "of zeta. tied_share_highest sets it for control units.")
  } else {
    return(invisible(NULL))
  }
  warning(structure(class = c("cmrss_unused_share_warning", "warning", "condition"),
                    list(message = msg, call = sys.call(-1))))
  invisible(NULL)
}
