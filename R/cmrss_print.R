#' Print a cmrss result
#'
#' Reports how many of the sorted effects have a lower confidence bound above
#' `c`: if the bound for the k-th smallest of N effects is above c, so are
#' the bounds for the k-th through N-th, and at least N - k + 1 units have
#' effects above c.
#'
#' @param x An object returned by [cmrss()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @export
print.cmrss <- function(x, ...) {
  group <- switch(x$set, treat = "treated", control = "control", all = "")
  size <- nrow(x$bounds)
  n_above <- sum(x$bounds$lower > x$c)
  cat(sprintf("cmrss: %s experiment, %d units, %d treated\n",
              if (x$blocked) "block-randomized" else "completely randomized",
              x$n, x$m))
  if (x$scores == "stephenson") {
    # Both groups get the same parameters. With set = "control" they are
    # in s_control.
    used <- if (is.null(x$s)) { x$s_control } else { x$s }
    cat(sprintf("Stephenson scores with parameters %s; %d simulated assignments\n",
                paste(used, collapse = ", "), x$nperm))
  } else {
    cat(cmrss_zeta_lines_groups(x), sep = "\n")
    cat(sprintf("%d simulated assignments\n", x$nperm))
  }
  # Naming the outcome matters when it is -y: the count is then of units
  # whose effect on y is below -c.
  cat(sprintf(paste0("With %s percent confidence, at least %d of %d %s",
                     "units have effects on %s above %s.\n"),
              format(100 * (1 - x$alpha)), n_above, size,
              if (nzchar(group)) paste0(group, " ") else "", x$outcome,
              format(x$c)))
  if (!is.null(x$test)) {
    cat(sprintf(paste0("Test that effect number k = %d, counting up from ",
                       "the smallest of the %d %seffects, is at most %s: ",
                       "p = %s\n"),
                x$test$k, size, if (nzchar(group)) paste0(group, " ") else "",
                format(x$test$c), format(signif(x$test$p.value, 3))))
  }
  invisible(x)
}

#' The lines of print.cmrss() that report the values of zeta
#'
#' Jake decided on 2026-12-14 that print() says "values of zeta", keeps one
#' line when every block's set runs from 1.01 to the block's size, and adds
#' one line, with the range and the reason, for each block that differs.
#' The team lead read the decision as one summary line that ends with
#' ", except:" and then those lines.
#'
#' @param x An object returned by [cmrss()] with polynomial scores.
#' @param s The values of zeta to report: those for treated units, `x$s`,
#'   or those for control units, `x$s_control`.
#' @param share The share that the user gave for those values, one for each
#'   block: `x$tied_share` or `x$tied_share_highest`.
#' @param argument The name of the argument that holds `share`.
#' @return A character vector, one element per line.
#' @keywords internal
cmrss_zeta_lines <- function(x, s = x$s, share = x$tied_share,
                             argument = "tied_share") {
  if (!is.list(s)) {
    # One set for the experiment, or a set given by the user for every block.
    where <- if (x$blocked) { " in every block" } else { "" }
    if (length(s) == 1) {
      line <- sprintf("Polynomial scores with zeta = %s%s", format(s), where)
    } else {
      line <- sprintf("Polynomial scores with %d values of zeta from %s to %s%s: %s",
                      length(s), format(s[1]), format(s[length(s)]), where,
                      paste(s, collapse = ", "))
    }
    # Without blocks the default starts above 1.01, or is one value, when
    # the user gave a tied_share above 0.375.
    b <- share
    raised <- !x$blocked && isTRUE(x$default_s) && length(b) == 1 && b > 0 && s[1] != 1.01
    if (raised) {
      what <- if (length(s) == 1) { "one value" } else { "the lowest value above 1.01" }
      line <- c(line, paste0("  ", what, ", because ", zeta_tie_reason(b, argument)))
    }
    return(line)
  }
  sizes <- x$block_sizes
  if (all(sizes <= 2)) {
    return(paste("Polynomial scores with zeta = 2 in every block: with matched pairs",
                 "every value of zeta gives the sign test"))
  }
  K <- length(s[[1]])
  standard <- vapply(seq_along(s), function(b) {
    s[[b]][1] == 1.01 && s[[b]][K] == sizes[b]
  }, logical(1))
  line <- sprintf(paste("Polynomial scores with %d %s of zeta in each block, from 1.01",
                        "to the size of the block"),
                  K, if (K == 1) { "value" } else { "values" })
  if (all(standard)) {
    return(line)
  }
  others <- vapply(which(!standard), function(b) {
    set <- s[[b]]
    range <- if (all(set == set[1])) {
      sprintf("%s alone", format(set[1]))
    } else {
      sprintf("from %s to %s", format(set[1]), format(set[K]))
    }
    reason <- if (sizes[b] == 1) {
      "it has one unit"
    } else {
      zeta_tie_reason(share[b], argument)
    }
    sprintf("  block %s: %s, because %s", x$block_names[b], range, reason)
  }, character(1))
  c(paste0(line, ", except:"), others)
}

#' The lines about the values of zeta for the groups in `set`
#'
#' With set = "all" cmrss() uses one set of values of zeta for treated
#' units and one for control units. When the two are the same, print()
#' reports them once, as CMRSS 0.3.0 did. When they differ, it reports each
#' under the name of its group.
#'
#' @param x An object returned by [cmrss()] with polynomial scores.
#' @return A character vector, one element per line.
#' @keywords internal
cmrss_zeta_lines_groups <- function(x) {
  for_control <- function() {
    cmrss_zeta_lines(x, x$s_control, x$tied_share_highest, "tied_share_highest")
  }
  if (x$set == "control") {
    return(for_control())
  }
  # A result saved by CMRSS 0.3.0 has no s_control.
  if (x$set == "treat" || is.null(x$s_control) || identical(x$s, x$s_control)) {
    return(cmrss_zeta_lines(x))
  }
  c("For effects among treated units:", cmrss_zeta_lines(x),
    "For effects among control units:", for_control())
}

#' Why a set starts above 1.01: the share that the user gave
#'
#' cmrss() does not compute the share from the outcomes, so print() reports
#' it as the user's argument and not as a fact about the data.
#'
#' @param b The share.
#' @param argument The argument that holds it: "tied_share" or
#'   "tied_share_highest".
#' @keywords internal
zeta_tie_reason <- function(b, argument = "tied_share") {
  sprintf("%s is %s", argument, format(b))
}
