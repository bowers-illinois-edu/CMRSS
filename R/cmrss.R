#' Inference about quantiles of individual treatment effects from a formula
#'
#' `cmrss()` reads an experiment from a formula and a data frame and returns
#' lower confidence bounds for the sorted individual treatment effects, and,
#' when `quantile` is given, a p-value for the hypothesis that one of those
#' effects is at most `c`. It builds the rank statistics, converts a
#' proportion into the `k` each underlying function expects, and calls
#' [com_conf_quant_larger_cre()] and [comb_p_val_cre()] for a completely
#' randomized experiment or [com_block_conf_quant_larger()] and
#' [pval_comb_block()] for a block-randomized one.
#'
#' @param formula `outcome ~ treatment` for a completely randomized
#'   experiment, or `outcome ~ treatment | block` for a block-randomized one.
#'   The treatment must be coded 0/1 or `TRUE`/`FALSE`. Writing `-outcome`
#'   on the left multiplies every outcome by -1, which turns the
#'   lower bounds into upper bounds on the original effects: the way to ask
#'   whether anyone could have been harmed.
#' @param data A data frame holding the variables in `formula`.
#' @param quantile Optional proportion above 0 and at most 1. When given,
#'   `cmrss()` tests whether the effect at that proportion of the units in
#'   `set` is at most `c`. For example, `quantile = 0.9, set = "treat"` with
#'   164 treated units tests the floor(0.9 x 164) = 147th smallest of their
#'   effects. The `k` used is reported in the result. `quantile = 1` tests
#'   the largest effect; with `-outcome` on the left and `c = 0` it tests the
#'   null hypothesis that no unit in `set` was harmed.
#' @param c The threshold in the tested hypothesis, and the value against
#'   which `print()` counts bounds.
#' @param set Which units' effects to bound: `"treat"`, `"control"`, or
#'   `"all"`.
#' @param scores `"polynomial"` (the default) or `"stephenson"`. A
#'   polynomial score with parameter s gives the unit at rank r, counting
#'   from the smallest outcome, the score (r/(n + 1))^(s - 1). The paper
#'   behind this package writes this parameter zeta. A Stephenson score with
#'   parameter s gives the unit the score choose(r - 1, s - 1). In a
#'   block-randomized experiment both are computed within each block, with
#'   that block's size as n. With the same s the two scores are close
#'   whenever r is much larger than s; see the section "Choosing s".
#' @param s Score parameters, one rank statistic per value; the test
#'   combines them. They are zeta for polynomial scores and s for Stephenson
#'   scores. The default depends on the design and is described in the
#'   section "Choosing s" below. With polynomial scores in a
#'   block-randomized experiment the default is a list with one set of
#'   values of zeta for each block. Values that the user gives are used in
#'   every block. With Stephenson scores, an s above a block's size is
#'   lowered to that size. Polynomial scores are never 0 and need no change.
#' @param tied_share With the default polynomial scores, the share b of the
#'   units at the lowest outcome that sets the lowest value of zeta: one
#'   number from 0 to 1, or, in a block-randomized experiment, one number
#'   for each block, with the block labels as names, or without names in
#'   the order of the levels of the block when it is a factor and of its
#'   sorted labels otherwise. The default, `NULL`, starts every set at 1.01.
#'   `cmrss()` does not compute b from the outcomes. It warns, with a
#'   warning of class `"cmrss_tied_share_warning"`, when the observed share
#'   would raise the lowest value of zeta, and the warning gives the value
#'   to copy. See the section "Choosing s" for when the test keeps its
#'   level with a b taken from the observed outcomes. `tied_share` is not
#'   used when `s` is given or with `scores = "stephenson"`.
#' @param alpha One minus the confidence level. With
#'   `scores = "stephenson"` it also enters the default `s`.
#' @param nperm Number of simulated random assignments used to approximate
#'   the randomization distribution.
#' @param tol Precision of the confidence bounds.
#' @param opt.method Solver for block-randomized experiments; see
#'   [pval_comb_block()].
#'
#' @return An object of class `"cmrss"`: a list with `bounds`, a data frame
#'   with one row per sorted effect in `set` (columns `k`, `proportion`,
#'   `lower`), `test` (when `quantile` is given: `k`, `c`, `p.value`), and
#'   the settings used. Among them `s` holds the values of zeta or s, a list
#'   with one set for each block when the default polynomial scores are
#'   used in a block-randomized experiment, and `tied_share` holds the share
#'   that `cmrss()` used for each block: the argument `tied_share`, or 0 in
#'   every block when the argument is `NULL`.
#'
#' @examples
#' data(electric_teachers)
#' # Completely randomized analysis, ignoring sites; few permutations so the
#' # example runs quickly. The outcome has many ties, so a warning is given.
#' fit <- cmrss(gain ~ TxAny, data = electric_teachers, set = "treat",
#'              nperm = 500, tol = 0.1)
#' fit
#' head(fit$bounds)
#'
#' # Could anyone have been harmed? Effects on -gain are minus the effects
#' # on gain, so a lower bound above 0 here means some teachers lost.
#' harm <- cmrss(-gain ~ TxAny, data = electric_teachers, set = "all",
#'               nperm = 500, tol = 0.1)
#' sum(harm$bounds$lower > 0)
#'
#' \donttest{
#' # Block-randomized by site (needs the highs package)
#' if (requireNamespace("highs", quietly = TRUE)) {
#'   cmrss(gain ~ TxAny | Site, data = electric_teachers, set = "treat",
#'         nperm = 500, opt.method = "ILP_highs")
#' }
#' }
#'
#' @seealso [com_conf_quant_larger_cre()], [com_block_conf_quant_larger()]
#' @export
cmrss <- function(formula, data, quantile = NULL, c = 0, set = "all",
                  scores = c("polynomial", "stephenson"), s = NULL,
                  tied_share = NULL,
                  alpha = 0.05, nperm = 10^4, tol = 0.01,
                  opt.method = "ILP_auto") {
  set <- match.arg(set, c("all", "treat", "control"))
  scores <- match.arg(scores)
  d <- parse_cmrss_formula(formula, data)
  y <- d$y; z <- d$z; block <- d$block
  n <- length(y); m <- sum(z)

  if (!is.null(quantile) &&
      (!is.numeric(quantile) || length(quantile) != 1L ||
       quantile <= 0 || quantile > 1)) {
    stop("quantile must be a single proportion above 0 and at most 1.")
  }

  # One warning per call: check here, then muffle the same warning from the
  # functions cmrss() calls.
  check_outcome_ties(y)
  quietly <- function(expr) {
    withCallingHandlers(expr, cmrss_ties_warning = function(w) {
      invokeRestart("muffleWarning")
    })
  }

  nb <- if (is.null(block)) n else as.vector(table(block))
  # The share b of the units at the lowest outcome, within each block, sets
  # the lowest default value of zeta (R/cmrss_scores.R). cmrss() uses the b
  # that the user gives and does not compute it from the outcomes, and warns
  # when the outcomes suggest that the user set it (R/cmrss_tied_share.R).
  labels <- if (is.null(block)) { NULL } else { levels(block) }
  if (is.null(tied_share) && is.null(s) && scores == "polynomial") {
    groups <- if (is.null(block)) { rep(1, n) } else { block }
    warn_tied_share(y, groups, nb, labels)
  }
  tied_share <- tied_share_for_blocks(tied_share, nb, labels)
  # print() explains a default set that starts above 1.01.
  default_s <- is.null(s)
  if (is.null(s)) {
    if (scores == "stephenson") {
      s <- default_score_parameters(n, m, alpha)
    } else if (is.null(block)) {
      s <- default_degrees(n, tied_share = tied_share)
    } else {
      s <- default_degrees_strata(nb, tied_share)
    }
  }
  # A list holds one set of values of zeta for each block; a vector is used
  # in every block.
  if (scores == "stephenson") {
    ml_all <- stephenson_methods(s, nb)
  } else if (is.list(s)) {
    ml_all <- polynomial_methods_sets(s)
  } else {
    ml_all <- polynomial_methods(s, nb)
  }
  # The completely randomized functions take one specification per statistic.
  ml <- if (is.null(block)) lapply(ml_all, `[[`, 1) else ml_all

  # The test comes before the bounds so that a caller who sets a seed gets
  # the same p-value as a direct call to the underlying function.
  test <- NULL
  if (!is.null(quantile)) {
    test <- cmrss_test(y, z, block, quantile, c, set, ml, nperm, opt.method,
                       quietly)
  }

  lower <- quietly(if (is.null(block)) {
    com_conf_quant_larger_cre(z, y, ml, nperm = nperm, set = set,
                              alpha = alpha, tol = tol)
  } else {
    com_block_conf_quant_larger(z, y, block, set = set,
                                methods.list.all = ml,
                                opt.method = opt.method, null.max = nperm,
                                tol = tol, alpha = alpha)
  })
  size <- length(lower)

  structure(list(
    bounds = data.frame(k = seq_len(size), proportion = seq_len(size) / size,
                        lower = lower),
    test = test, set = set, scores = scores, s = s, c = c, alpha = alpha,
    nperm = nperm, n = n, m = m, blocked = !is.null(block),
    block_sizes = nb, tied_share = tied_share, default_s = default_s,
    block_names = if (is.null(block)) { NULL } else { levels(block) },
    outcome = paste(deparse(formula[[2]]), collapse = " "), call = match.call()
  ), class = "cmrss")
}

# Read outcome, treatment and optional block from `y ~ z` or `y ~ z | b`.
parse_cmrss_formula <- function(formula, data) {
  env <- environment(formula)
  rhs <- formula[[3]]
  block_expr <- NULL
  if (is.call(rhs) && identical(rhs[[1]], as.name("|"))) {
    block_expr <- rhs[[3]]
    rhs <- rhs[[2]]
  }
  y <- eval(formula[[2]], data, env)
  z <- eval(rhs, data, env)
  block <- if (is.null(block_expr)) NULL else eval(block_expr, data, env)

  missing <- is.na(y) | is.na(z)
  if (!is.null(block)) missing <- missing | is.na(block)
  if (any(missing)) {
    stop(sprintf(paste0(
      "%d rows have missing values in the outcome, treatment or block. ",
      "Remove them, or impute them, before calling cmrss()."), sum(missing)))
  }
  if (is.logical(z)) z <- as.numeric(z)
  if (!is.numeric(z) || !all(z %in% c(0, 1))) {
    stop("The treatment must be coded 0 and 1, or TRUE and FALSE.")
  }
  if (!is.numeric(y)) stop("The outcome must be numeric.")
  list(y = as.numeric(y), z = as.numeric(z),
       block = if (is.null(block)) NULL else factor(block))
}

# p-value for H: the k-th smallest effect in `set` is at most c, with k set
# by `quantile`. Each underlying function counts k its own way:
# comb_p_val_cre over all n units, pval_comb_block over the treated only.
cmrss_test <- function(y, z, block, quantile, c, set, ml, nperm, opt.method,
                       quietly) {
  n <- length(y)
  # One side: effects among the units coded 1 in zz, with k counted among
  # them (k_treated) or, when that k is not a treated quantile, p = 1.
  one_side <- function(zz, yy, k_treated) {
    m <- sum(zz)
    if (k_treated < 1) return(1)
    quietly(if (is.null(block)) {
      comb_p_val_cre(zz, yy, k = n - m + k_treated, c = c, ml, nperm = nperm)
    } else {
      pval_comb_block(zz, yy, k = k_treated, c = c, block, ml,
                      null.max = nperm, opt.method = opt.method,
                      statistic = FALSE)
    })
  }
  size <- switch(set, treat = sum(z), control = n - sum(z), all = n)
  k <- floor(quantile * size)
  if (k < 1) {
    stop(sprintf("quantile = %s of %d units is below the smallest effect.",
                 format(quantile), size))
  }
  p <- switch(set,
    treat = one_side(z, y, k),
    control = one_side(1 - z, -y, k),
    # The k-th smallest of all n effects is at most c only if at most n - k
    # treated and at most n - k control effects exceed c. Each side is tested
    # and the smaller p-value doubled, the Bonferroni step that
    # com_conf_quant_larger_cre and com_block_conf_quant_larger use for
    # set = "all".
    all = min(1, 2 * min(one_side(z, y, k - (n - sum(z))),
                         one_side(1 - z, -y, k - sum(z))))
  )
  list(k = k, c = c, p.value = p)
}
