# Tests of the default combined test at every assignment of small
# completely randomized experiments, for the hypothesis that no unit has an
# effect above 0. The first has no ties. The other two have effects that
# make and break ties at the lowest outcome, the examples behind decision F.
# The rule for the default values of zeta and the decisions A to G that
# the comments cite are stated at the top of test-cmrss-default-degrees.R.
# The functions that more than one file calls are in helper-default-degrees.R.

test_that("with every assignment listed, no two outcomes the same, and no effects, the default combined test rejects at level t at most a share t of the time", {
  # The promise of the test, for the set of values of zeta that a user gets
  # without choosing. Eight units with four treated have 70 assignments. No
  # unit has an effect, so the outcomes are the same whichever assignment
  # happened. Each assignment in turn is the observed one and gets a
  # combined p-value. For every p-value t that occurs, the share of the 70
  # assignments whose p-value is at most t must be at most t.
  degrees <- CMRSS:::default_degrees(8)
  Z.all <- assign_CRE(8, 4, Inf)
  y <- c(0.3, 1.9, -0.4, 2.2, 0.8, -1.1, 1.4, 0.1)
  p <- vapply(seq_len(ncol(Z.all)), function(j) {
    comb_p_val_cre(Z.all[, j], y, k = 8, c = 0, methods.list = polynomial_list(degrees),
                   Z.perm = Z.all, nperm = ncol(Z.all))
  }, numeric(1))
  share_at_most <- vapply(p, function(t) { sum(p <= t) / length(p) }, numeric(1))
  expect_true(all(share_at_most <= p + 1e-12))
})

# The p-value of the default combined test at every assignment of a
# completely randomized experiment, for the hypothesis H_{n,0} that no
# unit has an effect above 0. Unit i has the outcome y0[i] as a control
# unit and y0[i] + tau[i] as a treated unit. Each assignment in turn is the
# observed one. cmrss() chooses the values of zeta from the observed data,
# as it does for a user who gives neither s nor tied_share.
#
# cmrss(quantile = 1, c = 0, set = "treat") tests H_{n,0}: with m treated
# units it calls comb_p_val_cre() with k = n - m + m = n. But cmrss() draws
# its assignments and has no argument that takes a list of them. So this
# function takes the values of zeta from the fit's $s and calls
# comb_p_val_cre() with k = n, c = 0, and every assignment in Z.perm. The
# confidence limits that cmrss() also computes are not used, so nperm is
# small and tol is large.
default_p_at_every_assignment <- function(y0, tau, m) {
  n <- length(y0)
  Z.all <- assign_CRE(n, m, Inf)
  sets <- vector("list", ncol(Z.all))
  p <- numeric(ncol(Z.all))
  for (j in seq_len(ncol(Z.all))) {
    d <- data.frame(z = Z.all[, j])
    d$y <- y0 + d$z * tau
    # The outcomes are tied, so cmrss() warns, and at some assignments it
    # gives the warning about tied_share.
    fit <- suppressMessages(suppressWarnings(
      cmrss(y ~ z, data = d, set = "treat", nperm = 20, tol = 1)
    ))
    sets[[j]] <- fit$s
    p[j] <- suppressWarnings(
      comb_p_val_cre(d$z, d$y, k = n, c = 0, methods.list = polynomial_list(fit$s),
                     Z.perm = Z.all, nperm = ncol(Z.all))
    )
  }
  list(p = p, sets = sets)
}

# The number of assignments whose p-value is at most t. A p-value is a
# count divided by the number of assignments, and R stores most such
# fractions rounded to about 16 digits, so two p-values that are equal on
# paper can differ in the last digit. 1e-12 is far below the smallest
# difference between two different p-values, 1 / 924 here.
number_at_most <- function(p, t) {
  sum(p <= t + 1e-12)
}

test_that("with 10 units, two effects below 0 that make and break ties at the lowest outcome, and every assignment listed, the default test of H_{10,0} has P(p <= t) <= t", {
  # Decision F (2026-12-14) and the example that led to it. Ten units, five
  # treated, 252 assignments. Unit 1 has the effect -6 and unit 10 has the
  # effect -1. No other unit has an effect, so H_{10,0}, that no effect is
  # above 0, is true. When unit 1 is treated its outcome -6 is alone at the
  # lowest value (126 assignments). Otherwise the lowest outcome is 0, and
  # 6 units have it when unit 10 is a control unit (56 assignments) and 7
  # when unit 10 is treated (70 assignments). So the share at the lowest
  # outcome is 0, 0.6, or 0.7, depending on the assignment.
  #
  # When cmrss() computed b from the observed outcomes, the lowest value of
  # zeta was 1.01, 1.48, or 1.9 over those assignments, and 38 of the 252
  # assignments had p <= 37/252: P(p <= 37/252) = 38/252
  # (Memos/cmrss_memos/test_review_2026-12-14_check/size_case.R).
  y0 <- c(0, 0, 0, 6, 0, 0, 5, 2, 0, 1)
  tau <- c(-6, 0, 0, 0, 0, 0, 0, 0, 0, -1)
  out <- default_p_at_every_assignment(y0, tau, m = 5)
  expect_length(out$p, 252)
  # The proof that P(p <= alpha) <= alpha under H_{k,c} uses one set of
  # values of zeta at every assignment.
  same_set <- vapply(out$sets, function(set) { identical(set, out$sets[[1]]) }, logical(1))
  expect_true(all(same_set))
  expect_identical(out$sets[[1]], CMRSS:::default_degrees(10))
  # For every p-value t that occurs, the share of the 252 assignments whose
  # p-value is at most t is at most t.
  share_at_most <- vapply(out$p, function(t) { number_at_most(out$p, t) / 252 }, numeric(1))
  expect_true(all(share_at_most <= out$p + 1e-12))
  # The level at which the test with b from the observed outcomes failed.
  expect_lte(number_at_most(out$p, 37 / 252), 37)
})

test_that("with 12 units, one unit that falls to the lowest outcome when treated, and every assignment listed, the default test of H_{12,0} has P(p <= t) <= t", {
  # About 30 seconds: 924 calls to cmrss().
  skip_on_cran()
  # Decision F (2026-12-14). Twelve units, six treated, 924 assignments.
  # Ten units have the outcome 0 whatever the assignment. Unit 12 has the
  # outcome 1 as a control unit and the effect -1, so it joins the ten at 0
  # when treated. No other unit has an effect, and H_{12,0} is true. The
  # lowest outcome is 0 at every assignment, and 10 or 11 of the 12 units
  # have it.
  #
  # When cmrss() computed b from the observed outcomes, 95 of the 924
  # assignments had p <= 90/924: P(p <= 90/924) = 95/924
  # (Memos/cmrss_memos/zeta_proof_search_2026-12-14_check/floor_case.R).
  y0 <- c(0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 1)
  tau <- c(rep(0, 11), -1)
  out <- default_p_at_every_assignment(y0, tau, m = 6)
  expect_length(out$p, 924)
  same_set <- vapply(out$sets, function(set) { identical(set, out$sets[[1]]) }, logical(1))
  expect_true(all(same_set))
  expect_identical(out$sets[[1]], CMRSS:::default_degrees(12))
  share_at_most <- vapply(out$p, function(t) { number_at_most(out$p, t) / 924 }, numeric(1))
  expect_true(all(share_at_most <= out$p + 1e-12))
  expect_lte(number_at_most(out$p, 90 / 924), 90)
})
