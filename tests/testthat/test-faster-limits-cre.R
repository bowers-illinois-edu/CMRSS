# Lower confidence limits in completely randomized experiments, computed
# with less repeated work.
#
# The lower limit for the k-th smallest effect is the smallest c, on a grid
# with steps of tol, at which the combined test does not reject the
# hypothesis that this effect is at most c. To find it CMRSS computes the
# combined test at many values of c. Three changes remove work that repeats:
#   1. CMRSS computes the test once at each end of the range of c.
#   2. CMRSS sorts the treated outcomes once for all k and c, and passes the
#      order to min_p_multiple_rank_sum() as ind.sort.treat.
#   3. CMRSS ranks the adjusted outcomes once for all the scores.
# None of them may change a p-value or a limit. The order of the treated
# outcomes is the same for every hypothesis, but the ranks are not: they
# depend on k and c. Reusing ranks from another hypothesis would give a wrong
# p-value, so several tests check that CMRSS computes the ranks anew.
#
# The changes apply to Stephenson and to polynomial scores, so most tests run
# for both.

stephenson_list <- function(s) {
  lapply(s, function(value) {
    list(name = "Stephenson", s = value, scale = FALSE)
  })
}
polynomial_list <- function(zeta) {
  lapply(zeta, function(value) {
    list(name = "Polynomial", r = value, std = TRUE, scale = FALSE)
  })
}

# Every way to treat m of n units, one assignment in each column.
every_assignment <- function(n, m) {
  combn(n, m, FUN = function(units) { as.numeric(seq_len(n) %in% units) })
}

# Eight units, three treated, so 56 assignments. points holds the score of
# each rank, written out here so that the expected p-values do not come from
# CMRSS. Polynomial scores are left undivided, which changes no comparison.
eight <- list(
  stephenson = list(
    methods = stephenson_list(2:5),
    points = vapply(2:5, function(s) { choose(0:7, s - 1) }, numeric(8))),
  polynomial = list(
    methods = polynomial_list(2:5),
    points = vapply(2:5, function(zeta) { (1:8)^(zeta - 1) }, numeric(8)))
)
# Lists that mix the two kinds of score. CMRSS adds only the Stephenson scores
# in C++, so a Stephenson score can have one place in the whole list and
# another among the scores that C++ adds. The orders below make the two differ.
mix <- function(families, columns) {
  list(
    methods = Map(function(f, j) { eight[[f]]$methods[[j]] }, families, columns),
    points = mapply(function(f, j) { eight[[f]]$points[, j] }, families, columns))
}
mixed <- list(
  polynomial_first = mix(c("polynomial", "stephenson", "stephenson"), c(3, 1, 2)),
  polynomial_between = mix(c("stephenson", "polynomial", "stephenson"), c(1, 3, 2))
)
# The p-value of each score when the treated units have the given ranks.
eight_pvalues <- function(points, ranks) {
  totals <- crossprod(every_assignment(8, 3), points)
  observed <- colSums(points[ranks, , drop = FALSE])
  colSums(sweep(totals, 2, observed, ">=")) / 56
}

test_that("the smallest p-value follows the order of the rows when outcomes tie", {
  # With c = 1 the treated outcomes 4, 7 and 8 become 3, 6 and 7. The first
  # two tie with the control outcomes 3 and 6. CMRSS gives the earlier row the
  # lower rank, so reversing the rows changes the ranks of the treated units
  # from 4, 7, 8 to 8, 6, 3.
  draws <- every_assignment(8, 3)
  expect_identical(min(eight_pvalues(eight$stephenson$points, c(4, 7, 8))), 3 / 56)
  expect_identical(min(eight_pvalues(eight$stephenson$points, c(8, 6, 3))), 9 / 56)
  for (scores in eight) {
    null <- CMRSS:::null_stats_cre(8, 3, scores$methods, Z.perm = draws)
    for (rows in list(list(y = 1:8, ranks = c(4, 7, 8)),
                      list(y = 8:1, ranks = c(8, 6, 3)))) {
      z <- as.numeric(rows$y %in% c(4, 7, 8))
      p <- CMRSS:::min_p_multiple_rank_sum(z, rows$y, 8, 1, scores$methods,
                                           nperm = 56, stat.null.mult = null)
      expect_identical(p, min(eight_pvalues(scores$points, rows$ranks)))
    }
  }
})

test_that("a saved order of the outcomes still gives new ranks for each k and c", {
  # The treated units are in rows 1, 4 and 7 with outcomes 9, 10 and 7, so
  # rows 7, 1, 4 is their order from smallest to largest.
  y <- c(9, 1, 5, 10, 4, 2, 7, 3)
  z <- as.numeric(1:8 %in% c(1, 4, 7))
  saved <- c(7L, 1L, 4L)
  # The ranks of rows 1, 4 and 7, worked out by hand.
  hypotheses <- list(
    list(k = 8, c = 0, ranks = c(7, 8, 6)),
    # With k = 7 the largest treated outcome, in row 4, takes rank 1.
    list(k = 7, c = 0, ranks = c(8, 1, 7)),
    # At c = 3 row 7 ties with the control in row 5, which is the earlier
    # row. At c = 3.01 row 7 falls below it.
    list(k = 7, c = 3, ranks = c(8, 1, 6)),
    list(k = 7, c = 3.01, ranks = c(8, 1, 5)),
    # With k = 6 rows 1 and 4 take the two lowest ranks.
    list(k = 6, c = 0, ranks = c(1, 2, 8))
  )
  draws <- every_assignment(8, 3)
  for (scores in c(eight, mixed)) {
    # Each score alone, and then all of them. The smallest of several
    # p-values can be right while another of them is wrong.
    all_scores <- seq_along(scores$methods)
    for (used in c(as.list(all_scores), list(all_scores, rev(all_scores)))) {
      methods <- scores$methods[used]
      # One set of null statistics serves every hypothesis, as it does when
      # CMRSS finds limits. Ranks saved with it from one hypothesis would
      # give wrong p-values for the next.
      null <- CMRSS:::null_stats_cre(8, 3, methods, Z.perm = draws)
      for (h in hypotheses) {
        expected <- eight_pvalues(scores$points, h$ranks)
        p <- CMRSS:::min_p_multiple_rank_sum(z, y, h$k, h$c, methods, nperm = 56,
                                             stat.null.mult = null,
                                             ind.sort.treat = saved)
        expect_identical(p, min(expected[used]),
                         label = sprintf("k = %d, c = %s", h$k, h$c))
      }
    }
  }
})

test_that("null statistics that a user supplies as ordinary numbers keep the tolerance", {
  # The second null statistic is below the observed one by 1e-10, which
  # R/ties.R treats as equal, so two of the 56 count.
  z <- as.numeric(1:8 %in% c(4, 7, 8))
  methods <- stephenson_list(2:3)
  null <- do.call(rbind, lapply(methods, function(method) {
    observed <- sum(rank_score(8, method)[c(4, 7, 8)])
    c(observed, observed - 1e-10, rep(observed - 1, 54))
  }))
  p <- CMRSS:::min_p_multiple_rank_sum(z, 1:8, 8, 0, methods, nperm = 56,
                                       stat.null.mult = null)
  expect_identical(p, 2 / 56)
})

test_that("one score can have null statistics that are ordinary numbers", {
  # CMRSS adds ordinary numbers for some scores, such as a polynomial score
  # with zeta below 1. The list of null statistics then holds an ordinary
  # vector beside the whole numbers. Here the second Stephenson score has one.
  y <- c(9, 1, 5, 10, 4, 2, 7, 3)
  z <- as.numeric(1:8 %in% c(1, 4, 7))
  draws <- every_assignment(8, 3)
  methods <- stephenson_list(2:3)
  null <- CMRSS:::null_stats_cre(8, 3, methods, Z.perm = draws)
  null[[2]] <- null_dist(8, 3, methods[[2]], Z.perm = draws)
  hypotheses <- list(list(k = 8, ranks = c(7, 8, 6), p = 1 / 56),
                     list(k = 7, ranks = c(8, 1, 7), p = 7 / 56),
                     list(k = 6, ranks = c(1, 2, 8), p = 30 / 56))
  for (h in hypotheses) {
    expect_identical(min(eight_pvalues(eight$stephenson$points[, 1:2], h$ranks)), h$p)
    p <- CMRSS:::min_p_multiple_rank_sum(z, y, h$k, 0, methods, nperm = 56,
                                         stat.null.mult = null,
                                         ind.sort.treat = c(7L, 1L, 4L))
    expect_identical(p, h$p)
  }
})

test_that("CMRSS ranks the outcomes once for each hypothesis, whatever the scores", {
  ranked <- 0
  rank_units <- CMRSS:::treated_ranks_under_hypothesis
  local_mocked_bindings(
    treated_ranks_under_hypothesis = function(...) {
      ranked <<- ranked + 1
      rank_units(...)
    },
    .package = "CMRSS"
  )
  z <- as.numeric(1:8 %in% c(4, 7, 8))
  draws <- every_assignment(8, 3)
  for (scores in c(eight, mixed)) {
    null <- CMRSS:::null_stats_cre(8, 3, scores$methods, Z.perm = draws)
    ranked <- 0
    p <- CMRSS:::min_p_multiple_rank_sum(z, 1:8, 8, 0, scores$methods, nperm = 56,
                                         stat.null.mult = null)
    expect_equal(ranked, 1)
    expect_identical(p, min(eight_pvalues(scores$points, c(4, 7, 8))))
  }
})

test_that("a limit rejects when the p-value equals alpha", {
  # Three of six units are treated, so there are 20 assignments. Only ranks
  # 4, 5 and 6 add to 15, so the p-value there is 1/20. The next sum is 14,
  # from ranks 3, 5 and 6, and its p-value is 2/20.
  draws <- every_assignment(6, 3)
  for (methods in list(stephenson_list(2), polynomial_list(2))) {
    for (y in list(1:6, 6:1)) {
      z <- as.numeric(y > 3)
      limits <- function(alpha) {
        CMRSS:::com_conf_quant_larger_trt(z, y, methods, Z.perm = draws,
                                          alpha = alpha, tol = 0.01)
      }
      # At c = 1 the treated outcome 4 ties with the control outcome 3. With
      # y = 1:6 the control comes first and has the lower rank, so the test
      # still rejects at c = 1. With the rows reversed it does not.
      first <- if (y[1] == 1) { 1.01 } else { 1.00 }
      expect_equal(limits(1 / 20), c(rep(-Inf, 5), first))
      # No p-value is below 1/20, so no limit is finite at a smaller alpha.
      expect_identical(limits(0.049), rep(-Inf, 6))
    }
  }
})

test_that("each limit is the first value of c that the test does not reject", {
  # Four of ten units are treated. The rows are out of order, so code that
  # took the order of the rows for the order of the outcomes would fail.
  y <- c(1:6, 9, 7, 10, 8)
  z <- as.numeric(y > 6)
  draws <- every_assignment(10, 4)
  for (methods in list(stephenson_list(c(2, 4)), polynomial_list(c(2, 4)),
                       c(polynomial_list(2.5), stephenson_list(4)))) {
    for (k.vec in list(NULL, c(10, 8, 9))) {
      limits <- CMRSS:::com_conf_quant_larger_trt(z, y, methods, k.vec = k.vec,
                                                  Z.perm = draws, alpha = 0.10,
                                                  tol = 0.01)
      k <- if (is.null(k.vec)) { 1:10 } else { sort(k.vec) }
      expect_length(limits, length(k))
      expect_gte(sum(is.finite(limits)), 2)
      for (i in seq_along(k)) {
        p <- function(c) {
          comb_p_val_cre(z, y, k[i], c, methods, Z.perm = draws, nperm = ncol(draws))
        }
        if (is.finite(limits[i])) {
          expect_gt(p(limits[i]), 0.10)
          expect_lte(p(limits[i] - 0.01), 0.10)
        } else {
          # An infinite limit means that the test rejects at no c, however
          # small.
          expect_gt(p(-1000), 0.10)
        }
      }
    }
  }
})

test_that("CMRSS computes the test once at each end of the range of c", {
  # For k = 6 the range is from 4 - 3 - 0.01 = 0.99 to 6 - 1 + 0.01 = 5.01,
  # and the limit is 1.01. For k = 5 the range ends at 1.01. The test does
  # not reject at 0.99 for k = 5, so CMRSS need not search inside the range.
  # The test requires both ends for k = 5, because values kept from k = 6
  # would be wrong there.
  seen <- NULL
  smallest_p <- CMRSS:::min_p_multiple_rank_sum
  local_mocked_bindings(
    min_p_multiple_rank_sum = function(Z, Y, k, c, ...) {
      seen <<- rbind(seen, data.frame(k = k, c = c))
      smallest_p(Z, Y, k, c, ...)
    },
    .package = "CMRSS"
  )
  times <- function(k, c) {
    sum(seen$k == k & abs(seen$c - c) < 1e-8)
  }
  for (k.vec in list(NULL, c(6, 5))) {
    seen <- NULL
    limits <- CMRSS:::com_conf_quant_larger_trt(
      rep(0:1, each = 3), 1:6, stephenson_list(2), k.vec = k.vec,
      Z.perm = every_assignment(6, 3), alpha = 0.05, tol = 0.01)
    expect_equal(tail(limits, 2), c(-Inf, 1.01))
    expect_equal(times(6, 0.99), 1)
    expect_equal(times(6, 5.01), 1)
    expect_equal(sort(seen$c[seen$k == 5]), c(0.99, 1.01))
  }
})

test_that("CMRSS sorts the treated outcomes once for each set of limits", {
  # For set = "all" CMRSS finds limits for the treated units and then for the
  # controls, with the labels exchanged and the outcomes multiplied by -1. So
  # it needs one order for the 4 treated units and another for the 6 controls.
  sorted <- NULL
  sort_units <- CMRSS::sort_treat
  local_mocked_bindings(
    sort_treat = function(Y, Z) {
      sorted <<- c(sorted, sum(Z))
      sort_units(Y, Z)
    },
    .package = "CMRSS"
  )
  y <- c(1:6, 9, 7, 10, 8)
  for (methods in list(stephenson_list(c(2, 4)), polynomial_list(c(2, 4)))) {
    sorted <- NULL
    com_conf_quant_larger_cre(as.numeric(y > 6), y, methods, set = "all",
                              Z.perm = every_assignment(10, 4), alpha = 0.10,
                              tol = 0.01)
    expect_equal(sorted, c(4, 6))
  }
})

test_that("a complete analysis gives the results of CMRSS 0.2.25", {
  # The fixture holds what CMRSS 0.2.25 at commit d9299ff returned for this
  # call: 64 units, 24 of them treated, and 1001 drawn assignments. CMRSS
  # draws 1000 assignments at a time, so the last one comes from a second
  # set. The p-values are 2 x 18/1001 for Stephenson and 2 x 21/1001 for
  # polynomial scores. Comparing the state of the random number generator
  # checks that CMRSS draws as many random numbers as before, so that code
  # that follows a call to cmrss() gives the same results too.
  # Memos/cmrss_memos/fastRI_evaluation_2026-12-15_check/make_fixture.R made the fixture.
  # (Memos/ is in combined_stephenson_tests, the private repository of the paper.)
  local_historical_cre_draws()
  before <- readRDS(test_path("fixtures", "cre_limits_0.2.25.rds"))
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  parameters <- list(stephenson = c(2, 6, 10, 30), polynomial = c(1.01, 2, 6.5, 30))
  make_list <- list(stephenson = stephenson_list, polynomial = polynomial_list)
  expect_equal(before$stephenson$p, 2 * 18 / 1001)
  expect_equal(before$polynomial$p, 2 * 21 / 1001)
  for (scores in names(parameters)) {
    set.seed(902)
    fit <- cmrss(y ~ z, data.frame(y, z), quantile = 1, c = 0, set = "all",
                 scores = scores, s = parameters[[scores]], nperm = 1001,
                 tol = 0.01)
    state <- .Random.seed
    # The first number codes the methods that R uses. The development version
    # of R has a new method for rbinom(), which CMRSS does not call, and
    # writes 110403 where R 4.6 writes 10403. So compare the rest, which says
    # how many random numbers CMRSS drew.
    expect_identical(state[-1], before[[scores]]$state[-1])
    expect_identical(fit$test$p.value, before[[scores]]$p)
    # Limits are multiples of 0.01, so this still detects one that moved.
    expect_equal(fit$bounds$lower, before[[scores]]$lower)

    # The p-values for the treated units and for the controls, because the
    # combined p-value shows only the smaller.
    methods <- make_list[[scores]](parameters[[scores]])
    set.seed(902)
    sides <- c(comb_p_val_cre(z, y, 64, 0, methods, nperm = 1001),
               comb_p_val_cre(1 - z, -y, 64, 0, methods, nperm = 1001))
    expect_identical(sides, before[[scores]]$side_p)
  }
})
