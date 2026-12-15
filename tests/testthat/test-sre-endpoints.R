# To find the limit for the k-th smallest effect in a stratified experiment,
# CMRSS searches between a lowest and a highest value of c. At each of the two
# it solves an optimization problem, and it gives both solutions to uniroot()
# so that uniroot() does not solve the same problems again. The solution at
# the same c is different for each k, so CMRSS must solve again for the next k.
#
# The first three tests check the limits against values worked out by hand.
# The last one checks that CMRSS solves each problem once for each k and gives
# uniroot() the right two solutions. Codex wrote these tests on 2026-12-15
# (Memos/cmrss_speed_2026-12/fastRI-sre-endpoints).
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)

# If CMRSS kept the solution at the lowest c from k = 8, it would look for a
# finite limit for k = 6, where the limit is -Inf. It would then step down by
# tol without end. So each test stops with an error after two minutes. Each
# takes about a second when the code is right.
seconds_allowed <- 120

# Each column is one assignment. Exactly one unit per pair is treated.
sre_pairs <- function() {
  bits <- as.matrix(expand.grid(rep(list(0:1), 4)))
  draws <- rbind(t(bits), 1L - t(bits))[c(1, 5, 2, 6, 3, 7, 4, 8), ]
  list(z = rep(0:1, 4), y = c(0, 1, 10, 12, 20, 23, 30, 34),
       block = factor(rep(1:4, each = 2)), draws = unname(draws))
}

# In each pair both scores increase with the rank. The test depends
# only on the number of pairs where the treated outcome is higher.
sre_pair_limits <- function(d, method, indices, alpha, fun) {
  fun(d$z, d$y, d$block, k.vec = indices,
      methods.list.all = CMRSS:::polynomial_methods(2:3, rep(2, 4)),
      comb.method = method, Z.perm = d$draws, opt.method = "ILP_highs",
      tol = 0.01, alpha = alpha)
}

test_that("at exact equality with alpha we still reject, including row-order ties", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  d <- sre_pairs()
  # Four wins occur once in 16 assignments. At c = 1 the first pair
  # ties. The earlier row is the control, so the treated unit still wins.
  # At 1.01 it loses. After relabeling with 1 - z and -y it loses at 1.
  wins <- colSums(d$draws[c(2, 4, 6, 8), ])
  expect_identical(mean(wins >= 4), 1 / 16)
  expect_identical(mean(wins >= 3), 5 / 16)
  for (method in 1:2) {
    limits <- function(set, alpha) {
      CMRSS::com_block_conf_quant_larger(
        d$z, d$y, d$block, set = set, alpha = alpha, tol = 0.01,
        methods.list.all = CMRSS:::polynomial_methods(2:3, rep(2, 4)),
        Z.perm = d$draws, comb.method = method, opt.method = "ILP_highs"
      )
    }
    expect_equal(limits("treat", 1 / 16), c(rep(-Inf, 3), 1.01))
    expect_equal(limits("control", 1 / 16), c(rep(-Inf, 3), 1))
    expect_equal(limits("all", 2 / 16), c(rep(-Inf, 6), 1, 1.01))
    # At 1/32 per side we cannot reject even for four wins.
    expect_identical(limits("all", 1 / 16), rep(-Inf, 8))
    expect_identical(limits("treat", 0.06), rep(-Inf, 4))
  }
})

test_that("the same lower endpoint requires a new calculation when k changes", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  d <- sre_pairs()
  # With alpha = 5/16 we reject for three or four wins. For k = 8
  # the second pair must also lose, at 2.01. For k = 7 one effect can
  # exceed c, so we can remove a win. For k = 6 we can remove two.
  expected <- c(rep(-Inf, 6), 1.01, 2.01)
  for (method in 1:2) {
    limits <- function(indices) {
      sre_pair_limits(d, method, indices, 5 / 16,
                      CMRSS:::com_block_conf_quant_larger_trt)
    }
    expect_equal(limits(NULL), expected)
    # With selected indices CMRSS returns the limits in increasing k.
    expect_equal(limits(c(8, 6, 7)), expected[6:8])
    expect_equal(limits(c(8, 6)), expected[c(6, 8)])
  }
})

test_that("unequal treated fractions give the right limits on both sides", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  # A pair and two triples with one and two treated. All treated
  # ranks are the highest in their block. Only one of the 2*3*3
  # assignments maximizes every strictly increasing polynomial score.
  # In the pair the difference is 2. In the triples the nearest
  # treated and control outcomes differ by 4 and 6 respectively.
  z <- c(0, 1, 0, 0, 1, 0, 1, 1)
  y <- c(0, 2, 10, 11, 15, 20, 26, 27)
  block <- factor(rep(1:3, c(2, 3, 3)))
  choices <- expand.grid(pair = 1:2, one = 3:5, control = 6:8)
  draws <- vapply(seq_len(nrow(choices)), function(i) {
    treated <- c(choices$pair[i], choices$one[i], setdiff(6:8, choices$control[i]))
    as.integer(1:8 %in% treated)
  }, integer(8))
  for (method in 1:2) {
    limits <- CMRSS::com_block_conf_quant_larger(
      z, y, block, set = "all", alpha = 2 / 18, tol = 0.01,
      methods.list.all = CMRSS:::polynomial_methods(2:3, c(2, 3, 3)),
      Z.perm = draws, comb.method = method, opt.method = "ILP_highs"
    )
    expect_equal(limits, c(rep(-Inf, 6), 2, 2.01))
  }
})

# Count calls to the real optimizer in a private copy. Include any
# calls hidden in lazy arguments passed to uniroot(). Exclude iterations
# inside the search and the checks after rounding the answer.
observe_sre_search <- function(method, indices) {
  d <- sre_pairs()
  fun <- CMRSS:::com_block_conf_quant_larger_trt
  scope <- new.env(parent = environment(fun))
  environment(fun) <- scope
  calls <- vector("list", 3L)
  starts <- list()
  budgets <- numeric()
  # The caller is the local function f(c). Record the actual candidate
  # effect for each solve, grouped by the permitted number p = 8 - k.
  scope$solve_optimization <- function(Z, block, weight, coeflists, p, ...) {
    calls[[p + 1L]] <<- c(calls[[p + 1L]], parent.frame()[["c"]])
    CMRSS:::solve_optimization(Z, block, weight, coeflists, p, ...)
  }
  scope$solve_stratum_optimization <- function(coeflist, p, ...) {
    calls[[p + 1L]] <<- c(calls[[p + 1L]], parent.frame()[["c"]])
    CMRSS:::solve_stratum_optimization(coeflist, p, ...)
  }
  scope$uniroot <- function(f, interval, ..., f.lower = f(interval[1]),
                            f.upper = f(interval[2])) {
    force(f.lower)
    force(f.upper)
    p <- environment(f)$p
    budgets <<- c(budgets, p)
    starts[[length(starts) + 1L]] <<- sort(calls[[p + 1L]])
    # Take the snapshot first. Only the test makes these extra calls
    # to rule out passing stale values with the correct signs.
    expect_equal(f.lower, f(interval[1]), tolerance = 0)
    expect_equal(f.upper, f(interval[2]), tolerance = 0)
    stats::uniroot(f, interval, ..., f.lower = f.lower, f.upper = f.upper)
  }
  limits <- sre_pair_limits(d, method, indices, 5 / 16, fun)
  list(limits = limits, budgets = budgets, starts = starts, unbounded = calls[[3L]])
}

test_that("each bracket takes only two solves before searching", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  for (method in 1:2) {
    for (indices in list(NULL, c(8, 6, 7))) {
      out <- observe_sre_search(method, indices)
      expected <- c(rep(-Inf, 6), 1.01, 2.01)
      if (!is.null(indices)) {
        expected <- expected[sort(indices)]
      }
      expect_equal(out$limits, expected)
      expect_equal(out$budgets, c(0, 1))
      # Initially the ends are 1 - 30 - 0.01 and 34 - 0 + 0.01.
      # The next upper end is the just-computed limit for k = 8.
      expect_equal(out$starts, list(c(-29.01, 34.01), c(-29.01, 2.01)))
      # At k = 6 the lower endpoint already implies an unbounded limit.
      # An early return may avoid the upper evaluation too.
      allowed <- if (length(out$unbounded) == 1L) { -29.01 } else { c(-29.01, 1.01) }
      expect_equal(sort(out$unbounded), allowed)
    }
  }
})
