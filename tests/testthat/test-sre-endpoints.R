# The lower limit for the k-th smallest effect is the place where the p-value
# for H_{k,c} rises above alpha as c increases. In a stratified experiment the
# p-value can change only where c passes a treated outcome minus a control
# outcome in the same block. So every finite limit is one of these
# differences, whatever tol is, and CMRSS finds it by a binary search over
# them. Each step of the search solves an optimization problem. Its solution
# at the same c is different for each k.
#
# The first four tests check the limits against values worked out by hand.
# The last one checks which values of c CMRSS solves for, and that it solves
# no problem twice. Codex wrote the first version of these tests for
# uniroot() on 2026-12-15 (Memos/cmrss_speed_2026-12/fastRI-sre-endpoints).
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)

# A search that uses a solution from another k may not end. So each test
# stops with an error after two minutes. Each takes about a second when the
# code is right.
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

test_that("we reject when the p-value equals alpha, and the limits are differences of outcomes", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  d <- sre_pairs()
  # Four wins occur once in 16 assignments, so with alpha = 1/16 we reject
  # only when the treated unit wins in all four pairs. The difference in the
  # first pair is 1 and the others are larger. Below c = 1 the treated unit
  # wins in every pair, and above c = 1 it loses in the first. So the limit
  # is 1. It is also 1 for the control units, because relabeling with 1 - z
  # and -y leaves the differences the same.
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
    expect_equal(limits("treat", 1 / 16), c(rep(-Inf, 3), 1))
    expect_equal(limits("control", 1 / 16), c(rep(-Inf, 3), 1))
    expect_equal(limits("all", 2 / 16), c(rep(-Inf, 6), 1, 1))
    # At 1/32 per side we cannot reject even for four wins.
    expect_identical(limits("all", 1 / 16), rep(-Inf, 8))
    expect_identical(limits("treat", 0.06), rep(-Inf, 4))
  }
})

test_that("the order of the rows and the value of tol do not change a limit", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  d <- sre_pairs()
  # At c = 1 the two units of the first pair tie, and CMRSS ranks tied units
  # by the order of their rows. So the p-value at c = 1 itself depends on
  # which unit comes first. The limit must not, because the p-values just
  # below and just above c = 1 do not. Here we swap the rows of each pair.
  swap <- c(2, 1, 4, 3, 6, 5, 8, 7)
  for (method in 1:2) {
    limits <- function(rows, tol) {
      CMRSS::com_block_conf_quant_larger(
        d$z[rows], d$y[rows], d$block[rows], set = "all", alpha = 2 / 16, tol = tol,
        methods.list.all = CMRSS:::polynomial_methods(2:3, rep(2, 4)),
        Z.perm = d$draws[rows, ], comb.method = method, opt.method = "ILP_highs"
      )
    }
    for (tol in c(0.1, 0.01)) {
      expect_equal(limits(1:8, tol), c(rep(-Inf, 6), 1, 1))
      expect_equal(limits(swap, tol), c(rep(-Inf, 6), 1, 1))
    }
  }
})

test_that("the same value of c needs a new solution when k changes", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  d <- sre_pairs()
  # The differences in the four pairs are 1, 2, 3 and 4. With alpha = 5/16
  # we reject for three or four wins. For k = 8 we stop rejecting when the
  # first two pairs have lost, so the limit is 2. For k = 7 one effect can
  # exceed c, which removes one win, and the limit is 1. For k = 6 it
  # removes two, and we never reject.
  expected <- c(rep(-Inf, 6), 1, 2)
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
    expect_equal(limits, c(rep(-Inf, 6), 2, 2))
  }
})

# Record each value of c at which CMRSS solves an optimization problem. The
# problems are grouped by p = 8 - k, the number of effects that may exceed c.
# The real solver still runs, in a private copy of the function.
record_solves <- function(method, indices) {
  d <- sre_pairs()
  fun <- CMRSS:::com_block_conf_quant_larger_trt
  scope <- new.env(parent = environment(fun))
  environment(fun) <- scope
  solved <- vector("list", 3L)
  # The caller is the function of c that the search evaluates.
  scope$solve_optimization <- function(Z, block, weight, coeflists, p, ...) {
    solved[[p + 1L]] <<- c(solved[[p + 1L]], parent.frame()[["c"]])
    CMRSS:::solve_optimization(Z, block, weight, coeflists, p, ...)
  }
  scope$solve_stratum_optimization <- function(coeflist, p, ...) {
    solved[[p + 1L]] <<- c(solved[[p + 1L]], parent.frame()[["c"]])
    CMRSS:::solve_stratum_optimization(coeflist, p, ...)
  }
  limits <- sre_pair_limits(d, method, indices, 5 / 16, fun)
  list(limits = limits, solved = solved)
}

test_that("for each k CMRSS solves at two ends and then at a few values between the differences", {
  skip_if_not_installed("highs")
  setTimeLimit(elapsed = seconds_allowed)
  on.exit(setTimeLimit(elapsed = Inf))
  differences <- 1:4
  for (method in 1:2) {
    for (indices in list(NULL, c(8, 6, 7))) {
      out <- record_solves(method, indices)
      expected <- c(rep(-Inf, 6), 1, 2)
      if (!is.null(indices)) {
        expected <- expected[sort(indices)]
      }
      expect_equal(out$limits, expected)
      # The ends for k = 8 are 1 - 30 - 0.01 and 34 - 0 + 0.01. For the next
      # k the upper end is the limit just found, because the limits cannot
      # decrease as k increases.
      expect_equal(out$solved[[1]][1:2], c(-29.01, 34.01))
      expect_equal(out$solved[[2]][1:2], c(-29.01, 2))
      for (solved in out$solved[1:2]) {
        # Solving twice at the same c for the same k would waste time.
        expect_identical(anyDuplicated(solved), 0L)
        # At a difference two units tie and the row order decides, so the
        # search must use values of c strictly between the differences.
        searched <- solved[-(1:2)]
        expect_false(any(searched %in% differences))
        # A binary search over four differences needs at most three values.
        expect_lte(length(searched), 3L)
      }
      # For k = 6 we do not reject even at the lowest c, so the limit is
      # -Inf and there is nothing to search.
      expect_equal(out$solved[[3]][1], -29.01)
      expect_lte(length(out$solved[[3]]), 2L)
    }
  }
})
