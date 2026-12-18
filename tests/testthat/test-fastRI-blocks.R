# Compare fastRI and CMRSS with the same installed R and fastRI versions.

# Treat one in each pair, one of three and two of four. Factor order
# differs from row order. Complementing z changes the count in the triple.
blocks <- factor(c("p", "q", "b", "a", "p", "q", "b", "a", "b", "a", "a"),
                 levels = c("a", "b", "q", "p"))
z <- as.integer(1:11 %in% c(5, 6, 9, 10, 11))
y <- c(1, 8, 2, 3, 9, 4, 5, 6, 10, 7, 11)
sizes <- c(4, 3, 2, 2)
polynomial <- CMRSS:::polynomial_methods(c(2, 3), sizes)
stephenson <- CMRSS:::stephenson_methods(c(2, 3), sizes)

test_that("assign_block draws the same columns as fastRI in original unit order", {
  check <- function(Z, strata, sampler, B) {
    design <- CMRSS::summary_block(Z, strata)
    set.seed(821)
    draw <- fastRI::blocked_randomization_batches(
      Z, strata, B, batch_size = B, storage = "double", sampler = sampler
    )
    expected <- draw()
    state <- .Random.seed
    set.seed(821)
    observed <- CMRSS::assign_block(design, null.max = B)
    expect_identical(observed, expected)
    expect_identical(.Random.seed, state)
    expect_identical(dim(observed), c(length(Z), B))
    expect_type(observed, "double")
    expect_true(all(observed %in% 0:1))
    for (rows in split(seq_along(Z), strata)) {
      expect_true(all(colSums(observed[rows, , drop = FALSE]) == sum(Z[rows])))
    }
  }
  check(z, blocks, "cpp_pairs", 10000L)
  check(1 - z, blocks, "cpp_pairs", 1L)
  # A fixed stratum contributes its original labels to every column.
  # Test fixed strata only for assignments, not standardized statistics.
  check(c(z, 0, 0, 1, 1), factor(c(as.character(blocks), "c", "c", "t", "t")),
        "cpp_pairs", 101L)
  check(c(rep(0:1, 32), rep(0:1, c(7, 53))), rep(1:2, c(64, 60)), "cpp", 101L)
})

test_that("both scoring functions use one sequence across batch boundaries", {
  skip_if_not_installed("testthat", "3.2.0")
  original <- fastRI::blocked_randomization_batches
  widths <- integer()
  starts <- 0L
  batches <- list()
  record <- function(treatment, strata, nperm, batch_size, storage = "double",
                     sampler = "R") {
    # Other samplers can give identical columns in small strata.
    expect_identical(sampler, "cpp_pairs")
    starts <<- starts + 1L
    next_draw <- original(treatment, strata, nperm, batch_size, storage, sampler)
    function(...) {
      batch <- next_draw(...)
      if (!is.null(batch)) {
        expect_type(batch, "integer")
        batches[[length(batches) + 1L]] <<- batch
        widths <<- c(widths, ncol(batch))
      }
      batch
    }
  }
  local_mocked_bindings(blocked_randomization_batches = record, .package = "fastRI")

  check <- function(score, methods, Z, strata, weights, sampler) {
    set.seed(822)
    draw <- original(Z, strata, 10000L, batch_size = 10000L,
                     storage = "integer", sampler = sampler)
    supplied <- draw()
    state <- .Random.seed
    # Replay uses the actual matrix width. Repeated and reordered
    # columns must stay in order even if both scoring paths sort.
    starts <<- 0L
    replay <- function(A) {
      score(Z, strata, methods, weight = weights, null.max = 7L, Z.perm = A)
    }
    set.seed(823)
    before <- .Random.seed
    expected <- replay(supplied)
    index <- c(14L, 1L, 7L, 14L, 10L, 12L)
    one <- vapply(index, function(j) {
      replay(supplied[, j, drop = FALSE])
    }, numeric(1))
    expect_gt(length(unique(one)), 1L)
    expect_equal(expected[index], one, tolerance = 1e-12)
    expect_equal(replay(supplied[, index]), one, tolerance = 1e-12)
    expect_identical(starts, 0L)
    expect_identical(.Random.seed, before)
    expect_length(expected, ncol(supplied))
    expect_true(all(is.finite(expected)))
    for (width in c(3333L, 10000L)) {
      starts <<- 0L
      widths <<- integer()
      batches <<- list()
      set.seed(822)
      actual <- score(Z, strata, methods, weight = weights,
                      null.max = 10000L, chunk_size = width)
      expect_identical(.Random.seed, state)
      expect_equal(actual, expected, tolerance = 1e-12)
      expect_identical(starts, 1L)
      target <- if (width == 3333L) { c(3333L, 3333L, 3333L, 1L) } else { 10000L }
      expect_identical(widths, target)
      # Two assignments can give the same score. Check each column too.
      expect_identical(do.call(cbind, batches), supplied)
    }
  }
  for (score in list(CMRSS:::com_null_dist_block, CMRSS:::com_null_dist_block_stratum)) {
    check(score, polynomial, z, blocks, c(2, 1, 1, 1), "cpp_pairs")
    check(score, polynomial, 1 - z, blocks, c(2, 2, 1, 1), "cpp_pairs")
    check(score, CMRSS:::polynomial_methods(2:3, c(4, 6)), rep(0:1, 5),
          factor(rep(1:2, c(4, 6))), c(2, 3), "cpp")
  }
  check(CMRSS:::com_null_dist_block, stephenson, z, blocks, c(2, 1, 1, 1), "cpp_pairs")
})

test_that("cmrss uses four fresh samples for the two tests and both sets of limits", {
  skip_if_not_installed("highs")
  skip_if_not_installed("testthat", "3.2.0")
  B <- 10000L
  set.seed(824)
  draws <- lapply(list(z, 1 - z, z, 1 - z), function(Z) {
    draw <- fastRI::blocked_randomization_batches(
      Z, blocks, B, batch_size = B, storage = "integer", sampler = "cpp_pairs"
    )
    draw()
  })
  state <- .Random.seed
  # Use only the existing CMRSS supplied-assignment and supplied-null
  # interfaces for the reference. With quantile 1 the index in each
  # treated-only test is the number of units coded 1 on that side.
  side <- function(Z, Y, test_draws, limit_draws) {
    weight <- CMRSS::summary_block(Z, blocks)$mb
    null <- CMRSS:::com_null_dist_block(Z, blocks, polynomial, weight = weight,
                                         Z.perm = test_draws)
    p <- CMRSS::pval_comb_block(
      Z, Y, k = sum(Z), c = 0, block = blocks, methods.list.all = polynomial,
      stat.null = null, opt.method = "ILP_highs", statistic = FALSE
    )
    lower <- CMRSS::com_block_conf_quant_larger(
      Z, Y, blocks, set = "treat", methods.list.all = polynomial,
      Z.perm = limit_draws, alpha = 0.05, tol = 0.01, opt.method = "ILP_highs"
    )
    list(p = p, lower = lower)
  }
  tr <- side(z, y, draws[[1]], draws[[3]])
  co <- side(1 - z, -y, draws[[2]], draws[[4]])
  expect_identical(.Random.seed, state)
  expected <- min(1, 2 * min(tr$p, co$p))
  expect_gt(expected, 0)
  expect_lt(expected, 1)
  expect_true(any(is.finite(tr$lower)) && any(is.finite(co$lower)))
  # Confirm this fixture detects reusing either test sample below.
  for (side_result in list(side(z, y, draws[[1]], draws[[1]]),
                           side(1 - z, -y, draws[[2]], draws[[2]]))) {
    expect_true(any(is.finite(side_result$lower)))
  }
  analyze <- function() {
    CMRSS::cmrss(y ~ z | blocks, data = data.frame(y, z, blocks),
                 quantile = 1, c = 0, set = "all", scores = "polynomial",
                 s = c(2, 3), alpha = 0.1, tol = 0.01, nperm = B,
                 opt.method = "ILP_highs")
  }
  # Doubling the smaller p-value can hide an error on the other side.
  individual <- numeric()
  original_test <- CMRSS::pval_comb_block
  record_test <- function(...) {
    value <- original_test(...)
    individual <<- c(individual, value)
    value
  }
  local_mocked_bindings(pval_comb_block = record_test, .package = "CMRSS")
  set.seed(824)
  fit <- analyze()
  expect_identical(.Random.seed, state)
  expect_identical(individual, c(tr$p, co$p))
  expect_identical(fit$bounds$k, seq_along(z))
  expect_identical(fit$test$p.value, expected)
  expect_identical(fit$bounds$lower, sort(c(tr$lower, co$lower)))

  # Keep both test samples but make every limit draw maximize the
  # within-block ranks. Every lower limit must now be unbounded.
  # Reusing either test sample for a limit would leave a finite bound.
  draws[[3]] <- matrix(z, nrow = length(z), ncol = B)
  control_top <- as.integer(1:11 %in% c(5, 6, 7, 9, 10, 11))
  draws[[4]] <- matrix(control_top, nrow = length(z), ncol = B)
  i <- 0L
  fixed <- function(treatment, strata, nperm, batch_size, ...) {
    i <<- i + 1L
    expect_equal(nperm, B)
    expect_identical(as.character(strata), as.character(blocks))
    counts <- vapply(split(treatment, blocks), sum, numeric(1))
    target <- if (i %% 2L == 1L) { c(2, 1, 1, 1) } else { c(2, 2, 1, 1) }
    expect_equal(unname(counts), target)
    fastRI::assignment_batches(draws[[i]], batch_size)
  }
  local_mocked_bindings(blocked_randomization_batches = fixed, .package = "fastRI")
  individual <- numeric()
  changed <- analyze()
  expect_identical(individual, c(tr$p, co$p))
  expect_identical(i, 4L)
  expect_identical(changed$test$p.value, expected)
  expect_identical(changed$bounds$lower, rep(-Inf, length(z)))
})

test_that("both combination orders include ties at the largest paired statistic", {
  skip_if_not_installed("highs")
  # Each pair has one treated unit. Both scores increase with rank.
  # Only treating both higher outcomes ties the observed maximum.
  b <- factor(c(1, 2, 1, 2))
  Z <- c(0, 0, 1, 1)
  Y <- c(1, 3, 2, 4)
  methods <- CMRSS:::polynomial_methods(2:3, c(2, 2))
  B <- 10000L
  set.seed(825)
  draw <- fastRI::blocked_randomization_batches(
    Z, b, B, batch_size = B, storage = "integer", sampler = "cpp_pairs"
  )
  columns <- draw()
  hits <- columns[3, ] == 1L & columns[4, ] == 1L
  # CMRSS 0.3.1 uses the share among the random draws alone.
  expected <- sum(hits) / B
  expect_gt(expected, 0)
  expect_lt(expected, 1)
  for (order in 1:2) {
    set.seed(825)
    actual <- CMRSS::pval_comb_block(
      Z, Y, sum(Z), 0, b, methods, null.max = B, comb.method = order,
      opt.method = "ILP_highs", statistic = FALSE
    )
    expect_identical(actual, expected)
  }
})

test_that("replaying a supplied null requires no new draws or change of RNG", {
  skip_if_not_installed("highs")
  skip_if_not_installed("testthat", "3.2.0")
  # A caller can replay old draws even when R would use an incompatible
  # sampling method for new ones. No sampler should be initialized.
  local_mocked_bindings(blocked_randomization_batches = function(...) {
    stop("unexpected new sample")
  }, .package = "fastRI")
  previous <- RNGkind()
  on.exit(do.call(RNGkind, as.list(previous)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  set.seed(826)
  before <- .Random.seed
  for (order in 1:2) {
    p <- CMRSS::pval_comb_block(
      z, y, sum(z), 0, blocks, polynomial, stat.null = c(-Inf, Inf, Inf),
      null.max = 99L, comb.method = order, opt.method = "ILP_highs",
      statistic = FALSE
    )
    expect_identical(p, 2 / 3)
  }
  expect_identical(.Random.seed, before)
})
