# We use fastRI for finite samples. CMRSS still computes the test on
# supplied assignments and lists all assignments when nperm is infinite.
test_that("complete draws preserve treatment counts and fastRI's draw order", {
  check <- function(n, m, B) {
    set.seed(901)
    expected <- fastRI::complete_randomization_batches(
      n, m, B, batch_size = B, sampler = "cpp_rule"
    )()
    state <- .Random.seed
    set.seed(901)
    actual <- assign_CRE(n, m, B)
    expect_identical(actual, expected)
    expect_identical(.Random.seed, state)
    expect_type(actual, "double")
    expect_true(all(actual %in% 0:1))
    expect_true(all(colSums(actual) == m))
  }
  # Below and above half treated, including a single column and a single row.
  check(1, 1, 1L)
  check(9, 1, 1L)
  check(9, 8, 73L)
  for (m in c(1, 40, 50, 60, 99)) {
    check(100, m, 101L)
  }
  check(64, 24, 10000L)
})

test_that("one sample supplies every score in order across batch boundaries", {
  n <- 80L
  B <- 101L
  methods <- list(list(name = "Wilcoxon", scale = FALSE),
                  list(name = "Stephenson", s = 4, scale = FALSE),
                  list(name = "Polynomial", r = 2.5, std = TRUE, scale = FALSE),
                  list(name = "Polynomial", r = 0.5, std = TRUE, scale = FALSE))
  for (m in c(1L, 30L, 50L)) {
    set.seed(903)
    A <- fastRI::complete_randomization_batches(
      n, m, B, batch_size = B, sampler = "cpp_rule"
    )()
    state <- .Random.seed
    # With a fractional score CMRSS also has to handle ordinary R sums.
    scores <- vapply(methods, function(method) { rank_score(n, method) }, numeric(n))
    expected <- crossprod(scores, A)
    shares <- comb_null_dist_cre(n, m, methods, Z.perm = A)
    expect_identical(.Random.seed, state)
    for (width in c(1L, 25L, B)) {
      set.seed(903)
      single <- null_dist(n, m, score = scores[, 4], nperm = B, chunk_size = width)
      expect_identical(.Random.seed, state)
      expect_equal(single, expected[4, ], tolerance = 1e-12)
      set.seed(903)
      multiple <- null_dist_multiple(n, m, methods, B, chunk_size = width)
      expect_identical(.Random.seed, state)
      expect_equal(multiple, expected, tolerance = 1e-12)
      set.seed(903)
      null <- CMRSS:::null_stats_cre(n, m, methods, B, chunk_size = width)
      expect_identical(.Random.seed, state)
      expect_identical(comb_null_dist_cre(n, m, methods, stat.null.mult = null), shares)
    }
  }
})

test_that("the upper tail includes equal sums and repeated assignments", {
  # Ranks 8 and 9 give a sum of 17. Both (7, 10) and (8, 9) tie.
  z <- as.numeric(1:10 %in% 8:9)
  y <- 1:10
  wilcoxon <- list(name = "Wilcoxon", scale = FALSE)
  methods <- list(wilcoxon, list(name = "Stephenson", s = 4, scale = FALSE),
                  list(name = "Polynomial", r = 3, std = TRUE, scale = FALSE))
  B <- 401L
  set.seed(904)
  A <- fastRI::complete_randomization_batches(
    10, 2, B, batch_size = B, sampler = "cpp_rule"
  )()
  sums <- as.vector(crossprod(y, A))
  expect_true(any(sums == 17) && any(sums > 17) && any(sums < 17))
  set.seed(904)
  expect_identical(CMRSS:::pval_cre(z, y, 10, 0, wilcoxon, nperm = B),
                   sum(sums >= 17) / B)
  # Subtracting 1 ties the treated outcome 8 with the control outcome 7.
  # CMRSS gives the earlier row the lower rank, even after reversal.
  expect_true(any(sums == 16))
  for (rows in list(1:10, 10:1)) {
    threshold <- if (rows[1] == 1) { 17 } else { 16 }
    set.seed(904)
    p <- CMRSS:::pval_cre(z[rows], y[rows], 10, 1, wilcoxon, nperm = B)
    expect_identical(p, sum(sums >= threshold) / B)
  }
  # Independent whole-number arithmetic for the combination, also
  # when the hypothesis allows one treated unit an unrestricted effect.
  for (k in 9:10) {
    expected <- ref_combined_count(z, y, k, 0, methods, A) / B
    set.seed(904)
    expect_equal(comb_p_val_cre(z, y, k, 0, methods, nperm = B), expected,
                 tolerance = 1e-14)
  }
})

test_that("fixed assignments, supplied columns and enumeration consume no draws", {
  set.seed(905)
  state <- .Random.seed
  for (m in c(0, 6)) {
    expect_identical(assign_CRE(6, m, 7), matrix(as.numeric(m == 6), 6, 7))
    expect_equal(null_dist(6, m, score = 1:6, nperm = 7), rep(if (m == 6) { 21 } else { 0 }, 7))
  }
  all <- combn(6, 2, FUN = function(pair) { as.numeric(1:6 %in% pair) })
  expect_identical(assign_CRE(6, 2, Inf), all)
  w <- list(name = "Wilcoxon", scale = FALSE)
  z <- as.numeric(1:6 %in% 5:6)
  expect_equal(comb_p_val_cre(z, 1:6, 6, 0, list(w), nperm = Inf), 1 / 15)
  # Columns 15 and 1 treat the top and bottom two ranks respectively.
  A <- all[, c(15, 1, 15, 2)]
  expect_identical(null_dist(6, 2, w, nperm = 83, Z.perm = A), c(11, 3, 11, 4))
  expect_identical(comb_p_val_cre(z, 1:6, 6, 0, list(w), Z.perm = A, nperm = 83), 0.5)
  expect_identical(.Random.seed, state)
})

test_that("scoring a large experiment uses bounded batches shared by scores", {
  skip_if_not_installed("testthat", "3.2.0")
  # At the caller's default of 1,000 draws per batch, 2,101 rows and
  # 501 draws exceed fastRI's usual one million entries per matrix.
  original <- fastRI::complete_randomization_batches
  widths <- integer()
  record <- function(n, m, nperm, batch_size = max(1, floor(1e6 / n)),
                     storage = "double", sampler = "R") {
    expect_identical(sampler, "cpp_rule")
    draw <- original(n, m, nperm, batch_size, storage, sampler)
    function(...) {
      A <- draw(...)
      if (!is.null(A)) {
        widths <<- c(widths, ncol(A))
      }
      A
    }
  }
  local_mocked_bindings(complete_randomization_batches = record, .package = "fastRI")
  n <- 2101L
  B <- 501L
  methods <- list(list(name = "Polynomial", r = 2, std = TRUE, scale = FALSE),
                  list(name = "Wilcoxon", scale = FALSE))
  set.seed(908)
  single <- function(n, m, methods, nperm) {
    null_dist(n, m, methods[[1]], nperm = nperm)
  }
  for (f in list(single, null_dist_multiple, CMRSS:::null_stats_cre)) {
    widths <- integer()
    result <- f(n, 5, methods, nperm = B)
    expect_equal(sum(widths), B)
    expect_gt(length(widths), 1L)
    expect_true(all(widths > 0L & widths * n <= 1e6))
  }
})

test_that("the old Stephenson example also agrees on current fastRI draws", {
  e <- sixty_units()
  methods <- list(stephenson(2), stephenson(e$s))
  B <- 2500L
  set.seed(20261213)
  A <- fastRI::complete_randomization_batches(
    e$n, 2, B, batch_size = B, sampler = "cpp_rule"
  )()
  set.seed(20261213)
  p <- CMRSS:::pval_cre(e$Z, e$Y, e$n, 0, methods[[2]], nperm = B)
  expect_equal(p * B, ref_count(e$Z, e$Y, e$n, 0, methods[[2]], A))
  set.seed(20261213)
  combined <- comb_p_val_cre(e$Z, e$Y, e$n, 0, methods, nperm = B)
  expect_equal(combined * B, ref_combined_count(e$Z, e$Y, e$n, 0, methods, A))
})

test_that("Rounding prevents new random draws but allows supplied and exhaustive tests", {
  previous <- RNGkind()
  on.exit(do.call(RNGkind, as.list(previous)), add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  set.seed(909)
  state <- .Random.seed
  w <- list(name = "Wilcoxon", scale = FALSE)
  z <- as.numeric(1:6 %in% 5:6)
  expect_error(assign_CRE(6, 2, 11), "Rejection")
  expect_error(comb_p_val_cre(z, 1:6, 6, 0, list(w), nperm = 11), "Rejection")
  A <- assign_CRE(6, 2, Inf)
  expect_equal(comb_p_val_cre(z, 1:6, 6, 0, list(w), Z.perm = A, nperm = 11), 1 / 15)
  expect_equal(comb_p_val_cre(z, 1:6, 6, 0, list(w), nperm = Inf), 1 / 15)
  expect_identical(.Random.seed, state)
})
