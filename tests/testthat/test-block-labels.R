# Rows 1 and 3 form one pair, rows 2 and 4 the other. Fixing only the
# total of two treated people would permit treating both in a pair.
label_pairs <- function(b) {
  data.frame(y = c(1, 2, 4, 6), z = c(0, 0, 1, 1), b = b)
}

expect_pair_membership <- function(block) {
  # Compare groups in order of first appearance, independent of names.
  expect_false(anyNA(block))
  expect_equal(match(block, unique(block)), c(1, 2, 1, 2))
}

check_block_summary <- function(d) {
  design <- summary_block(d$z, d$b)
  expect_pair_membership(design$block)
  expect_equal(design$nb, c(2, 2))
  expect_equal(design$mb, c(1, 1))
  set.seed(731)
  a <- assign_block(design, null.max = 64L)
  expect_true(all(colSums(a[c(1, 3), ]) == 1))
  expect_true(all(colSums(a[c(2, 4), ]) == 1))
}

test_that("numeric IDs with identical printed text still constrain every draw", {
  check_block_summary(label_pairs(rep(c(1e15, 1e15 + 1), 2)))
})

test_that("the formula preserves each numeric ID before computing ranks", {
  d <- label_pairs(rep(c(1e15, 1e15 + 1), 2))
  expect_pair_membership(parse_cmrss_formula(y ~ z | b, d)$block)
})

test_that("an explicit NA level is a block in the summary and the formula", {
  d <- label_pairs(addNA(rep(c(1, NA), 2)))
  check_block_summary(d)
  expect_pair_membership(parse_cmrss_formula(y ~ z | b, d)$block)
})

test_that("cmrss rejects an actual missing block code", {
  d <- label_pairs(factor(rep(c(1, NA), 2)))
  expect_error(cmrss(y ~ z | b, data = d, set = "treat"), "missing")
})

test_that("ordinary block names and factor order still identify the right rows", {
  d <- label_pairs(factor(rep(c("A", "B"), 2), levels = c("B", "A")))
  parsed <- parse_cmrss_formula(y ~ z | b, d)
  expect_equal(levels(parsed$block), c("B", "A"))
  expect_equal(summary_block(d$z, d$b)$units.block, list(c(2L, 4L), c(1L, 3L)))
  check_block_summary(label_pairs(rep(c("1000000000000000", "1000000000000001"), 2)))
})

# For the hypothesis that all treated effects are at most zero, s = 2
# gives increasing rank scores. The observed assignment treats the higher
# outcome in both pairs. Only that assignment attains the maximum.
check_rank_tail <- function(b) {
  d <- label_pairs(b)
  # Use the known pairs independently of the IDs under study. The
  # higher outcome comes second in each pair, so swapping pair order
  # does not change which draws treat both higher outcomes.
  set.seed(732)
  draws <- assign_block(summary_block(d$z, rep(1:2, 2)), null.max = 128L)
  expect_true(all(colSums(draws[c(1, 3), ]) == 1))
  expect_true(all(colSums(draws[c(2, 4), ]) == 1))
  expected <- mean(colSums(draws != d$z) == 0)
  set.seed(732)
  fit <- cmrss(y ~ z | b, data = d, quantile = 1, c = 0, set = "treat",
               s = 2, nperm = 128L, opt.method = "ILP_highs")
  expect_equal(fit$block_sizes, c(2, 2))
  expect_equal(fit$test$p.value, expected)
}

test_that("cmrss uses the named shares in factor order", {
  skip_if_not_installed("highs")
  d <- label_pairs(factor(rep(c("A", "B"), 2), levels = c("B", "A")))
  set.seed(733)
  fit <- cmrss(y ~ z | b, data = d, set = "treat", tied_share = c(A = 0.2, B = 0.5),
               nperm = 128L, opt.method = "ILP_highs")
  expect_equal(fit$block_names, c("B", "A"))
  expect_equal(fit$tied_share, c(0.5, 0.2))
})

test_that("cmrss computes the paired rank tail with large numeric IDs", {
  skip_if_not_installed("highs")
  check_rank_tail(rep(c(1e15, 1e15 + 1), 2))
})

test_that("cmrss includes the pair identified by an explicit NA level", {
  skip_if_not_installed("highs")
  check_rank_tail(addNA(rep(c(1, NA), 2)))
})
