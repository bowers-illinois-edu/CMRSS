# Two checks of paths the other tests do not reach.
#   1. count_at_least(), the halving search that gives the count for an
#      observed t, against exact_sort()'s counts: at n = 60, m = 2, every
#      assignment taken as t at all eight values of zeta of test_n60.R.
#      test_n60.R checked those counts against 120 digits.
#   2. Ties on paper with a > 1: at zeta = 2.5 (p = 3/2),
#      144^1.5 + 1^1.5 = 1728 + 1 = 729 + 1000 = 81^1.5 + 100^1.5.
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/count_and_ties.R
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))

n <- 60
pairs <- combn(n, 2)
sets <- lapply(seq_len(ncol(pairs)), function(i) { sort(pairs[, i], decreasing = TRUE) })
for (zeta in c(1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, 1.5)) {
  fr <- zeta_fraction(zeta, places = 3)
  res <- exact_sort(sets, fr$a, fr$q)
  by_search <- vapply(sets, function(s) { count_at_least(s, res, sets, fr$a, fr$q) }, numeric(1))
  cat(sprintf("1. zeta %7.3f: count_at_least() equals the sorted count for %d of %d assignments\n",
              zeta, sum(by_search == res$at_least), length(sets)))
}

fr <- zeta_fraction(2.5)
cat("2. zeta 2.5: {144, 1} against {100, 81}:", compare_sets(c(144, 1), c(100, 81), fr$a, fr$q), "\n")
cat("   zeta 2.5: {144, 2} against {100, 81}:", compare_sets(c(144, 2), c(100, 81), fr$a, fr$q), "\n")
cat("   zeta 2.5: {144, 1} against {100, 80}:", compare_sets(c(144, 1), c(100, 80), fr$a, fr$q), "\n")
# A tie spread over two roots. With r = w u^2, r^1.5 = u^3 w^1.5. In the
# group w = 1: 12^3 + 1^3 = 9^3 + 10^3 (ranks 144, 1 against 81, 100). In
# the group w = 2 the same cubes: ranks 288, 2 against 162, 200.
cat("   zeta 2.5: two-root tie {288, 144, 2, 1} against {200, 162, 100, 81}:",
    compare_sets(c(288, 144, 2, 1), c(200, 162, 100, 81), fr$a, fr$q), "\n")
cat("   zeta 2.5: near miss {288, 144, 2, 1} against {200, 163, 100, 81}:",
    compare_sets(c(288, 144, 2, 1), c(200, 163, 100, 81), fr$a, fr$q), "\n")
cat("   zeta 2.5: one group ties, the other does not, {288, 144, 1} against {200, 100, 81}:",
    compare_sets(c(288, 144, 1), c(200, 100, 81), fr$a, fr$q), "\n")
