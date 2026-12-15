# Edge cases for exact_order.R. Run from the root of the repository:
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/edge_cases.R <scratch dir>
#   python3 memos/three_ways_to_add_scores_check/exact_order_statistics/check_edge.py <scratch dir>
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))
args <- commandArgs(trailingOnly = TRUE)
scratch <- if (length(args) > 0) { args[1] } else { tempdir() }
set.seed(20261215)

# 1. The highest rank does not decide. At zeta = n/2 the scores of the top
# ranks fall by about exp(-1/2) per rank, and 0.607 + 0.368 + 0.223 > 1.
n <- 100000
fr <- zeta_fraction(50000)
cat("1. n = 100000, zeta = 50000: sign of T({n}) - T({n-1, n-2, n-3}):",
    compare_sets(n, c(n - 1, n - 2, n - 3), fr$a, fr$q),
    "; in doubles the second sum is",
    sum(((n - 1:3) / n)^49999), "times the first\n")

# 2. m = 1 and m = n - 1 with n = 100 at zeta = 50.5, with every set drawn
# twice so that ties occur. With one treated rank r the count at or above
# is the number of draws whose rank is at least r; with one control rank,
# the number whose control rank is at most r.
n <- 100
fr <- zeta_fraction(50.5)
ones <- as.list(rep(1:n, 2))
res <- exact_sort(ones, fr$a, fr$q)
want <- vapply(ones, function(r) { sum(unlist(ones) >= r) }, numeric(1))
cat("2. m = 1:     counts right for", sum(res$at_least == want), "of", length(ones),
    "draws; settled by:", paste(names(table(res$how)), table(res$how), collapse = ", "), "\n")
out_rank <- rep(1:n, 2)
alls <- lapply(out_rank, function(r) { setdiff(n:1, r) })
res <- exact_sort(alls, fr$a, fr$q)
want <- vapply(out_rank, function(r) { sum(out_rank <= r) }, numeric(1))
cat("   m = n - 1: counts right for", sum(res$at_least == want), "of", length(alls),
    "draws; settled by:", paste(names(table(res$how)), table(res$how), collapse = ", "), "\n")

# 3. Sets of different sizes, as in a Z.perm whose columns treat different
# numbers of units. At whole zeta the scores are whole numbers and gmp
# compares the sums exactly; that is the check.
n <- 300
agree <- 0
for (zeta in c(3, 12, 151)) {
  fr <- zeta_fraction(zeta)
  for (i in 1:300) {
    S1 <- sort(sample.int(n, sample(1:20, 1)), decreasing = TRUE)
    S2 <- sort(sample.int(n, sample(1:20, 1)), decreasing = TRUE)
    if (i %% 3 == 0) {
      S2 <- sort(unique(c(setdiff(S1, S1[1]), max(S1[1] - 1, 1))), decreasing = TRUE)  # nearly equal
    }
    exact <- sign(as.numeric(sum(as.bigz(S1)^fr$a) - sum(as.bigz(S2)^fr$a)))
    agree <- agree + (compare_sets(S1, S2, fr$a, fr$q) == exact)
  }
}
cat("3. unequal sizes, zeta 3, 12, 151: agree with exact whole numbers on", agree, "of 900 pairs\n")

# 4. zeta = 1.01: every score is within a factor n^0.01 of every other, so
# no rank can be left out of a comparison. n = 200, m = 100, 3000 draws;
# check_edge.py checks every neighbour with decimal arithmetic.
n <- 200
m <- 100
fr <- zeta_fraction(1.01)
sets <- lapply(1:3000, function(i) { sort(sample.int(n, m), decreasing = TRUE) })
t0 <- Sys.time()
res <- exact_sort(sets, fr$a, fr$q)
cat(sprintf("4. zeta 1.01, n = 200, m = 100, 3000 draws: %.0f s; settled by: %s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            paste(names(table(res$how)), table(res$how), collapse = ", ")))
con <- file(file.path(scratch, "edge_z101.bin"), "wb")
writeBin(as.integer(unlist(sets)), con, size = 4)
close(con)
write.csv(data.frame(draw = res$order, sign_vs_previous = c(NA, res$sign)),
          file.path(scratch, "edge_z101_order.csv"), row.names = FALSE)

# 5. The smallest possible t: the m lowest ranks. Every draw is at least as
# large, and none is equal unless it is the same set.
n <- 1000
m <- 50
fr <- zeta_fraction(500)
sets <- lapply(1:5000, function(i) { sort(sample.int(n, m), decreasing = TRUE) })
res <- exact_sort(sets, fr$a, fr$q)
cat("5. t from ranks 1..50 (n = 1000, zeta = 500): draws at or above t:",
    count_at_least(m:1, res, sets, fr$a, fr$q), "of 5000\n")
