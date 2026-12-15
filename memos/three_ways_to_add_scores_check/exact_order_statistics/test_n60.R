# Every assignment of 2 treated among 60, at the eight values of zeta of
# memos/three_ways_to_add_scores_check/every_assignment.R. Each of the 1770
# assignments is taken in turn as the observed one; its count is the number
# of assignments whose statistic is at least as large. check_n60.py
# compares the counts with 120-digit arithmetic.
#
# Run from the root of the repository:
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/test_n60.R
#   python3 memos/three_ways_to_add_scores_check/exact_order_statistics/check_n60.py
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))

n <- 60
pairs <- combn(n, 2)
sets <- lapply(seq_len(ncol(pairs)), function(i) { sort(pairs[, i], decreasing = TRUE) })
zetas <- c(1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, 1.5)

rows <- list()
for (zeta in zetas) {
  fr <- zeta_fraction(zeta, places = 3)
  t0 <- Sys.time()
  res <- exact_sort(sets, fr$a, fr$q)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("zeta %7.3f  a/q = %d/%d  ties between neighbours %4d  settled by: %s  repairs %d  (%.1f s)\n",
              zeta, fr$a, fr$q, sum(res$sign == 0),
              paste(names(table(res$how)), table(res$how), sep = " ", collapse = ", "),
              res$repairs, secs))
  rows[[length(rows) + 1]] <- data.frame(zeta = zeta, low = pairs[1, ], high = pairs[2, ],
                                         at_least = res$at_least)
}
out <- do.call(rbind, rows)
write.csv(out, file.path(here, "n60_counts.csv"), row.names = FALSE)

# The tie the memo names: sqrt(1) + sqrt(36) = sqrt(4) + sqrt(25).
fr <- zeta_fraction(1.5, places = 3)
cat("zeta 1.5: compare {36, 1} with {25, 4}:", compare_sets(c(36, 1), c(25, 4), fr$a, fr$q), "\n")
cat("zeta 1.5: compare {36, 1} with {25, 3}:", compare_sets(c(36, 1), c(25, 3), fr$a, fr$q), "\n")
