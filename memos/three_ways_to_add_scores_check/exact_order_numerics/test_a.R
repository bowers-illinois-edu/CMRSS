# Test (a): the 14,160 cases of every_assignment.R (n = 60, m = 2, eight
# degrees, each of the 1770 assignments taken in turn as the observed one).
#
# For each degree this script orders the 1770 statistics with
# order_exact() and counts, for each assignment, the assignments at or
# above it. It counts a second time through count_at_least(), the route
# that an observed statistic takes against sorted draws. check_a.py then
# compares both counts with the counts from 120-digit arithmetic.
#
# Run from this folder:
#   Rscript test_a.R && python3 check_a.py

source("exact_order.R")

n <- 60
pairs <- combn(n, 2)
# Columns sorted from largest rank to smallest.
Rm <- rbind(pairs[2, ], pairs[1, ])
storage.mode(Rm) <- "integer"
degrees <- c(1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, 1.5)

rows <- list()
for (degree in degrees) {
  ctx <- make_context(n, degree, digits = 3)
  t0 <- proc.time()[["elapsed"]]
  store <- matrix_store(n, Rm, list(ctx))
  ord <- order_exact(store, ctx)
  by_order <- counts_at_least(ord$grp)
  prep <- prepare_queries(store, ord)
  by_query <- vapply(seq_len(ncol(Rm)), function(d) {
    count_at_least(Rm[, d], prep, ctx)
  }, numeric(1))
  secs <- proc.time()[["elapsed"]] - t0
  st <- as.list(ctx$stats)
  cat(sprintf("degree %6.3f  a/q = %d/%d  pieces at level 0: %d (%d draws)  exact_cmp calls: %d  ties on paper found: %d  %.1f s\n",
              degree, ctx$a, ctx$q, st$pieces_level0, st$draws_in_pieces_level0,
              as.integer(get0("exact_cmp", envir = ctx$stats, inherits = FALSE, ifnotfound = 0)),
              as.integer(get0("ties_on_paper", envir = ctx$stats, inherits = FALSE, ifnotfound = 0)),
              secs))
  rows[[length(rows) + 1L]] <- data.frame(degree = degree, low = pairs[1, ],
                                          high = pairs[2, ],
                                          by_order = by_order,
                                          by_query = by_query)
}
out <- do.call(rbind, rows)
write.csv(out, "test_a_counts.csv", row.names = FALSE)
cat("by_order and by_query disagree in", sum(out$by_order != out$by_query),
    "of", nrow(out), "cases\n")
