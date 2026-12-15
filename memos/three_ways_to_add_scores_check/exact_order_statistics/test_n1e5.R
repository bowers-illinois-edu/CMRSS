# n = 100,000 units, 100,000 drawn assignments, m = 100 and m = 1,000
# treated, zeta = 50000 (and 23238.89, a 100th root): sort the drawn
# statistics with exact_order.R and write what check_n1e5.py needs to check
# the order independently with Python's decimal module.
#
# Run from the root of the repository (about 10 minutes):
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/test_n1e5.R <scratch dir>
#   python3 memos/three_ways_to_add_scores_check/exact_order_statistics/check_n1e5.py <scratch dir>
# The draws (up to 400 MB) go to the scratch directory, not the repository.
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))
args <- commandArgs(trailingOnly = TRUE)
scratch <- if (length(args) > 0) { args[1] } else { tempdir() }

# treated_ranks_under_hypothesis() from the package source, read only.
pkg <- new.env()
sys.source("R/CMRSS_CRE.R", envir = pkg)
sys.source("R/whole_sums.R", envir = pkg)

n <- 100000
N <- 100000
cases <- list(list(m = 100, zeta = 50000), list(m = 1000, zeta = 50000),
              list(m = 100, zeta = 23238.89), list(m = 1000, zeta = 23238.89))
for (case in cases) {
  m <- case$m
  fr <- zeta_fraction(case$zeta, places = 2)
  # Draws as CMRSS makes them: one sample.int(n, m) for each assignment.
  set.seed(20261214 + m)
  sets <- lapply(seq_len(N), function(i) { sort(sample.int(n, m), decreasing = TRUE) })
  t0 <- Sys.time()
  res <- exact_sort(sets, fr$a, fr$q)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tab <- table(res$how)
  cat(sprintf("zeta %s, m = %d (a/q = %d/%d): %.0f s, repairs %d, neighbours settled by: %s\n",
              format(case$zeta), m, fr$a, fr$q, secs, res$repairs,
              paste(names(tab), tab, sep = " ", collapse = ", ")))

  # The observed statistic under a hypothesis. Outcomes are the ranks; the
  # first m units are treated, with an effect of 1000 added. With k small
  # most treated units may have any effect, so min_stat() gives them the
  # lowest ranks and t is small.
  Y <- c(seq_len(n) + 0.5)
  Z <- c(rep(1, m), rep(0, n - m))
  Y[Z == 1] <- Y[Z == 1] + 1000.25  # no outcome equals another
  for (k in c(n - m + 1, n - m %/% 2, n)) {
    S_obs <- sort(pkg$treated_ranks_under_hypothesis(Z, Y, k, c = 0), decreasing = TRUE)
    count <- count_at_least(S_obs, res, sets, fr$a, fr$q)
    # Check the halving against a direct count with the exact comparison
    # on 2,000 draws chosen at random: the share at or above t among them
    # must match the share implied by the position of t in the sorted list.
    pick <- sample.int(N, 2000)
    direct <- vapply(pick, function(i) { compare_sets(sets[[i]], S_obs, fr$a, fr$q) >= 0 }, logical(1))
    rank_pos <- match(pick, res$order)
    implied <- rank_pos > N - count
    cat(sprintf("   k = %6d: t from ranks %d..%d (top %d); draws at or above t: %d; ",
                k, min(S_obs), max(S_obs), max(S_obs), count),
        sprintf("direct check on 2000 draws agrees: %s\n", all(direct == implied)))
  }
  tag <- sprintf("m%d_z%s", m, gsub("\\.", "p", format(case$zeta)))
  if (case$zeta == 50000 || !file.exists(file.path(scratch, sprintf("draws_m%d.bin", m)))) {
    con <- file(file.path(scratch, sprintf("draws_m%d.bin", m)), "wb")
    writeBin(as.integer(unlist(sets)), con, size = 4)
    close(con)
  }
  write.csv(data.frame(position = seq_len(N), draw = res$order,
                       sign_vs_previous = c(NA, res$sign), how = c(NA, res$how)),
            file.path(scratch, sprintf("order_%s.csv", tag)), row.names = FALSE)
}
