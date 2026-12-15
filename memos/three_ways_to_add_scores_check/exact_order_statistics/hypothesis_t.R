# The observed statistic t under the hypothesis step of min_stat(): the
# treated units that may have any effect take the lowest ranks. n = 100,000,
# m = 1,000, zeta = 50000, 100,000 draws. For several k the script finds the
# number of draws at or above t by halving the sorted draws, and writes t's
# ranks and the two draws on either side of t for check_hypothesis_t.py.
#
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/hypothesis_t.R <scratch dir>
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))
args <- commandArgs(trailingOnly = TRUE)
scratch <- if (length(args) > 0) { args[1] } else { tempdir() }
pkg <- new.env()
sys.source("R/CMRSS_CRE.R", envir = pkg)
sys.source("R/whole_sums.R", envir = pkg)

n <- 100000
N <- 100000
m <- 1000
fr <- zeta_fraction(50000)
set.seed(20261214 + m)   # the same draws as test_n1e5.R
sets <- lapply(seq_len(N), function(i) { sort(sample.int(n, m), decreasing = TRUE) })
res <- exact_sort(sets, fr$a, fr$q)

# Outcomes: a random order of the units, with treated outcomes raised by
# 60 places, so that with no unit exempt t sits high but inside the draws.
set.seed(7)
Z <- numeric(n)
Z[sample.int(n, m)] <- 1
Y <- sample.int(n) + 0.5
Y[Z == 1] <- Y[Z == 1] + 60.25
lines <- character(0)
for (k in c(n, n - 3, n - 10, n - 100, n - m + 1)) {
  S_obs <- sort(pkg$treated_ranks_under_hypothesis(Z, Y, k, c = 0), decreasing = TRUE)
  count <- count_at_least(S_obs, res, sets, fr$a, fr$q)
  below <- if (count < N) { res$order[N - count] } else { NA }
  above <- if (count > 0) { res$order[N - count + 1] } else { NA }
  cat(sprintf("k = %6d: t's three highest ranks %s; draws at or above t: %d\n",
              k, paste(S_obs[1:3], collapse = ", "), count))
  lines <- c(lines, paste(k, count, paste(S_obs, collapse = " "),
                          if (is.na(below)) { "NA" } else { paste(sets[[below]], collapse = " ") },
                          if (is.na(above)) { "NA" } else { paste(sets[[above]], collapse = " ") },
                          sep = ";"))
}
writeLines(lines, file.path(scratch, "hypothesis_t.txt"))
