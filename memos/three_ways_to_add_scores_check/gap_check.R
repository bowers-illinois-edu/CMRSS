# For each value of zeta in the 60-unit test bed: the smallest nonzero
# difference between two computed whole-number test statistics, against the
# largest possible error from the dropped digits in a comparison of two sums.
suppressMessages(library(gmp))
source("memos/three_ways_to_add_scores_check/whole_roots.R")
n <- 60; m <- 2
pairs <- combn(n, 2)
multiplier <- function(r, a, q) {
  t <- as.bigz(1)
  if (r > 1) {
    f <- table(as.character(factorize(r)))
    for (p in names(f)) { t <- t * as.bigz(p)^((a * as.integer(f[[p]])) %/% q) }
  }
  t
}
for (zeta in c(1.01, 1.503, 2.472, 4.379, 8.128, 15.501, 29.5, 1.5)) {
  e <- as.bigq(round((zeta - 1) * 1000), 1000)
  a <- as.integer(numerator(e)); q <- as.integer(denominator(e))
  S <- whole_scores(n, m, a, q)
  tt <- do.call(c, lapply(1:n, function(r) { multiplier(r, a, q) }))
  stat <- S[pairs[1, ]] + S[pairs[2, ]]
  key <- as.character(stat); key <- paste0(strrep("0", max(nchar(key)) - nchar(key)), key)
  o <- order(key, method = "radix")
  sorted <- stat[o]
  d <- sorted[-1] - sorted[-length(sorted)]
  d <- d[d > 0]
  bound <- 2 * sum(sort(as.numeric(tt), decreasing = TRUE)[1:2])
  cat(sprintf("zeta %-6s  log2(smallest nonzero gap / error bound) = %.0f\n", zeta,
              log2(as.numeric(min(d))) - log2(bound)))
}
