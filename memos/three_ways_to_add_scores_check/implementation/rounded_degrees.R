# Scratch: the deck's rule for the default values of zeta, rounded to two
# decimals (Jake, 2026-12-14), to see what the tests of
# test-cmrss-default-degrees.R will meet. Not package code.
largest <- ((1 + sqrt(1 - 0.98^2)) / 0.98)^4
rule <- function(highest, b = 0, K = NULL, round_lowest_first = FALSE) {
  lowest <- if (b > 0) { max(1.01, (1 + 1 / log(1 / b)) / 2) } else { 1.01 }
  if (lowest >= highest) { return(highest) }
  if (round_lowest_first) { lowest <- round(lowest, 2) }
  span <- (2 * highest - 1) / (2 * lowest - 1)
  if (is.null(K)) { K <- ceiling(log(span) / log(largest)) + 1 }
  rho <- span^(1 / (K - 1))
  d <- ((2 * lowest - 1) * rho^(0:(K - 1)) + 1) / 2
  d[K] <- highest
  list(unrounded = d, rounded = round(d, 2), rho = rho, K = K)
}
ratios <- function(d) { (2 * d[-1] - 1) / (2 * d[-length(d)] - 1) }
lowest_correlation <- function(degrees, n) {
  u <- seq_len(n) / (n + 1)
  x <- seq(log(2 * degrees[1] - 1), log(2 * degrees[length(degrees)] - 1), length.out = 300)
  between <- (exp(x) + 1) / 2
  min(vapply(between, function(d) {
    max(vapply(degrees, function(s) { cor(u^(d - 1), u^(s - 1)) }, numeric(1)))
  }, numeric(1)))
}
cat(sprintf("largest ratio allowed %.9f\n", largest))
for (n in c(8, 12, 30, 60, 233, 290, 1000, 1452, 104000)) {
  r <- rule(n / 2)
  cat(sprintf("n %6d K %2d rho %.6f max rounded ratio %.6f %s  lowest cor rounded %s\n", n, r$K, r$rho,
              max(ratios(r$rounded)), if (max(ratios(r$rounded)) > largest + 1e-9) { "ABOVE" } else { "ok" },
              if (n <= 1452) { format(round(lowest_correlation(r$rounded, n), 5)) } else { "-" }))
}
cat("n 1000 rounded:", rule(500)$rounded, "\n")
cat("signif 3 of unrounded:", signif(rule(500)$unrounded, 3), "\n")
for (b in c(0.4, 0.6, 0.8)) {
  for (first in c(FALSE, TRUE)) {
    r <- rule(500, b = b, round_lowest_first = first)
    cat(sprintf("n 1000 b %.1f round lowest first %s: K %d max rounded ratio %.6f, set %s\n", b, first, r$K,
                max(ratios(r$rounded)), paste(r$rounded, collapse = " ")))
  }
}
# Strata of 10, 50, 100: K is the largest any stratum needs.
Ks <- vapply(c(10, 50, 100), function(h) { rule(h)$K }, numeric(1))
for (h in c(10, 50, 100)) {
  r <- rule(h, K = max(Ks))
  cat(sprintf("stratum %d: %s; max rounded ratio %.6f\n", h, paste(r$rounded, collapse = " "), max(ratios(r$rounded))))
}
for (h in c(5, 12, 13)) {
  r <- rule(h, K = 5)
  cat(sprintf("stratum %d K 5: %s; max ratio %.6f; lowest cor %.5f\n", h, paste(r$rounded, collapse = " "),
              max(ratios(r$rounded)), lowest_correlation(r$rounded, h)))
}
r <- rule(13, K = 5)
cat("stratum 13 highest 13 own K:", rule(13)$K, paste(rule(13)$rounded, collapse = " "), "cor", lowest_correlation(rule(13)$rounded, 13), "\n")
r <- rule(1000 / 2, b = 0.8)
cat("n 1000 b 0.8 cor:", lowest_correlation(r$rounded, 1000), "\n")
cat("b 0.9 lowest:", (1 + 1 / log(1 / 0.9)) / 2, "\n")
cat("strata 50,100 with b 0,0.8:", rule(50)$K, rule(100, b = 0.8)$K, "\n")
for (h in c(2, 5, 12)) { cat("pair-mix stratum", h, ":", rule(h, K = 5)$rounded, "\n") }
cat("K for 12:", rule(12)$K, " K for 5:", rule(5)$K, " K for 2:", rule(2)$K, "\n")
