# Scratch check of the revised test-cmrss-default-degrees.R: run it against
# a stand-in for default_degrees() that rounds each value of the deck's rule
# to two decimals on its own. Not package code; cmrss() does not call the
# stand-in, so the tests that go through cmrss() still fail here.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
largest <- ((1 + sqrt(1 - 0.98^2)) / 0.98)^4
lowest_of <- function(b) {
  if (b > 0 && (1 + 1 / log(1 / b)) / 2 > 1.01) { return((1 + 1 / log(1 / b)) / 2) }
  1.01
}
needed <- function(highest, b) {
  lowest <- lowest_of(b)
  if (lowest >= highest) { return(1) }
  ceiling(log((2 * highest - 1) / (2 * lowest - 1)) / log(largest)) + 1
}
build <- function(highest, b, K) {
  lowest <- lowest_of(b)
  # The team lead's reading of 2026-12-14: a stratum whose set is its
  # highest value alone repeats it K times.
  if (b > 0 && lowest >= highest) { return(rep(highest, K)) }
  if (lowest >= highest) { return(1.01) }
  rho <- ((2 * highest - 1) / (2 * lowest - 1))^(1 / (K - 1))
  d <- ((2 * lowest - 1) * rho^(0:(K - 1)) + 1) / 2
  d[K] <- highest
  round(d, 2)
}
default_degrees <- function(n, highest = n / 2, tied_share = 0) {
  # Two units are one pair, which gets 2 (the team lead's reading).
  if (n == 2) { return(2) }
  build(highest, tied_share, needed(highest, tied_share))
}
default_degrees_strata <- function(nb, tied_share = 0) {
  tied_share <- rep_len(tied_share, length(nb))
  K <- max(mapply(needed, nb, tied_share))
  mapply(function(h, b) { build(h, b, K) }, nb, tied_share, SIMPLIFY = FALSE)
}
ns <- asNamespace("CMRSS")
assign("default_degrees", default_degrees, envir = ns)
assign("default_degrees_strata", default_degrees_strata, envir = ns)
res <- as.data.frame(testthat::test_file("/Users/jwbowers/repos/CMRSS_jake/tests/testthat/test-cmrss-default-degrees.R",
                                         reporter = "silent"))
res$ok <- !(res$failed > 0 | res$error)
print(res[, c("test", "ok", "skipped")], right = FALSE)
