# Size of the default combined test when the set of zeta depends on the observed
# outcomes through the share b at the lowest outcome, and the hypothesis is true
# but effects are not all zero. Every assignment listed.
suppressMessages(devtools::load_all(".", quiet = TRUE))
poly <- function(degrees) { lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) }) }
size_check <- function(y0, tau, m, k, label) {
  n <- length(y0); Z.all <- assign_CRE(n, m, Inf)
  res <- t(vapply(seq_len(ncol(Z.all)), function(j) {
    z <- Z.all[, j]; y <- y0 + z * tau
    b <- CMRSS:::tied_share_at_lowest(y)
    degrees <- CMRSS:::default_degrees(n, tied_share = b)
    p <- suppressWarnings(comb_p_val_cre(z, y, k = k, c = 0, methods.list = poly(degrees), Z.perm = Z.all))
    p_fixed <- suppressWarnings(comb_p_val_cre(z, y, k = k, c = 0, methods.list = poly(CMRSS:::default_degrees(n)), Z.perm = Z.all))
    c(p, p_fixed, degrees[1], length(degrees))
  }, numeric(4)))
  p <- res[, 1]
  worst <- max(vapply(sort(unique(p)), function(t) { mean(p <= t) - t }, numeric(1)))
  pf <- res[, 2]; worst_f <- max(vapply(sort(unique(pf)), function(t) { mean(pf <= t) - t }, numeric(1)))
  ts <- sort(unique(p)); ex <- vapply(ts, function(t) { mean(p <= t) - t }, numeric(1)); i <- which.max(ex)
  cat(sprintf("%s: %d assignments, lowest zeta used: %s | largest P(p <= t) - t = %.4f at t = %.4f (share %.4f) | same with the set fixed at 1.01 to n/2: %.4f\n",
              label, ncol(Z.all), paste(sort(unique(res[, 3])), collapse = ", "), worst, ts[i], mean(p <= ts[i]), worst_f))
}
# true hypothesis H_{n,0}: no effect above 0. One unit at the lowest value drops below it when treated.
y0 <- c(0, 0, 0, 0, 0, 0, 1, 2, 3, 4)
size_check(y0, rep(0, 10), 5, 10, "no effects, 6 of 10 at 0")
size_check(y0, c(-1, rep(0, 9)), 5, 10, "unit 1 falls to -1 when treated")
size_check(y0, c(0, 0, 0, 0, 0, 0, -1, -2, -3, -4), 5, 10, "the four units above 0 fall to 0 when treated")
size_check(y0, c(0, 0, 0, 0, 0, 0, -1.5, -2.5, -3.5, -4.5), 5, 10, "the four units above 0 fall below 0 when treated")
y0 <- c(0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 3, 4)
size_check(y0, c(-1, rep(0, 11)), 6, 12, "n = 12, 8 at 0, unit 1 falls to -1 when treated")
size_check(y0, c(rep(0, 8), -1, -2, -3, -4), 6, 12, "n = 12, the four units above 0 fall to 0 when treated")
# true hypothesis H_{n-1,0}: one unit may gain. A unit at 0 gains 5 when treated.
size_check(y0, c(5, rep(0, 11)), 6, 11, "n = 12, k = 11, unit 1 gains 5 when treated")
size_check(c(0, 0, 0, 0, 0, 1, 2, 3, 4, 5), c(5, rep(0, 9)), 5, 9, "n = 10, 5 at 0, k = 9, unit 1 gains 5 when treated")
