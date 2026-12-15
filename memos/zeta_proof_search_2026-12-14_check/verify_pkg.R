## Confirm a violation with the package's own p-value (compared without rounding error).
suppressMessages(devtools::load_all(".", quiet = TRUE))
poly <- function(degrees) { lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) }) }
check <- function(y0, tau, m, k = length(y0), rule = c("obs", "ctl")) {
  rule <- match.arg(rule); n <- length(y0); Z.all <- assign_CRE(n, m, Inf)
  out <- vapply(seq_len(ncol(Z.all)), function(j) {
    z <- Z.all[, j]; y <- y0 + z * tau
    b <- if (rule == "obs") { CMRSS:::tied_share_at_lowest(y) } else { CMRSS:::tied_share_at_lowest(y[z == 0]) }
    d <- CMRSS:::default_degrees(n, tied_share = b)
    c(b, d[1], suppressWarnings(comb_p_val_cre(z, y, k = k, c = 0, methods.list = poly(d), Z.perm = Z.all)))
  }, numeric(3))
  p <- out[3, ]; N <- ncol(Z.all); ts <- sort(unique(p))
  ex <- vapply(ts, function(t) { sum(p <= t) - round(N * t) }, numeric(1))
  cat(rule, ": y0 =", y0, "| tau =", tau, "\n  lowest zeta used:"); print(table(out[2, ]))
  cat("  largest N*P(p <= t) - N*t =", max(ex), "at N*t =", round(N * ts[which.max(ex)]), "of N =", N, "\n")
  lo <- ts <= 0.1; if (any(lo)) { cat("  at t <= 0.1: largest =", max(ex[lo]), "at N*t =", round(N * ts[lo][which.max(ex[lo])]), "\n") }
}
check(c(0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 1), c(rep(0, 11), -1), 6, rule = "obs")
check(c(0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0), rep(0, 12), 6, rule = "ctl")
