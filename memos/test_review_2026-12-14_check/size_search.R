suppressMessages(devtools::load_all(".", quiet = TRUE))
poly <- function(degrees) { lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) }) }
n <- 10; m <- 5; Z.all <- assign_CRE(n, m, Inf)
excess <- function(y0, tau) {
  p <- vapply(seq_len(ncol(Z.all)), function(j) {
    z <- Z.all[, j]; y <- y0 + z * tau
    degrees <- CMRSS:::default_degrees(n, tied_share = CMRSS:::tied_share_at_lowest(y))
    suppressWarnings(comb_p_val_cre(z, y, k = n, c = 0, methods.list = poly(degrees), Z.perm = Z.all))
  }, numeric(1))
  ts <- sort(unique(p)); ts <- ts[ts <= 0.25]
  if (length(ts) == 0) { return(c(-1, NA)) }
  ex <- vapply(ts, function(t) { mean(p <= t) - t }, numeric(1)); c(max(ex), ts[which.max(ex)])
}
set.seed(77); best <- c(-1, NA); t0 <- Sys.time(); tried <- 0
while (as.numeric(difftime(Sys.time(), t0, units = "secs")) < 240) {
  zeros <- sample(4:8, 1)
  y0 <- sample(c(rep(0, zeros), sample(1:6, n - zeros, replace = TRUE)))
  tau <- -sample(c(0, 0, 0, 1, 2, 3, 6), n, replace = TRUE) * (runif(n) < 0.6)
  tau <- pmin(tau, 0); tau[y0 == 0] <- tau[y0 == 0] * (runif(sum(y0 == 0)) < 0.3)
  e <- excess(y0, tau); tried <- tried + 1
  if (e[1] > best[1]) { best <- e; keep <- list(y0 = y0, tau = tau) }
}
cat("configurations tried:", tried, " largest P(p <= t) - t over t <= 0.25:", best[1], "at t =", best[2], "\n")
cat("y0 :", keep$y0, "\ntau:", keep$tau, "\n")
