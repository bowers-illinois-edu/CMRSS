## Enumeration harness: every assignment of a completely randomized
## experiment, every reachable default set of zeta, p-values by lookup.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
tsl <- CMRSS:::tied_share_at_lowest
make_harness <- function(n, m, extra_b = NULL) {
  Zall <- combn(n, m)                       # columns: treated rank positions / treated units
  N <- ncol(Zall)
  code <- function(idx) { sum(2^(idx - 1)) }
  codes <- apply(Zall, 2, code)
  # the reachable sets: b = 0 or j/n, j >= 2
  bs <- sort(unique(c(0, (2:n) / n, extra_b)))
  sets <- lapply(bs, function(b) { CMRSS:::default_degrees(n, tied_share = b) })
  key <- vapply(sets, paste, "", collapse = ",")
  usets <- sets[!duplicated(key)]
  set_of_b <- match(key, key[!duplicated(key)])
  # q[[s]][a]: combined p-value of set s when the treated ranks are subset a
  minG <- list(); q <- list()
  for (s in seq_along(usets)) {
    G <- vapply(usets[[s]], function(zeta) {
      sc <- ((1:n) / (n + 1))^(zeta - 1)
      st <- signif(colSums(matrix(sc[Zall], nrow = m)), 11)   # rounding decides no tie
      vapply(st, function(x) { mean(st >= x) }, numeric(1))
    }, numeric(N))
    mg <- apply(matrix(G, nrow = N), 1, min)
    minG[[s]] <- mg
    q[[s]] <- vapply(mg, function(u) { mean(mg <= u + 1e-12) }, numeric(1))
  }
  list(n = n, m = m, Zall = Zall, N = N, codes = codes, code = code, bs = bs,
       usets = usets, set_of_b = set_of_b, q = q, minG = minG)
}
set_index <- function(h, b) { h$set_of_b[which.min(abs(h$bs - b))] }
## treated ranks under H_{k,c}, as the package computes them
tr_ranks <- function(z, y, k, c) {
  n <- length(y); m <- sum(z)
  xi <- rep(c, n)
  if (k < n) {
    tr <- which(z == 1); ord <- tr[order(y[tr], tr)]      # sort_treat: ascending, ties by index
    xi[ord[(m + 1 - min(m, n - k)):m]] <- Inf
  }
  rank(y - z * xi, ties.method = "first")[z == 1]
}
## p-values over all assignments for (y0, tau), set chosen by rule(z, y)
all_p <- function(h, y0, tau, k, c, rule) {
  vapply(seq_len(h$N), function(a) {
    z <- numeric(h$n); z[h$Zall[, a]] <- 1
    y <- y0 + z * tau
    s <- rule(z, y, c)
    if (length(s) > 1) { stop("rule must return one set index") }
    r <- tr_ranks(z, y, k, c)
    c(h$q[[s]][match(h$code(r), h$codes)], s)
  }, numeric(2))
}
excess <- function(p, tmax = 1) {
  ts <- sort(unique(p)); ts <- ts[ts <= tmax + 1e-9]
  if (length(ts) == 0) { return(c(max = 0, t = NA)) }
  ex <- vapply(ts, function(t) { mean(p <= t + 1e-12) - t }, 1)
  c(max = max(ex), t = ts[which.max(ex)])
}
