## Monte Carlo reference laws for every default set at (n, m), and the
## law of the smallest combined p-value over a family of sets.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
tsl <- CMRSS:::tied_share_at_lowest
build <- function(n, m, R, seed = 1, bs = c(0, (2:n) / n)) {
  set.seed(seed)
  sets <- lapply(bs, function(b) { CMRSS:::default_degrees(n, tied_share = b) })
  zetas <- sort(unique(unlist(sets)))
  S <- vapply(zetas, function(z) { ((1:n) / (n + 1))^(z - 1) }, numeric(n))
  Zm <- matrix(0, R, n)
  for (i in seq_len(R)) { Zm[i, sample.int(n, m)] <- 1 }
  T0 <- signif(Zm %*% S, 11)
  srt <- apply(T0, 2, sort)
  Gfun <- function(Tm) {                 # P0(T >= t) for each column
    Tm <- signif(Tm, 11)
    vapply(seq_len(ncol(Tm)), function(j) { 1 - findInterval(Tm[, j], srt[, j], left.open = TRUE) / R }, numeric(nrow(Tm)))
  }
  G0 <- Gfun(T0)
  cols <- lapply(sets, function(s) { match(s, zetas) })
  key <- vapply(sets, paste, "", collapse = ",")
  minG0 <- lapply(cols, function(cc) { do.call(pmin, as.data.frame(G0[, cc, drop = FALSE])) })
  msrt <- lapply(minG0, sort)
  # combined p-value of set s at min-G values u: P0(minG_s <= u)
  qfun <- function(s, u) { findInterval(u, msrt[[s]]) / R }
  list(n = n, m = m, R = R, bs = bs, sets = sets, zetas = zetas, S = S, Gfun = Gfun, cols = cols,
       key = key, minG0 = minG0, qfun = qfun, G0 = G0)
}
## q of every set on the null draws; rows draws, columns sets (distinct sets only)
null_q <- function(L, which_sets = seq_along(L$sets)) {
  ws <- which_sets[!duplicated(L$key[which_sets])]
  vapply(ws, function(s) { L$qfun(s, L$minG0[[s]]) }, numeric(L$R))
}
