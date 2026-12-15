source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/big_lib.R")
n <- 200; m <- 100; R <- 40000
L <- build(n, m, R)
cat("distinct sets:", length(unique(L$key)), " distinct zeta:", length(L$zetas), "\n")
Q <- null_q(L)
minq <- do.call(pmin, as.data.frame(Q))
for (t in c(0.01, 0.025, 0.05, 0.10)) {
  f <- mean(minq <= t); cat(sprintf("t = %.3f: P0(smallest of the sets' p-values <= t) = %.4f (se %.4f)\n", t, f, sqrt(f * (1 - f) / R)))
}
## the corrected cutoff: largest t' with Fstar(t') <= alpha
for (a in c(0.05, 0.10)) { s <- sort(minq); cat("alpha", a, ": corrected cutoff t' =", s[floor(a * R)], "\n") }
## coarser families: lowest zeta only at b in a short list
for (fam in list(c(0, 0.5, 0.65, 0.8, 0.9), c(0, 0.6, 0.8), c(0, 0.8))) {
  ws <- vapply(fam, function(b) { which.min(abs(L$bs - b)) }, 1L)
  mq <- do.call(pmin, as.data.frame(null_q(L, ws)))
  cat("family b in {", fam, "}: Fstar(0.05) =", round(mean(mq <= 0.05), 4), " Fstar(0.10) =", round(mean(mq <= 0.10), 4), "\n")
}
saveRDS(list(minq = minq), "/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/fstar_200.rds")
