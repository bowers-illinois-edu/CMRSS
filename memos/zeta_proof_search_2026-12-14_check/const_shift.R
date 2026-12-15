source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/harness.R")
h <- make_harness(10, 5)
rule_raw <- function(z, y, c) { set_index(h, tsl(y)) }           # as coded: b from Y, whatever c is
rule_adj <- function(z, y, c) { set_index(h, tsl(y - z * c)) }   # b from Y - c Z
set.seed(5); worst <- c(0, 0); keep <- NULL
for (r in 1:300) {
  n0 <- sample(3:9, 1); y0 <- sample(c(rep(0, n0), sample(1:4, 10 - n0, replace = TRUE)))
  pr <- all_p(h, y0, rep(1, 10), 10, 1, rule_raw)[1, ]; pa <- all_p(h, y0, rep(1, 10), 10, 1, rule_adj)[1, ]
  e <- c(excess(pr)[1], excess(pa)[1], excess(pr, 0.1)[1]) * h$N
  if (e[1] > worst[1]) { worst <- e; keep <- y0 }
  if (e[2] > 1e-6) { cat("adjusted rule violates at", y0, "\n") }
}
cat("constant effect 1, H_{10,1} true. b from raw Y: largest 252 * excess =", worst[1], "(at t <= 0.1:", worst[3], ") at y0 =", keep, "\n")
## the ceiling at n = 10: P0(smallest over the 7 sets of the combined p-values <= t)
minq <- do.call(pmin, h$q); for (t in c(12, 25, 37) / 252) { cat("ceiling at 252 t =", 252 * t, ":", sum(minq <= t + 1e-12), "/ 252\n") }
