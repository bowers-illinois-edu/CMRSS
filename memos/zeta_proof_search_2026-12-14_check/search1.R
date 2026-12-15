source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/harness.R")
args <- as.numeric(commandArgs(TRUE)); n <- args[1]; m <- args[2]; reps <- args[3]; seed <- args[4]
set.seed(seed)
h <- make_harness(n, m, extra_b = (2:(n - m)) / (n - m))
rule_obs <- function(z, y, c) { set_index(h, tsl(y - z * c)) }
rule_ctl <- function(z, y, c) { set_index(h, tsl(y[z == 0])) }
res <- NULL
for (r in seq_len(reps)) {
  # many units at the lowest value 0, the rest small integers
  n0 <- sample(2:(n - 1), 1)
  y0 <- sample(c(rep(0, n0), sample(1:4, n - n0, replace = TRUE)))
  cls <- sample(c("floor", "free", "kfree", "kfloor", "nofall"), 1)
  k <- n; tau <- rep(0, n)
  if (cls == "floor") {          # H_{n,0}, outcomes cannot go below 0
    tau <- -vapply(y0, function(v) { sample(0:v, 1) }, 1) * rbinom(n, 1, 0.5)
  } else if (cls == "free") {    # H_{n,0}, any nonpositive effects
    tau <- -sample(0:6, n, replace = TRUE) * rbinom(n, 1, 0.4)
  } else if (cls == "kfree") {   # H_{k,0}: n - k units with positive effects
    k <- n - sample(1:2, 1)
    tau <- -sample(0:3, n, replace = TRUE) * rbinom(n, 1, 0.3)
    tau[sample(n, n - k)] <- sample(1:6, n - k, replace = TRUE)
  }
  if (cls == "kfloor") {         # H_{k,0}: n - k units at 0 gain, no unit falls
    k <- n - sample(1:2, 1); tau[sample(which(y0 == 0), min(n0, n - k))] <- sample(1:5, min(n0, n - k), replace = TRUE)
  }
  if (cls == "nofall") {         # H_{n,0}: units fall, but never to the lowest value 0
    tau <- -vapply(y0, function(v) { if (v > 1) { sample(0:(v - 1), 1) } else { 0 } }, 1)
  }
  stopifnot(sort(tau)[k] <= 0)
  po <- all_p(h, y0, tau, k, 0, rule_obs)[1, ]
  pc <- all_p(h, y0, tau, k, 0, rule_ctl)[1, ]
  res <- rbind(res, data.frame(cls = cls, k = k, obs = excess(po)[1] * h$N, ctl = excess(pc)[1] * h$N, obs10 = excess(po, 0.1)[1] * h$N, ctl10 = excess(pc, 0.1)[1] * h$N,
                               y0 = paste(y0, collapse = " "), tau = paste(tau, collapse = " ")))
}
cat("n", n, "m", m, "assignments", h$N, "\n")
print(aggregate(cbind(obs, obs10, ctl, ctl10) ~ cls, res, function(x) { c(max = max(x), share_pos = mean(x > 1e-6)) }))
saveRDS(res, sprintf("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/search1_%d_%d_%d.rds", n, m, seed))
w <- res[order(-res$obs10), ][1:3, ]; print(w, row.names = FALSE)
w <- res[order(-res$ctl10), ][1:3, ]; print(w, row.names = FALSE)
