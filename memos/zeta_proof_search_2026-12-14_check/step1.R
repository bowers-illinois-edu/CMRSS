source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/harness.R")
h <- make_harness(10, 5)
print(h$usets)
y0 <- c(0, 0, 0, 6, 0, 0, 5, 2, 0, 1); tau <- c(-6, 0, 0, 0, 0, 0, 0, 0, 0, -1)
rule_obs <- function(z, y, c) { set_index(h, tsl(y)) }
out <- all_p(h, y0, tau, 10, 0, rule_obs)
print(excess(out[1, ]) * 252)
s0 <- set_index(h, tsl(y0))
pfix <- all_p(h, y0, tau, 10, 0, function(z, y, c) { s0 })
print(excess(pfix[1, ]) * 252)
t <- 37 / 252
rej <- which(out[1, ] <= t + 1e-12)
print(table(set_used = out[2, rej]))
# which rejected assignments are not rejected by q at Y(0) with the set of Y(0)
q0 <- all_p(h, y0, 0 * tau, 10, 0, function(z, y, c) { s0 })[1, ]
print(rbind(p = round(out[1, rej] * 252), set = out[2, rej], q_at_y0 = round(q0[rej] * 252), pfix = round(pfix[1, rej] * 252)))
print(sum(q0 <= t + 1e-12))
