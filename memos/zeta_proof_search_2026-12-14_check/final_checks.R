source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/harness.R")
fs <- list.files("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof", pattern = "search1_.*_2[1-5]\\.rds", full.names = TRUE)
r <- do.call(rbind, lapply(fs, readRDS)); cat("cases:", nrow(r), "\n")
print(table(r$cls))
print(aggregate(cbind(obs > 1e-6, ctl > 1e-6, obs10 > 1e-6, ctl10 > 1e-6) ~ cls, r, sum))
## is the combined p-value monotone in the lowest zeta? n = 10, m = 5, same treated ranks, sets 1..7
h <- make_harness(10, 5); Q <- do.call(cbind, h$q)
d <- t(apply(Q, 1, diff)); cat("treated-rank subsets with p rising then falling or falling then rising across the 7 sets:",
  sum(apply(d, 1, function(x) { any(x > 1e-12) && any(x < -1e-12) })), "of", nrow(Q), "\n")
cat("subsets where set from 1.48 gives smaller p than set from 1.01:", sum(Q[, 4] < Q[, 1] - 1e-12), "; larger:", sum(Q[, 4] > Q[, 1] + 1e-12), "\n")
## paired power differences, three sets with ceiling minus set from 1.01
res <- readRDS("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/sim200.rds")
for (nm in names(res)[1:5]) { d <- res[[nm]]; for (a in c(0.05, 0.10)) {
  for (v in c("three_sets_ceiling", "at_b_y0")) { x <- (d[[v]] <= a) - (d$fixed101 <= a)
  cat(sprintf("%-40s alpha %.2f %s minus set from 1.01: %+.4f (se %.4f)\n", nm, a, v, mean(x), sd(x) / sqrt(length(x)))) } } }
## constant effect 1 with the package
poly <- function(degrees) { lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) }) }
y0 <- c(0, 0, 0, 0, 0, 0, 0, 0, 4, 0); Z.all <- assign_CRE(10, 5, Inf)
p <- vapply(seq_len(252), function(j) { z <- Z.all[, j]; y <- y0 + z
  suppressWarnings(comb_p_val_cre(z, y, k = 10, c = 1, methods.list = poly(CMRSS:::default_degrees(10, tied_share = tsl(y))), Z.perm = Z.all)) }, 1)
ts <- sort(unique(p)); ex <- vapply(ts, function(t) { sum(p <= t) - round(252 * t) }, 1)
cat("constant effect 1, package: largest 252 P(p <= t) - 252 t =", max(ex), "at 252 t =", round(252 * ts[which.max(ex)]), "\n")
