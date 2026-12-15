source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/big_lib.R"); source("/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/harness.R")   # harness for tr_ranks()
n <- 200; m <- 100; R <- 40000
L <- build(n, m, R, seed = 1)
sidx <- function(b) { which.min(abs(L$bs - b)) }
Qall <- null_q(L); minq_all <- sort(do.call(pmin, as.data.frame(Qall)))
fam3 <- c(sidx(0), sidx(0.6), sidx(0.8)); minq3 <- sort(do.call(pmin, as.data.frame(null_q(L, fam3))))
coarse3 <- function(b) { if (b <= 0.5) { fam3[1] } else if (b <= 0.7) { fam3[2] } else { fam3[3] } }
Fs <- function(srt, p) { findInterval(p, srt) / R }
## p-values of one simulated design: B draws of Z
run <- function(y0, tau, k, B, seed, shuffle = TRUE) {
  set.seed(seed)
  if (shuffle) { y0 <- y0[shuf]; tau <- tau[shuf] }
  Tm <- matrix(0, B, length(L$zetas)); bobs <- numeric(B); bctl <- numeric(B)
  for (i in seq_len(B)) {
    z <- numeric(n); z[sample.int(n, m)] <- 1; y <- y0 + z * tau
    bobs[i] <- tsl(y); bctl[i] <- tsl(y[z == 0])
    Tm[i, ] <- colSums(L$S[tr_ranks(z, y, k, 0), , drop = FALSE])
  }
  G <- L$Gfun(Tm)
  pset <- function(svec) {            # combined p-value with set svec[i] in draw i
    out <- numeric(B)
    for (s in unique(svec)) { rows <- svec == s
      out[rows] <- L$qfun(s, do.call(pmin, as.data.frame(G[rows, L$cols[[s]], drop = FALSE]))) }
    out
  }
  s_obs <- vapply(bobs, sidx, 1L); s_c3 <- vapply(bobs, coarse3, 1L)
  p_obs <- pset(s_obs); p_c3 <- pset(s_c3)
  data.frame(fixed101 = pset(rep(sidx(0), B)), at_b_y0 = pset(rep(sidx(tsl(y0)), B)),
             coded = p_obs, coded_ceiling = Fs(minq_all, p_obs),
             three_sets = p_c3, three_sets_ceiling = Fs(minq3, p_c3),
             ctl = pset(vapply(bctl, sidx, 1L)), b = bobs)
}
rates <- function(d, label) {
  for (a in c(0.05, 0.10)) { r <- colMeans(d[, 1:7] <= a)
    cat(sprintf("%-34s alpha %.2f |", label, a), paste(sprintf("%s %.3f", names(r), r), collapse = " | "), "\n") }
  cat(sprintf("   b observed: min %.3f mean %.3f max %.3f; draws %d\n", min(d$b), mean(d$b), max(d$b), nrow(d)))
}
set.seed(7); pos <- exp(rnorm(40)); y0 <- c(rep(0, 160), pos); ord <- order(y0, seq_len(n))
shuf <- sample.int(n)   # run() permutes the units, so the order of the rows carries no information
## ---- power: H_{n,0} false ----
pw <- list()
tau <- rep(0, n); tau[1:20] <- 0.3 * exp(rnorm(20)); pw[["20 zeros gain"]] <- list(tau = tau, k = n)
tau <- rep(0, n); tau[ord[181:200]] <- 1.1 * y0[ord[181:200]]; pw[["top 20 gain"]] <- list(tau = tau, k = n)
tau <- rep(0, n); tau[1:60] <- 2 * exp(rnorm(60)); pw[["60 zeros gain, H_{n-20,0}"]] <- list(tau = tau, k = n - 20)
tau <- rep(0, n); tau[1:8] <- 0.75 * exp(rnorm(8)); pw[["8 zeros gain"]] <- list(tau = tau, k = n)
tau <- rep(0, n); tau[161:200] <- 0.45 * y0[161:200]; pw[["all 40 positive units gain 45 percent"]] <- list(tau = tau, k = n)
res <- list()
for (nm in names(pw)) { d <- run(y0, pw[[nm]]$tau, pw[[nm]]$k, 4000, 11); rates(d, nm); res[[nm]] <- d }
## ---- size: H_{n,0} true, effects that create or remove ties at the lowest value ----
sz <- list()
sz[["sharp null"]] <- rep(0, n)
y0b <- c(rep(0, 160), rep(1, 20), 1 + exp(rnorm(20)))
tau <- rep(0, n); tau[161:180] <- -1; sz[["20 units fall from 1 to 0"]] <- list(y0 = y0b, tau = tau)
y0c <- c(rep(0, 100), rep(1, 100)); sz[["100 units fall from 1 to 0"]] <- list(y0 = y0c, tau = c(rep(0, 100), rep(-1, 100)))
tau <- rep(0, n); tau[1] <- -6; sz[["one unit falls from 0 to -6"]] <- list(y0 = y0, tau = tau)
sz[["sharp null"]] <- list(y0 = y0, tau = rep(0, n))
for (nm in names(sz)) { d <- run(sz[[nm]]$y0, sz[[nm]]$tau, n, 20000, 13, shuffle = FALSE); rates(d, paste("SIZE:", nm)); res[[paste("size", nm)]] <- d }
saveRDS(res, "/private/tmp/claude-503/-Users-jwbowers-repos-CMRSS-jake/ee8d1e84-6f5a-4156-a010-09a29c44b489/scratchpad/proof/sim200.rds")
