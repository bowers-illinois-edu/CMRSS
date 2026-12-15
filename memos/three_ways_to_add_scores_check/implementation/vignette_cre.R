# The completely randomized example of vignettes/harm.Rmd, run with the
# version given as the first argument, to see that it runs and how long it
# takes. It prints the count of units helped and harmed.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(devtools::load_all(args[1], quiet = TRUE))
nperm <- 1000
tol <- 0.05
set.seed(20261004)
n <- 200
y0 <- rnorm(n)
tau <- rep(0, n)
who <- sample(n)
tau[who[1:40]] <- -3
tau[who[41:140]] <- 2
z <- sample(rep(c(1, 0), each = n / 2))
sim <- data.frame(z = z, y = ifelse(z == 1, y0 + tau, y0))
seconds <- system.time({
  helped <- cmrss(y ~ z, data = sim, set = "all", alpha = 0.025, nperm = nperm, tol = tol)
  harmed <- cmrss(-y ~ z, data = sim, set = "all", alpha = 0.025, nperm = nperm, tol = tol)
})[["elapsed"]]
cat(sprintf("degrees %s; helped %d, harmed %d; %.1f s\n", paste(helped$s, collapse = ", "),
            sum(helped$bounds$lower > 0), sum(harmed$bounds$lower > 0), seconds))
