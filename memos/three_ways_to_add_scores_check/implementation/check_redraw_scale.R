# The branch of R/exact_store.R that keeps only the top ranks of each draw
# and draws a chunk again when a comparison needs the whole set, at a size
# where the budget forces it: n = 10,000, m = 5,000, 10,000 draws, so whole
# sets would take 5e7 integers. The p-value must be the same as with the
# budget raised so that whole sets are kept. The first argument is the
# budget.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
ns <- asNamespace("CMRSS")
unlockBinding("exact_store_budget", ns)
assign("exact_store_budget", as.numeric(args[1]), envir = ns)
lockBinding("exact_store_budget", ns)
polynomial <- function(degree) { list(name = "Polynomial", r = degree, std = TRUE, scale = FALSE) }
n <- 10000
m <- 5000
set.seed(31)
Z <- as.numeric(seq_len(n) %in% sample(n, m))
Y <- rnorm(n) + 0.05 * Z
set.seed(32)
seconds <- system.time({
  p <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = list(polynomial(1.01), polynomial(5000)),
                      nperm = 10000)
})[["elapsed"]]
cat(sprintf("budget %s: p = %s, %.1f seconds\n", args[1], format(p, digits = 10), seconds))
