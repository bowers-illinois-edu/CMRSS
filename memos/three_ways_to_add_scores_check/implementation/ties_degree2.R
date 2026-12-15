# Degree 2 gives Wilcoxon's order, so most drawn statistics tie with others.
# Every tied piece goes to the pairwise comparison. This script times
# pval_cre() and comb_p_val_cre() at n = 200, m = 100, and 10,000 draws, in
# the version given as the first argument (a path to the package source),
# and prints the counts so that two versions can be compared.
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(devtools::load_all(args[1], quiet = TRUE))
polynomial <- function(degree) { list(name = "Polynomial", r = degree, std = TRUE, scale = FALSE) }
n <- 200
m <- 100
set.seed(3)
Z <- as.numeric(seq_len(n) %in% sample(n, m))
Y <- rnorm(n) + 0.3 * Z
set.seed(4)
t1 <- system.time({ p1 <- pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(2), nperm = 10000) })[["elapsed"]]
set.seed(4)
t2 <- system.time({ p2 <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = list(polynomial(2), polynomial(3)), nperm = 10000) })[["elapsed"]]
cat(sprintf("pval_cre degree 2: count %d, %.2f s\n", round(p1 * 10000), t1))
cat(sprintf("comb_p_val_cre degrees 2 and 3: count %d, %.2f s\n", round(p2 * 10000), t2))
