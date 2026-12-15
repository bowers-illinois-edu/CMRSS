# Edge cases of the exact route: no unit or every unit treated, degree 1,
# one treated unit drawn by CMRSS, and degrees whose denominator q is 1000.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
invisible(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
n <- 30
Y <- rnorm(n)
for (m in c(0, n)) {
  Z <- rep(as.numeric(m == n), n)
  p_drawn <- pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(15.501), nperm = 100)
  p_comb <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = list(polynomial(2), polynomial(1.5)), nperm = 100)
  cat(sprintf("m = %d: pval_cre %s, comb_p_val_cre %s (1 and 1 expected)\n", m, p_drawn, p_comb))
}
# Degree 1: every score is 1, so every statistic is m and p = 1.
Z <- as.numeric(seq_len(n) %in% 1:10)
cat("degree 1:", pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(1), nperm = 200), "(1 expected)\n")
# One treated unit, drawn: the count is the number of draws whose rank is
# at least the observed rank.
set.seed(5)
Z <- as.numeric(seq_len(n) %in% 7)
Yr <- seq_len(n)
set.seed(9)
p <- pval_cre(Z, Yr, k = n, c = 0, method.list = polynomial(250.5), nperm = 500)
set.seed(9)
Zp <- assign_CRE(n, 1, 500)
cat("one treated unit:", p * 500, "reference", ref_root_count(Z, Yr, n, 0, 250.5, Zp), "\n")
# q = 1000 at n = 2000 with 1000 treated and 10,000 draws.
n <- 2000
m <- 1000
set.seed(11)
Z <- as.numeric(seq_len(n) %in% sample(n, m))
Y <- rnorm(n) + 0.2 * Z
set.seed(12)
seconds <- system.time({
  p <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = list(polynomial(1.503), polynomial(15.501)), nperm = 10000)
})[["elapsed"]]
cat(sprintf("n = 2000, m = 1000, degrees 1.503 and 15.501, 10,000 draws: p = %s, %.1f s\n", p, seconds))
