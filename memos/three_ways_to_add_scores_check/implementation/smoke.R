# Quick checks of the exact route while it is being written.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
suppressMessages(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
e <- ranks_as_outcomes(60, c(11, 60))
p <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = polynomial(15.501), Z.perm = e$Z.perm)
cat("15.501:", p * 1770, "(55 on paper)\n")
for (tr in list(c(1, 36), c(4, 25), c(9, 16))) {
  e <- ranks_as_outcomes(60, tr)
  p <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = polynomial(1.5), Z.perm = e$Z.perm)
  cat("1.5:", p * 1770, "(1600 on paper)\n")
}
e <- ranks_as_outcomes(60, c(11, 60))
p <- comb_p_val_cre(e$Z, e$Y, k = e$n, c = 0, methods.list = list(polynomial(1.503), polynomial(15.501)), Z.perm = e$Z.perm)
cat("comb:", p * 1770, "(91 on paper)\n")
