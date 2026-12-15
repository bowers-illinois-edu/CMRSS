# What pval_cre() returns for the scores (1:10) / 10 that a user supplies,
# the case of the test "scores that a user supplies as fractions keep the
# tolerance", and what the doubles that R stores for them add to.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
invisible(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
e <- ranks_as_outcomes(10, c(8, 9))
p <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL, score = (1:10) / 10, Z.perm = e$Z.perm)
cat("count from pval_cre():", p * 45, "\n")
q <- gmp::as.bigq((1:10) / 10)
cat("0.8 + 0.9 as stored:", as.character(q[8] + q[9]), "\n")
cat("0.7 + 1.0 as stored:", as.character(q[7] + q[10]), "\n")
cat("difference:", as.character(q[8] + q[9] - q[7] - q[10]), "\n")
