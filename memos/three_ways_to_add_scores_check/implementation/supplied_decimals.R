# Supplied scores read as their 15-significant-digit decimals (Jake,
# 2026-12-14): the case of the test "scores that a user supplies as
# fractions keep the tolerance", negative and scaled scores, and the whole
# numbers whole_supplied_score() builds.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
invisible(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
e <- ranks_as_outcomes(10, c(8, 9))
p <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL, score = (1:10) / 10, Z.perm = e$Z.perm)
cat("(1:10) / 10:", p * 45, "of 45 (4 on paper)\n")
w <- whole_supplied_score(c(0.8, -0.25, 0, 1e-300, 3), TRUE)
print(format(w))
# Scaled scores: (1:10) scaled to mean 0 and sd 1 give the Wilcoxon order.
sc <- as.numeric(scale(1:10))
p <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL, score = sc, Z.perm = e$Z.perm)
cat("scale(1:10):", p * 45, "of 45 (4 with Wilcoxon scores)\n")
# Drawn assignments: the same count as the listed ones from the same seed.
set.seed(3)
p_drawn <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL, score = (1:10) / 10, nperm = 500)
set.seed(3)
Zp <- assign_CRE(10, 2, 500)
p_listed <- pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = NULL, score = (1:10) / 10, Z.perm = Zp)
cat("drawn", p_drawn * 500, "listed", p_listed * 500, "\n")
