Sys.setenv(NOT_CRAN = "true")
suppressMessages(devtools::load_all(".", quiet = TRUE))
source("tests/testthat/helper-gmp-reference.R"); source("tests/testthat/helper-polynomial-reference.R")
ns <- asNamespace("CMRSS")
cat("== ref_whole_root against its definition\n")
set.seed(1); ok <- TRUE
for (q in c(2, 4, 5, 8, 10, 20, 25, 40, 50, 100, 125, 200, 250, 500, 1000)) { for (i in 1:20) {
  N <- gmp::urand.bigz(1, size = sample(c(5, 64, 700, 3000), 1), seed = gmp::as.bigz(sample(1e6, 1))) + 1
  x <- ref_whole_root(N, q); ok <- ok && (x^q <= N) && ((x + 1)^q > N) } }
for (N in c(1, 2, 3, 15, 16, 17, 1023, 1024, 1025)) { for (q in c(2, 4, 10)) { x <- ref_whole_root(gmp::as.bigz(N), q); ok <- ok && (x^q <= N) && ((x + 1)^q > N) } }
cat("all roots satisfy x^q <= N < (x+1)^q:", ok, "\n")
cat("== the confidence-limit test\n")
e <- ranks_as_outcomes(60, c(11, 60)); Y <- e$Y; Y[c(11, 60)] <- Y[c(11, 60)] + 0.005; B <- ncol(e$Z.perm)
lim_new <- com_conf_quant_larger_cre(e$Z, Y, list(polynomial(15.501)), nperm = B, set = "treat", Z.perm = e$Z.perm, alpha = 0.034, tol = 0.01)
p_paper <- function(c) { ref_root_count(e$Z, Y, e$n, c, 15.501, e$Z.perm) }
cat("limits now:", format(lim_new, digits = 10), " counts on paper at limit[2] and one step below:", p_paper(lim_new[2]), p_paper(lim_new[2] - 0.01), " alpha*B =", 0.034 * B, "\n")
cat("counts on paper for k = n - 1 at limit[1] and one step below:", ref_root_count(e$Z, Y, e$n - 1, lim_new[1], 15.501, e$Z.perm), ref_root_count(e$Z, Y, e$n - 1, lim_new[1] - 0.01, 15.501, e$Z.perm), "\n")
cat("== what 0.2.24's arithmetic gives (polynomial scores sent to R's sums with the 1e-9 rule)\n")
orig <- get("cre_score_route", ns); unlockBinding("cre_score_route", ns)
f <- function(n, method.list, equal_counts) { r <- orig(n, method.list, equal_counts); if (r == "exact") { return("double") }; r }
environment(f) <- ns; assign("cre_score_route", f, envir = ns)
cnt <- function(e, d) { CMRSS:::pval_cre(e$Z, e$Y, k = e$n, c = 0, method.list = polynomial(d), Z.perm = e$Z.perm) * ncol(e$Z.perm) }
e <- ranks_as_outcomes(60, c(11, 60))
cat("15.501:", cnt(e, 15.501), " 29.5:", cnt(e, 29.5), " combined 1.503 and 15.501:",
    comb_p_val_cre(e$Z, e$Y, k = 60, c = 0, methods.list = list(polynomial(1.503), polynomial(15.501)), Z.perm = e$Z.perm) * 1770, "\n")
cat("8.128 with ranks 2 and 60, 3 and 60:", cnt(ranks_as_outcomes(60, c(2, 60)), 8.128), cnt(ranks_as_outcomes(60, c(3, 60)), 8.128), "\n")
n <- 1200; e2 <- list(n = n, Y = seq_len(n), Z = as.numeric(seq_len(n) %in% c(400, 800, 1200)), Z.perm = treated_columns(n, lapply(1:799, function(r) { c(r, 800, 1200) })))
cat("n = 1200, zeta 600 and 599.5:", cnt(e2, 600), cnt(e2, 599.5), "\n")
cat("one treated unit, n = 500, zeta 250.5, rank 497:", cnt(ranks_as_outcomes(500, 497), 250.5), " rank 3:", cnt(ranks_as_outcomes(500, 3), 250.5), "(on paper 4 and 498)\n")
lim_old <- com_conf_quant_larger_cre(e$Z, Y, list(polynomial(15.501)), nperm = B, set = "treat", Z.perm = e$Z.perm, alpha = 0.034, tol = 0.01)
cat("limits with 0.2.24's arithmetic:", format(lim_old, digits = 10), "\n")
e3 <- ranks_as_outcomes(150, c(1, 144))
cat("tie at zeta 2.5, n = 150, ranks 1 and 144 (1 + 12^3 = 9^3 + 10^3): reference", ref_root_count(e3$Z, e3$Y, 150, 0, 2.5, e3$Z.perm), "\n")
s <- (1:150 / 151)^1.5; st <- combn(150, 2, function(u) { sum(s[u]) })
cat("  R's sums with >= and no tolerance: ranks 1,144:", sum(st >= s[1] + s[144]), " ranks 81,100:", sum(st >= s[81] + s[100]), "\n")
assign("cre_score_route", orig, envir = ns)
cat("  CMRSS now: ", CMRSS:::pval_cre(e3$Z, e3$Y, k = 150, c = 0, method.list = polynomial(2.5), Z.perm = e3$Z.perm) * ncol(e3$Z.perm), "\n")
