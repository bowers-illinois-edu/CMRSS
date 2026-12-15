Sys.setenv(NOT_CRAN = "true")
suppressMessages(devtools::load_all(".", quiet = TRUE))
source("tests/testthat/helper-gmp-reference.R"); source("tests/testthat/helper-polynomial-reference.R")
ns <- asNamespace("CMRSS")
cat("== 3. Ties on paper beyond {1,36},{4,25},{9,16} at 1.5\n")
probe <- function(n, A, B, degree) {
  ctx <- CMRSS:::exact_context(n, degree)
  pk <- CMRSS:::exact_sign(A, B, ctx)
  rf <- tryCatch(ref_root_compare(ref_root_parts(n, length(A), degree), A, B), error = function(e) { paste("ERROR", conditionMessage(e)) })
  dbl <- sum((A / (n + 1))^(degree - 1)) - sum((B / (n + 1))^(degree - 1))
  cat(sprintf("n=%d zeta=%s {%s} vs {%s}: CMRSS %s, reference %s, difference of R's sums %.3g\n", n, degree,
              paste(A, collapse = ","), paste(B, collapse = ","), pk, rf, dbl))
}
probe(60, c(2, 32), c(8, 18), 1.5)
probe(80, c(2, 72), c(8, 50), 1.5)
probe(80, c(1, 36, 8, 50), c(4, 25, 2, 72), 1.5)
probe(150, c(1, 144), c(81, 100), 2.5)
probe(300, c(1, 256), c(16, 81), 1.25)
probe(300, c(1, 256), c(16, 81), 1.75)
probe(1100, c(1, 1024), c(32, 243), 1.2)
cat("== near ties that are not ties: Prouhet-Tarry-Escott sets shifted by N\n")
for (N in c(1000, 5000)) { for (degree in c(1.5, 1.01, 2.5)) {
  probe(N + 30, N + c(0, 5, 6, 16, 17, 22), N + c(1, 2, 10, 12, 20, 21), degree) } }
# p-values for the PTE pair with the two sets as the listed assignments
pte <- function(N, degree) {
  n <- N + 30; A <- N + c(0, 5, 6, 16, 17, 22); B <- N + c(1, 2, 10, 12, 20, 21)
  Z.perm <- treated_columns(n, list(A, B)); Y <- seq_len(n)
  out <- sapply(list(A, B), function(S) {
    Z <- as.numeric(seq_len(n) %in% S)
    c(cmrss = CMRSS:::pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(degree), Z.perm = Z.perm) * 2,
      ref = ref_root_count(Z, Y, n, 0, degree, Z.perm))
  })
  cat(sprintf("N=%d zeta=%s counts with A observed, B observed: CMRSS %s; reference %s\n", N, degree,
              paste(out["cmrss", ], collapse = ","), paste(out["ref", ], collapse = ",")))
}
pte(1000, 1.5); pte(5000, 1.5); pte(5000, 1.01)

cat("== more than half treated: every assignment listed, combined test and single tests\n")
for (tr in list(setdiff(1:12, c(3, 12)), setdiff(1:12, c(1, 9)), setdiff(1:12, c(4, 9)))) {
  e <- ranks_as_outcomes(12, tr)
  for (degree in c(1.5, 2.5, 6)) {
    cat(sprintf("n=12, control ranks %s, zeta=%s: CMRSS count %s, reference %s\n", paste(setdiff(1:12, tr), collapse = ","), degree,
                CMRSS:::pval_cre(e$Z, e$Y, k = 12, c = 0, method.list = polynomial(degree), Z.perm = e$Z.perm) * ncol(e$Z.perm),
                ref_root_count(e$Z, e$Y, 12, 0, degree, e$Z.perm)))
  }
  degrees <- c(1.5, 2.5, 6)
  p <- comb_p_val_cre(e$Z, e$Y, k = 12, c = 0, methods.list = lapply(degrees, polynomial), Z.perm = e$Z.perm)
  cat(sprintf("   combined over 1.5, 2.5, 6: CMRSS count %s, reference %s\n", p * ncol(e$Z.perm),
              ref_root_combined_count(e$Z, e$Y, 12, 0, degrees, e$Z.perm)))
}
cat("== combined test with ties on paper among the null statistics, fewer than half treated\n")
e <- ranks_as_outcomes(40, c(4, 25))
degrees <- c(1.5, 20)
p <- comb_p_val_cre(e$Z, e$Y, k = 40, c = 0, methods.list = lapply(degrees, polynomial), Z.perm = e$Z.perm)
cat(sprintf("n=40, treated 4 and 25, zeta 1.5 and 20: CMRSS count %s, reference %s\n", p * ncol(e$Z.perm),
            ref_root_combined_count(e$Z, e$Y, 40, 0, degrees, e$Z.perm)))
cat("== more than half treated, assignments drawn by CMRSS, combined\n")
n <- 200; set.seed(11); Y <- rnorm(n); Z <- as.numeric(seq_len(n) %in% sample(n, 190))
for (degrees in list(c(1.01, 100), c(1.5, 50.5))) {
  set.seed(12); Z.perm <- assign_CRE(n, 190, 1000)
  set.seed(12); p <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = lapply(degrees, polynomial), nperm = 1000)
  cat(sprintf("n=200, m=190, zeta %s: CMRSS count %s, reference %s\n", paste(degrees, collapse = " and "), p * 1000,
              ref_root_combined_count(Z, Y, n, 0, degrees, Z.perm)))
}
