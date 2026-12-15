# The store keeps whole sets while they fit in exact_store_budget integers
# and only the top ranks beyond it (R/exact_store.R). No test in the package
# reaches the second case, so this script lowers the budget and compares
# CMRSS's counts with the reference of helper-polynomial-reference.R, which
# shares no code with CMRSS.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
invisible(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
ns <- asNamespace("CMRSS")
set_budget <- function(b) {
  unlockBinding("exact_store_budget", ns)
  assign("exact_store_budget", b, envir = ns)
  lockBinding("exact_store_budget", ns)
}
failures <- 0
check <- function(what, got, want) {
  ok <- isTRUE(all.equal(got, want))
  if (!ok) { failures <<- failures + 1 }
  cat(sprintf("%-60s CMRSS %8s  reference %8s  %s\n", what, format(got), format(want),
              if (ok) { "same" } else { "DIFFERENT" }))
}

n <- 400
D <- 2000
for (m in c(100, 300)) {
  set.seed(1000 + m)
  Y <- rnorm(n)
  Z <- as.numeric(seq_len(n) %in% sample(n, m))
  set.seed(77)
  Z.perm <- assign_CRE(n, m, D)
  for (degree in c(200.5, 15.501, 2, 1.01)) {
    for (budget in c(2.5e7, 2e4)) {
      set_budget(budget)
      for (k in c(n, n - 3)) {
        # Listed assignments.
        p <- pval_cre(Z, Y, k = k, c = 0, method.list = polynomial(degree), Z.perm = Z.perm)
        check(sprintf("m %d degree %s budget %g k %d listed", m, degree, budget, k),
              p * D, ref_root_count(Z, Y, k, 0, degree, Z.perm))
        # Drawn from a seed: the same assignments, and the same state of the
        # generator afterwards as assign_CRE() leaves.
        set.seed(77)
        p <- pval_cre(Z, Y, k = k, c = 0, method.list = polynomial(degree), nperm = D)
        state_after <- .Random.seed
        set.seed(77)
        invisible(assign_CRE(n, m, D))
        check(sprintf("m %d degree %s budget %g k %d drawn", m, degree, budget, k),
              p * D, ref_root_count(Z, Y, k, 0, degree, Z.perm))
        check("  state of the generator afterwards", identical(state_after, .Random.seed), TRUE)
      }
      # Observed sets that equal a draw, and that are one rank from a draw.
      for (j in c(5, 6)) {
        Zj <- Z.perm[, j]
        if (j == 6) {
          # Move the lowest treated rank of draw 6 down by one when possible.
          low <- min(which(Zj == 1))
          if (low > 1 && Zj[low - 1] == 0) { Zj[low] <- 0; Zj[low - 1] <- 1 }
        }
        Yr <- seq_len(n)
        p <- pval_cre(Zj, Yr, k = n, c = 0, method.list = polynomial(degree), Z.perm = Z.perm)
        check(sprintf("m %d degree %s budget %g observed near draw %d", m, degree, budget, j),
              p * D, ref_root_count(Zj, Yr, n, 0, degree, Z.perm))
      }
      # The combined test needs the order of every draw.
      degrees <- c(1.01, degree)
      p <- comb_p_val_cre(Z, Y, k = n, c = 0,
                          methods.list = lapply(degrees, function(d) { polynomial(d) }),
                          Z.perm = Z.perm)
      check(sprintf("m %d degrees 1.01, %s budget %g combined", m, degree, budget),
            p * D, ref_root_combined_count(Z, Y, n, 0, degrees, Z.perm))
    }
  }
}
set_budget(2.5e7)
cat("comparisons that differ:", failures, "\n")
