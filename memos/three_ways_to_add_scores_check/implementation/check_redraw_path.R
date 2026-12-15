# The store keeps only the top ranks of each draw when the budget is low,
# and draws a chunk again when a comparison needs a whole set. A comparison
# needs one when the observed set equals a drawn set, or differs from it
# only below the kept ranks. Here CMRSS draws the assignments from a seed,
# the observed assignment is one of the draws (or that draw with its lowest
# treated rank moved down by one), and the count is compared with the
# reference. The script also counts the calls of sample.int() that come
# from drawing chunks again, and checks the generator's state afterwards.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
invisible(testthat::source_test_helpers("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", env = globalenv()))
ns <- asNamespace("CMRSS")
unlockBinding("exact_store_budget", ns)
assign("exact_store_budget", 2e4, envir = ns)
lockBinding("exact_store_budget", ns)
calls <- 0
trace("sample.int", tracer = quote(calls <<- calls + 1), print = FALSE, where = baseenv())
n <- 400
D <- 2000
failures <- 0
for (m in c(100, 300)) {
  set.seed(77)
  Z.perm <- assign_CRE(n, m, D)
  for (degree in c(200.5, 15.501, 1.5, 1.01)) {
    for (j in c(1500, 1501)) {
      Zj <- Z.perm[, j]
      if (j == 1501) {
        low <- min(which(Zj == 1))
        if (low > 1 && Zj[low - 1] == 0) { Zj[low] <- 0; Zj[low - 1] <- 1 }
      }
      Y <- seq_len(n)
      set.seed(77)
      calls <- 0
      p <- pval_cre(Zj, Y, k = n, c = 0, method.list = polynomial(degree), nperm = D)
      redrawn <- calls - D
      state <- .Random.seed
      set.seed(77)
      invisible(assign_CRE(n, m, D))
      same_state <- identical(state, .Random.seed)
      reference <- ref_root_count(Zj, Y, n, 0, degree, Z.perm)
      ok <- p * D == reference && same_state
      if (!ok) { failures <- failures + 1 }
      cat(sprintf("m %d degree %s observed %s: CMRSS %d reference %d, sample.int() calls to redraw %d, state %s\n",
                  m, degree, if (j == 1500) { "equal to draw 1500" } else { "next to draw 1501" },
                  round(p * D), reference, redrawn, if (same_state) { "same" } else { "DIFFERENT" }))
    }
  }
}
cat("cases that differ:", failures, "\n")
