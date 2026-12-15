Sys.setenv(NOT_CRAN = "true")
suppressMessages(devtools::load_all(".", quiet = TRUE))
source("tests/testthat/helper-gmp-reference.R"); source("tests/testthat/helper-polynomial-reference.R")
ns <- asNamespace("CMRSS")
hits <- new.env(); hits$full <- 0; hits$slack <- 0; hits$tail <- 0
o_full <- get("exact_store_full", ns); o_cd <- get("exact_compare_draw", ns); o_km <- get("exact_keys_matrix", ns)
wrap <- function(name, f) { unlockBinding(name, ns); environment(f) <- ns; assign(name, f, envir = ns) }
assign("hits", hits, envir = globalenv()); assign("o_full", o_full, globalenv()); assign("o_cd", o_cd, globalenv()); assign("o_km", o_km, globalenv())
wrap("exact_store_full", function(store, ids) { if (store$K < store$mm) { hits$full <- hits$full + 1 }; o_full(store, ids) })
wrap("exact_compare_draw", function(x, d, S) { if (x$store$K < x$store$mm) { hits$slack <- hits$slack + 1 }; o_cd(x, d, S) })
wrap("exact_keys_matrix", function(X, e, n, from = rep(1L, ncol(X)), m_total = nrow(X)) { if (m_total > nrow(X)) { hits$tail <- hits$tail + 1 }; o_km(X, e, n, from, m_total) })
set_budget <- function(v) { unlockBinding("exact_store_budget", ns); assign("exact_store_budget", v, envir = ns) }
run <- function(n, m, D, degrees, budget, Yfun) {
  set.seed(21); Y <- Yfun(n); Z <- as.numeric(seq_len(n) %in% sample(n, m))
  set.seed(22); Z.perm <- assign_CRE(n, m, D)
  ml <- lapply(degrees, polynomial)
  for (k in c(n, n - 2)) {
    ref_single <- sapply(degrees, function(d) { ref_root_count(Z, Y, k, 0, d, Z.perm) })
    ref_comb <- ref_root_combined_count(Z, Y, k, 0, degrees, Z.perm)
    for (b in c(2.5e7, budget)) {
      set_budget(b); hits$full <- 0; hits$slack <- 0; hits$tail <- 0
      sup_single <- sapply(ml, function(x) { CMRSS:::pval_cre(Z, Y, k = k, c = 0, method.list = x, Z.perm = Z.perm) * D })
      sup_comb <- comb_p_val_cre(Z, Y, k = k, c = 0, methods.list = ml, Z.perm = Z.perm) * D
      set.seed(22); drawn_single <- CMRSS:::pval_cre(Z, Y, k = k, c = 0, method.list = ml[[length(ml)]], nperm = D) * D
      set.seed(22); drawn_comb <- comb_p_val_cre(Z, Y, k = k, c = 0, methods.list = ml, nperm = D) * D
      after <- runif(1)
      cat(sprintf("n=%d m=%d D=%d zeta=%s k=%d budget=%g | single: ref %s, Z.perm %s, drawn(last) %s | combined: ref %s, Z.perm %s, drawn %s | next runif %.6f | redraws %d, slack comparisons %d, keyed on top ranks %d\n",
                  n, m, D, paste(degrees, collapse = ","), k, b, paste(ref_single, collapse = ","), paste(sup_single, collapse = ","), drawn_single,
                  ref_comb, sup_comb, drawn_comb, after, hits$full, hits$slack, hits$tail))
    }
  }
}
run(300, 150, 1000, c(1.01, 2.5, 150), 100, rnorm)
run(300, 150, 1000, c(1.5, 75.5), 100, rnorm)
run(300, 200, 1000, c(1.5, 150), 100, rnorm)
# ties among whole sets at a low degree: many draws with equal statistics on paper need whole sets
run(200, 100, 3000, c(1.5, 2), 100, rnorm)
