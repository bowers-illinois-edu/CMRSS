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

report <- function(label, ref, got, after) {
  cat(sprintf("%s: reference %s, CMRSS %s, next runif %.6f | redraws %d, slack comparisons %d, keyed on top ranks %d\n", label,
              paste(ref, collapse = ","), paste(got, collapse = ","), after, hits$full, hits$slack, hits$tail))
}
for (case in list(c(300, 150), c(300, 210))) {
  n <- case[1]; m <- case[2]; D <- 1500
  set.seed(31); Y <- rnorm(n)
  set.seed(32); Z.perm <- assign_CRE(n, m, D)
  # The observed assignment is draw 1200, so it ties with that draw, and three more
  # columns repeat draws or differ from one only in two low ranks.
  Z <- as.numeric(rank(Y) %in% which(Z.perm[, 1200] == 1))
  for (degrees in list(c(1.5, n / 2), c(1.01, 75.5))) {
    ml <- lapply(degrees, polynomial)
    ref_last <- ref_root_count(Z, Y, n, 0, degrees[2], Z.perm)
    ref_comb <- ref_root_combined_count(Z, Y, n, 0, degrees, Z.perm)
    for (b in c(2.5e7, 100)) {
      set_budget(b); hits$full <- 0; hits$slack <- 0; hits$tail <- 0
      set.seed(32); got1 <- CMRSS:::pval_cre(Z, Y, k = n, c = 0, method.list = ml[[2]], nperm = D) * D; a1 <- runif(1)
      set.seed(32); got2 <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = ml, nperm = D) * D; a2 <- runif(1)
      got3 <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = ml, Z.perm = Z.perm) * D
      report(sprintf("n=%d m=%d zeta=%s budget=%g drawn: single(last), combined, combined with Z.perm", n, m, paste(degrees, collapse = ","), b),
             c(ref_last, ref_comb, ref_comb), c(got1, got2, got3), a1 + a2)
    }
  }
  # Supplied Z.perm with repeated columns and columns that differ only below the top 64 ranks.
  Zp <- Z.perm[, 1:400]
  base <- Zp[, 7]; low <- which(base == 1)[1:2]; free <- which(base == 0); free <- free[free < max(low)][1:2]
  v <- base; v[low[1]] <- 0; v[free[1]] <- 1
  w <- base; w[low[2]] <- 0; w[free[2]] <- 1
  Zp <- cbind(Zp, base, base, v, w, v)
  Zobs <- as.numeric(rank(Y) %in% which(base == 1))
  for (degrees in list(c(1.5, n / 2), c(2.5, 20.25))) {
    ml <- lapply(degrees, polynomial)
    ref_s <- sapply(degrees, function(d) { ref_root_count(Zobs, Y, n, 0, d, Zp) })
    ref_c <- ref_root_combined_count(Zobs, Y, n, 0, degrees, Zp)
    for (b in c(2.5e7, 100)) {
      set_budget(b); hits$full <- 0; hits$slack <- 0; hits$tail <- 0
      got_s <- sapply(ml, function(x) { CMRSS:::pval_cre(Zobs, Y, k = n, c = 0, method.list = x, Z.perm = Zp) * ncol(Zp) })
      got_c <- comb_p_val_cre(Zobs, Y, k = n, c = 0, methods.list = ml, Z.perm = Zp) * ncol(Zp)
      report(sprintf("n=%d m=%d zeta=%s budget=%g repeated columns: singles, combined", n, m, paste(degrees, collapse = ","), b), c(ref_s, ref_c), c(got_s, got_c), 0)
    }
  }
}
