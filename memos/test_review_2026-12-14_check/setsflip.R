suppressMessages(devtools::load_all(".", quiet = TRUE))
source("tests/testthat/helper-gmp-reference.R"); source("tests/testthat/helper-polynomial-reference.R")
ns <- asNamespace("CMRSS")
e3 <- ranks_as_outcomes(150, c(81, 100))
cat("zeta 2.5, n = 150, ranks 81 and 100 observed: CMRSS", CMRSS:::pval_cre(e3$Z, e3$Y, k = 150, c = 0, method.list = polynomial(2.5), Z.perm = e3$Z.perm) * ncol(e3$Z.perm),
    " reference", ref_root_count(e3$Z, e3$Y, 150, 0, 2.5, e3$Z.perm), "\n")
n <- 300; m <- 210; D <- 1500
set.seed(31); Y <- rnorm(n); set.seed(32); Z.perm <- assign_CRE(n, m, D)
Z <- as.numeric(rank(Y) %in% which(Z.perm[, 1200] == 1))
cases <- list(c(1.5, 150), c(1.01, 75.5), c(100.5, 150))
refs <- lapply(cases, function(d) { c(ref_root_count(Z, Y, n, 0, d[2], Z.perm), ref_root_combined_count(Z, Y, n, 0, d, Z.perm)) })
run <- function(label) { for (b in c(2.5e7, 100)) { unlockBinding("exact_store_budget", ns); assign("exact_store_budget", b, envir = ns)
  for (i in seq_along(cases)) { d <- cases[[i]]; ml <- lapply(d, polynomial)
    got <- tryCatch({ set.seed(32); a <- CMRSS:::pval_cre(Z, Y, k = n, c = 0, method.list = ml[[2]], nperm = D) * D
                      set.seed(32); c(a, comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = ml, nperm = D) * D) }, error = function(e) { paste("ERROR", conditionMessage(e)) })
    cat(sprintf("[%s] budget %g zeta %s: reference %s, CMRSS %s\n", label, b, paste(d, collapse = ","), paste(refs[[i]], collapse = ","), paste(got, collapse = ","))) } } }
run("as it stands")
txt <- deparse(get("exact_sets_from_indices", ns), width.cutoff = 500L); pat <- "[rev(seq_len(store$mm)), , drop = FALSE]"; stopifnot(any(grepl(pat, txt, fixed = TRUE)))
f <- eval(parse(text = sub(pat, "[seq_len(store$mm), , drop = FALSE]", txt, fixed = TRUE))); environment(f) <- ns; unlockBinding("exact_sets_from_indices", ns); assign("exact_sets_from_indices", f, envir = ns)
run("control ranks left in increasing order")
