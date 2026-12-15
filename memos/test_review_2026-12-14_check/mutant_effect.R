args <- commandArgs(trailingOnly = TRUE); mutant <- args[1]
suppressMessages(devtools::load_all(".", quiet = TRUE))
source("tests/testthat/helper-gmp-reference.R"); source("tests/testthat/helper-polynomial-reference.R")
ns <- asNamespace("CMRSS")
put <- function(name, value) { unlockBinding(name, ns); environment(value) <- ns; assign(name, value, envir = ns) }
edit_body <- function(name, pattern, replacement) { txt <- deparse(get(name, envir = ns), width.cutoff = 500L); stopifnot(any(grepl(pattern, txt, fixed = TRUE))); put(name, eval(parse(text = sub(pattern, replacement, txt, fixed = TRUE)))) }
if (mutant == "tailflip") { put("exact_tail_shares", function(x) { grp <- exact_null_order(x); D <- x$D; up_to <- cumsum(tabulate(grp)); (D - c(0L, up_to)[grp]) / D }) }
if (mutant == "strictflip") { edit_body("exact_share_at_least", "strict = TRUE", "strict = FALSE") }
if (mutant == "setsflip") { edit_body("exact_sets_from_indices", "[rev(seq_len(store$mm)), , drop = FALSE]", "[seq_len(store$mm), , drop = FALSE]") }
if (mutant == "merge") { edit_body("exact_sign_disjoint", "if (ctx$q == 1 && ctx$a * log2(max(A, B)) <= 4096) {", "if (TRUE) { return(0L) }; if (FALSE) {") }
e <- ranks_as_outcomes(12, setdiff(1:12, c(3, 12))); degrees <- c(1.5, 2.5, 6)
a <- CMRSS:::pval_cre(e$Z, e$Y, k = 12, c = 0, method.list = polynomial(1.5), Z.perm = e$Z.perm) * 66
b <- comb_p_val_cre(e$Z, e$Y, k = 12, c = 0, methods.list = lapply(degrees, polynomial), Z.perm = e$Z.perm) * 66
n <- 200; set.seed(11); Y <- rnorm(n); Z <- as.numeric(seq_len(n) %in% sample(n, 190))
set.seed(12); d <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = lapply(c(1.5, 50.5), polynomial), nperm = 1000) * 1000
N <- 5000; nn <- N + 30; A <- N + c(0, 5, 6, 16, 17, 22); B <- N + c(1, 2, 10, 12, 20, 21); Zp <- treated_columns(nn, list(A, B))
g <- CMRSS:::pval_cre(as.numeric(seq_len(nn) %in% B), seq_len(nn), k = nn, c = 0, method.list = polynomial(1.5), Z.perm = Zp) * 2
cat(sprintf("[%s] n=12, 10 treated, zeta 1.5: %s (paper 40); combined: %s (paper 46); n=200, 190 treated, drawn, combined: %s (paper 66); near tie, larger set observed: %s (paper 1)\n", mutant, a, b, d, g))
