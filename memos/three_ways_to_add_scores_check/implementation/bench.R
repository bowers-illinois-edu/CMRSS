# Time one call of the exact route at the size the lead asked for. Run one
# case per R process under /usr/bin/time -l, so that the peak memory it
# reports belongs to that case alone.
#   Rscript bench.R pval 10801.06   pval_cre() at one degree
#   Rscript bench.R comb            comb_p_val_cre() over the three degrees
#   Rscript bench.R ci              com_conf_quant_larger_cre() at n = 2,000
args <- commandArgs(trailingOnly = TRUE)
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
polynomial <- function(degree) { list(name = "Polynomial", r = degree, std = TRUE, scale = FALSE) }
case <- args[1]
if (case %in% c("pval", "comb")) {
  n <- 100000
  m <- 1000
  set.seed(20261214)
  Z <- as.numeric(seq_len(n) %in% sample(n, m))
  Y <- rnorm(n) + 0.5 * Z
  set.seed(1)
  if (case == "pval") {
    degree <- as.numeric(args[2])
    seconds <- system.time({
      p <- pval_cre(Z, Y, k = n, c = 0, method.list = polynomial(degree), nperm = 10000)
    })[["elapsed"]]
    cat(sprintf("pval_cre degree %s: p = %s, %.1f seconds\n", args[2], format(p), seconds))
  } else {
    degrees <- c(10801.06, 23238.89, 50000)
    seconds <- system.time({
      p <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = lapply(degrees, polynomial),
                          nperm = 10000)
    })[["elapsed"]]
    cat(sprintf("comb_p_val_cre three degrees: p = %s, %.1f seconds\n", format(p), seconds))
  }
}
if (case == "ci") {
  n <- 2000
  m <- 1000
  set.seed(20261214)
  Z <- as.numeric(seq_len(n) %in% sample(n, m))
  Y <- rnorm(n) + Z * rexp(n)
  degrees <- c(1.01, 31.62, 1000)
  set.seed(1)
  seconds <- system.time({
    limits <- com_conf_quant_larger_cre(Z, Y, lapply(degrees, polynomial), nperm = 10000,
                                        set = "treat", alpha = 0.05, tol = 0.01)
  })[["elapsed"]]
  cat(sprintf("com_conf_quant_larger_cre n = 2000, m = 1000, three degrees: %.1f seconds\n", seconds))
  cat("finite limits:", sum(is.finite(limits)), " largest limit:", max(limits), "\n")
}
