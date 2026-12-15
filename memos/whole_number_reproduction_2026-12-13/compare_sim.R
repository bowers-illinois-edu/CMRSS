# Compare the simulation results: saved in the paper's repository, rerun
# with the paper's packages (A), and rerun with the new packages (B).
f <- commandArgs(TRUE)
saved <- readRDS(f[1])$cre.array; A <- readRDS(f[2])$cre.array; B <- readRDS(f[3])$cre.array
cat("dimensions (sigma, method, iteration, treated unit):", dim(A), "\n")
cat("methods:", dimnames(A)[[2]], "\n")
report <- function(x, y, what) {
  for (meth in dimnames(x)[[2]]) {
    a <- x[, meth, , ]; b <- y[, meth, , ]
    d <- a != b
    gap <- abs(a - b); gap[!is.finite(gap)] <- NA
    cat(sprintf("%-26s %-5s limits %6d  differ %5d  by more than 1e-6: %5d  largest %.4f  one infinite, other finite: %d\n",
                what, meth, length(a), sum(d), sum(gap > 1e-6, na.rm = TRUE), max(c(gap, 0), na.rm = TRUE), sum(is.finite(a) != is.finite(b))))
  }
}
report(saved, A, "saved vs paper pkgs")
report(A, B, "paper pkgs vs new")
mA <- readRDS(f[2])$cre.result; mB <- readRDS(f[3])$cre.result
for (meth in dimnames(mA)[[2]]) { cat(sprintf("medians, %-5s: differ %d of %d; largest %.4f\n", meth, sum(mA[, meth, ] != mB[, meth, ]), length(mA[, meth, ]), max(c(abs(mA[, meth, ] - mB[, meth, ])[is.finite(mA[, meth, ]) & is.finite(mB[, meth, ])], 0)))) }
