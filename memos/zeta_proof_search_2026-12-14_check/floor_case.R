# One unit falls to the floor 0 when treated. H_{12,0} is true. We list all
# 924 assignments and compute the p-value with the set of zeta that
# cmrss() would compute from the observed outcomes.
suppressMessages(devtools::load_all(".", quiet = TRUE))
poly <- function(zetas) { lapply(zetas, function(z) { list(name = "Polynomial", r = z, std = TRUE, scale = FALSE) }) }
n <- 12; m <- 6; Z.all <- assign_CRE(n, m, Inf)
y0 <- c(0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 1); tau <- c(rep(0, 11), -1)
p <- vapply(seq_len(ncol(Z.all)), function(j) {
  z <- Z.all[, j]; y <- y0 + z * tau
  zetas <- CMRSS:::default_degrees(n, tied_share = CMRSS:::tied_share_at_lowest(y))
  suppressWarnings(comb_p_val_cre(z, y, k = n, c = 0, methods.list = poly(zetas), Z.perm = Z.all))
}, numeric(1))
for (t in c(90, 679) / 924) { cat("924 * t =", 924 * t, "; 924 * P(p <= t) =", sum(p <= t + 1e-12), "\n") }
