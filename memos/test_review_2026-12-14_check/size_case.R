suppressMessages(devtools::load_all(".", quiet = TRUE))
poly <- function(degrees) { lapply(degrees, function(d) { list(name = "Polynomial", r = d, std = TRUE, scale = FALSE) }) }
n <- 10; m <- 5; Z.all <- assign_CRE(n, m, Inf)
y0 <- c(0, 0, 0, 6, 0, 0, 5, 2, 0, 1); tau <- c(-6, 0, 0, 0, 0, 0, 0, 0, 0, -1)
out <- t(vapply(seq_len(ncol(Z.all)), function(j) {
  z <- Z.all[, j]; y <- y0 + z * tau; b <- CMRSS:::tied_share_at_lowest(y)
  d <- CMRSS:::default_degrees(n, tied_share = b)
  c(b, d[1], length(d),
    suppressWarnings(comb_p_val_cre(z, y, k = n, c = 0, methods.list = poly(d), Z.perm = Z.all)),
    suppressWarnings(comb_p_val_cre(z, y, k = n, c = 0, methods.list = poly(CMRSS:::default_degrees(n)), Z.perm = Z.all)),
    suppressWarnings(comb_p_val_cre(z, y, k = n, c = 0, methods.list = poly(CMRSS:::default_degrees(n, tied_share = 0.6)), Z.perm = Z.all)))
}, numeric(6)))
print(table(b = out[, 1], lowest = out[, 2]))
for (col in 4:6) { p <- out[, col]; ts <- sort(unique(p)); ex <- vapply(ts, function(t) { mean(p <= t) - t }, numeric(1))
  cat(c("set chosen from the observed outcomes", "set fixed, 1.01 to 5", "set fixed, 1.48 to 5")[col - 3], ": largest P(p <= t) - t =", round(max(ex), 5), "at t =", round(ts[which.max(ex)], 5),
      "; 252 * P(p <= t) =", sum(p <= ts[which.max(ex)]), "; 252 * t =", 252 * ts[which.max(ex)], "\n") }
