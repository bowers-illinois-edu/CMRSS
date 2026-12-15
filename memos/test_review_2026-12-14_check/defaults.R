suppressMessages(devtools::load_all(".", quiet = TRUE))
dd <- CMRSS:::default_degrees; lr <- ((1 + sqrt(1 - 0.98^2)) / 0.98)^4
cat("largest ratio", lr, " b at which slide 7 passes 1.01:", exp(-1 / 1.02), "\n")
cat("n=1000:", dd(1000), " ratio", (999 / 1.02)^(1 / 9), "\n")
cat("n=30:", dd(30), "| n=200:", dd(200), "| n=200,b=.6:", dd(200, tied_share = 0.6), "\n")
for (s in CMRSS:::default_degrees_strata(c(10, 50, 100))) { cat("  ", s, "\n") }
cat("slide 7 table:", round((1 + 1 / log(1 / c(.5, .6, .7, .8, .9))) / 2, 2), "\n")
cat("ratios before rounding at 290, 291, 1452, 1453 units:", sapply(c(290, 291, 1452, 1453), function(n) { K <- length(dd(n)); c(K, round(((n - 1) / 1.02)^(1 / (K - 1)), 5)) }), "\n")
cat("lengths: n=233", length(dd(233)), " hand arithmetic:", (99 / 1.02)^(1 / 5), log(99 / 1.02) / log(lr), log(25 / 1.02) / log(lr), log(29 / 1.02) / log(lr), "\n")
cat("n=2:", dd(2), " n=3:", dd(3), " n=4:", dd(4), " n=5:", dd(5), " strata 1,2,12:", sapply(CMRSS:::default_degrees_strata(c(1, 2, 12)), paste, collapse = " "), sep = " | ")
cat("\nstrata c(1,2):", unlist(CMRSS:::default_degrees_strata(c(1, 2))), " strata c(1,1):", unlist(CMRSS:::default_degrees_strata(c(1, 1))), "\n")
# lowest correlation, as the test helper computes it, on a finer grid
lowcor <- function(degrees, n, len) { u <- seq_len(n) / (n + 1); x <- seq(log(2 * degrees[1] - 1), log(2 * max(degrees) - 1), length.out = len)
  min(vapply((exp(x) + 1) / 2, function(d) { max(vapply(degrees, function(s) { cor(u^(d - 1), u^(s - 1)) }, numeric(1))) }, numeric(1))) }
for (n in c(12, 290, 1452)) { cat("n =", n, "lowest correlation with 300 and 3000 grid points:", round(lowcor(dd(n), n, 300), 5), round(lowcor(dd(n), n, 3000), 5), "\n") }
# does any n up to 5000 give a lowest correlation below 0.98? (coarse grid of 60 points, sizes where a value is about to be added)
sizes <- 4:3000; K <- sapply(sizes, function(n) { length(dd(n)) }); edge <- sizes[c(diff(K) > 0, FALSE)]
cat("sizes just before the set gains a value:", edge, "\n")
cat("their lowest correlations:", round(sapply(edge, function(n) { lowcor(dd(n), n, 200) }), 4), "\n")
cat("with b = 0.8:", round(sapply(c(50, 200, 1000), function(n) { lowcor(dd(n, tied_share = 0.8), n, 200) }), 4), "\n")
cat("strata sets (highest = size):", round(sapply(c(5, 12, 13, 50), function(n) { lowcor(dd(n, highest = n), n, 200) }), 4), "\n")
