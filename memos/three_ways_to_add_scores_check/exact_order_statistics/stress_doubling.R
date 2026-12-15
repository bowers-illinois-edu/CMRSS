# The doubling and tie-test branches of compare_disjoint(), which the
# sorting runs reach rarely. Two sets of pairs:
#   (a) random pairs of 3-rank sets, compared starting from 4 bits, so that
#       every pair goes through several doublings and the tie screen;
#   (b) the 400 closest pairs among 200,000 random 3-rank sets at
#       zeta = 1.5, found in doubles, compared from the usual 128 bits.
# check_stress.py recomputes every sign with decimal full sums.
#   Rscript memos/three_ways_to_add_scores_check/exact_order_statistics/stress_doubling.R <scratch dir>
here <- "memos/three_ways_to_add_scores_check/exact_order_statistics"
source(file.path(here, "exact_order.R"))
args <- commandArgs(trailingOnly = TRUE)
scratch <- if (length(args) > 0) { args[1] } else { tempdir() }
set.seed(99)

out <- character(0)
for (zeta in c(1.5, 2.25, 23238.89)) {
  fr <- zeta_fraction(zeta)
  n <- if (zeta > 1000) { 100000 } else { 1000 }
  bits <- character(0)
  for (i in 1:200) {
    if (zeta > 1000) {
      # ranks near the top, so that no rule settles the pair
      A <- sample(99901:100000, 3)
      B <- sample(setdiff(99901:100000, A), 3)
    } else {
      A <- sample.int(n, 3)
      B <- sample(setdiff(1:n, A), 3)
    }
    res <- compare_disjoint(A, B, fr$a, fr$q, G = 4)
    bits <- c(bits, res$how)
    out <- c(out, paste(zeta, paste(A, collapse = " "), paste(B, collapse = " "), res$sign, sep = ";"))
  }
  cat(sprintf("(a) zeta %s: settled by %s\n", format(zeta),
              paste(names(table(bits)), table(bits), collapse = ", ")))
}

# (b) near ties of sums of square roots
fr <- zeta_fraction(1.5)
n <- 20000
M <- 200000
S <- t(replicate(M, sample.int(n, 3)))
v <- rowSums(sqrt(S))
o <- order(v)
gaps <- diff(v[o])
close <- order(gaps)[1:400]
bits <- character(0)
for (j in close) {
  A0 <- S[o[j + 1], ]
  B0 <- S[o[j], ]
  A <- A0[!(A0 %in% B0)]
  B <- B0[!(B0 %in% A0)]
  res <- compare_disjoint(A, B, fr$a, fr$q)
  bits <- c(bits, res$how)
  out <- c(out, paste(1.5, paste(A0, collapse = " "), paste(B0, collapse = " "), res$sign, sep = ";"))
}
cat(sprintf("(b) zeta 1.5, closest 400 pairs (gaps in doubles from %.1e to %.1e): settled by %s\n",
            min(gaps[close]), max(gaps[close]),
            paste(names(table(bits)), table(bits), collapse = ", ")))
writeLines(out, file.path(scratch, "stress.txt"))
