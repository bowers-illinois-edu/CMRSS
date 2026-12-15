# Reference p-values for polynomial scores at any degree with at most three
# decimals, for test-whole-number-polynomial-cre.R.
#
# The polynomial score of rank r is (r / (n + 1))^(zeta - 1). When zeta is not
# a whole number the score is not a fraction, so helper-gmp-reference.R cannot
# hold it. The functions here hold a whole number for each score that orders
# every sum of scores as the scores on paper do, and they check that order
# instead of assuming it.
#
# Write zeta - 1 as the fraction a / q in lowest terms: 14.501 is 14501/1000.
# Dividing every score by (n + 1)^(a / q) changes no comparison, because every
# assignment has the same number of treated units, so the score of rank r can
# be r^(a / q). Write r as a product of primes and split r^(a / q) into a whole
# number t times the q-th root of a whole number k that has no q-th power as a
# factor: at a / q = 1/2, rank 8 = 2^3 gives t = 2 and k = 2, so 8^(1/2) is
# 2 * sqrt(2). The functions compute the q-th root of each k once, as the whole
# part of 2^G times the root, with whole-number arithmetic alone, and store
# the score of rank r as t times that whole number. Ranks with the same k share
# one root.
#
# Two consequences make the order checkable.
# 1. Each stored root falls short of 2^G times the true root by less than 1,
#    so a stored score falls short of 2^G r^(a / q) by less than its t. A sum
#    of stored scores falls short of its true value by less than the sum of
#    the t of its terms.
# 2. Besicovitch (1940, J. London Math. Soc. 15: 3-6, Corollary 1 on p. 6):
#    q-th roots of different whole numbers with no q-th power as a factor are
#    linearly independent over the rational numbers. So two sums of scores are
#    equal on paper exactly when, for every k, the t of the terms with that k
#    add to the same total.
# So when two stored sums differ by more than the sum of the t of both sides,
# their order is the order on paper. When they differ by less, the functions
# compare the totals of t for every k. Equal totals mean the two sums are
# equal on paper. Unequal totals mean the stored sums cannot decide the
# order, and the functions stop with an error rather than guess.
#
# A simulated numerical analyst proposed this construction on 2026-12-13.
# Compared with p-values computed to 120 digits in 14,160 cases
# (Memos/cmrss_memos/three_ways_to_add_scores_check/every_assignment.R), it agreed in
# every case.
# (Memos/ is in combined_stephenson_tests, the private repository of the paper.)

# ref_whole_root() returns the largest whole number x with x^q <= N, by
# Newton's method on whole numbers. The start is above the root, and each
# step stays at or above it until the step that would go below, so the loop
# ends at the root.
ref_whole_root <- function(N, q) {
  if (q == 1) {
    return(N)
  }
  x <- gmp::as.bigz(2)^(gmp::sizeinbase(N, 2) %/% q + 1)
  repeat {
    y <- ((q - 1) * x + N %/% x^(q - 1)) %/% q
    if (y >= x) {
      break
    }
    x <- y
  }
  x
}

# ref_root_parts() returns, for ranks 1 to n at this degree and for sums over m
# treated units: the stored score of each rank, its t, and its k as a string.
# The scores of each (n, m, degree) are computed once and kept, because the
# tests ask for the same scores many times.
ref_root_cache <- new.env()
ref_root_parts <- function(n, m, degree) {
  key <- paste(n, m, format(degree, nsmall = 3))
  if (is.null(ref_root_cache[[key]])) {
    ref_root_cache[[key]] <- ref_root_parts_compute(n, m, degree)
  }
  ref_root_cache[[key]]
}

ref_root_parts_compute <- function(n, m, degree) {
  power <- gmp::as.bigq(round((degree - 1) * 1000), 1000)
  a <- as.integer(gmp::numerator(power))
  q <- as.integer(gmp::denominator(power))
  # G leaves 128 binary digits below the smallest score, rank 1, whose score
  # is 2^G times 1, after the error of a sum, which is below the sum of at
  # most n values of t, each below 2^(a / q * log2(n)).
  G <- 128 + ceiling(a / q * log2(n)) + ceiling(log2(n))
  if (q == 1) {
    # A whole power: t = r^a and k = 1, so no root and no factorization.
    t_of <- gmp::as.bigz(seq_len(n))^a
    return(list(score = t_of * gmp::as.bigz(2)^G, t = t_of, k = rep("1", n)))
  }
  roots <- list()
  t_of <- gmp::as.bigz(rep(1, n))
  k_of <- rep("1", n)
  score <- gmp::as.bigz(rep(0, n))
  for (r in seq_len(n)) {
    t <- gmp::as.bigz(1)
    k <- gmp::as.bigz(1)
    if (r > 1) {
      primes <- table(as.character(gmp::factorize(r)))
      for (p in names(primes)) {
        e <- a * as.integer(primes[[p]])
        t <- t * gmp::as.bigz(p)^(e %/% q)
        k <- k * gmp::as.bigz(p)^(e %% q)
      }
    }
    key <- as.character(k)
    if (is.null(roots[[key]])) {
      roots[[key]] <- ref_whole_root(k * gmp::as.bigz(2)^(q * G), q)
    }
    t_of[r] <- t
    k_of[r] <- key
    score[r] <- t * roots[[key]]
  }
  list(score = score, t = t_of, k = k_of)
}

# ref_root_compare() returns -1, 0, or 1 as the sum of the scores of ranks x
# is below, equal to, or above the sum of the scores of ranks y on paper. It
# stops with an error when the stored scores cannot decide.
ref_root_compare <- function(parts, x, y) {
  shared <- intersect(x, y)
  x <- setdiff(x, shared)
  y <- setdiff(y, shared)
  if (length(x) == 0 && length(y) == 0) {
    return(0)
  }
  difference <- sum(parts$score[x]) - sum(parts$score[y])
  bound <- sum(parts$t[c(x, y)])
  if (difference > bound) {
    return(1)
  }
  if (difference < -bound) {
    return(-1)
  }
  totals <- function(ranks) {
    keys <- parts$k[ranks]
    sapply(sort(unique(parts$k[c(x, y)])), function(kk) {
      as.character(sum(c(gmp::as.bigz(0), parts$t[ranks][keys == kk])))
    })
  }
  if (identical(totals(x), totals(y))) {
    return(0)
  }
  stop("ref_root_compare(): the stored scores cannot order two sums. ",
       "Raise G in ref_root_parts_compute().")
}

# ref_root_count() returns how many columns of Z.perm give a statistic at
# least as large as the observed one, on paper, under the hypothesis that the
# k-th smallest effect is at most c. The p-value on paper is this count
# divided by ncol(Z.perm).
ref_root_count <- function(Z, Y, k, c, degree, Z.perm) {
  parts <- ref_root_parts(length(Y), sum(Z), degree)
  observed <- ref_treated_ranks(Z, Y, k, c)
  observed_sum <- sum(parts$score[observed])
  observed_t <- sum(parts$t[observed])
  sets <- lapply(seq_len(ncol(Z.perm)), function(j) { which(Z.perm[, j] == 1) })
  difference <- do.call("c", lapply(sets, function(s) { sum(parts$score[s]) })) - observed_sum
  bound <- do.call("c", lapply(sets, function(s) { sum(parts$t[s]) })) + observed_t
  # A difference larger than the bound settles the comparison. The rest go
  # to ref_root_compare(), which also recognizes sums equal on paper.
  at_least <- difference > bound
  undecided <- which(!(difference > bound) & !(difference < -bound))
  for (j in undecided) {
    at_least[j] <- ref_root_compare(parts, sets[[j]], observed) >= 0
  }
  sum(at_least)
}

# ref_root_counts_at_least() returns, for each column of Z.perm, how many
# columns give a statistic at least as large as its own, on paper. It sorts
# the columns by their stored sums and checks every adjacent pair with
# ref_root_compare(). When every adjacent pair is in order the whole list is,
# so each count is right.
ref_root_counts_at_least <- function(parts, Z.perm) {
  sets <- lapply(seq_len(ncol(Z.perm)), function(j) { which(Z.perm[, j] == 1) })
  sums <- do.call("c", lapply(sets, function(s) { sum(parts$score[s]) }))
  # Strings of digits sort in the order of the numbers they spell once the
  # shorter strings come first.
  digits <- nchar(as.character(sums))
  ascending <- order(digits, as.character(sums), method = "radix")
  # run[i] is the position at which the run of statistics equal on paper to
  # the i-th smallest begins.
  B <- length(sets)
  run <- seq_len(B)
  for (i in seq_len(B)[-1]) {
    order_here <- ref_root_compare(parts, sets[[ascending[i]]], sets[[ascending[i - 1]]])
    if (order_here < 0) {
      stop("ref_root_counts_at_least(): stored sums out of order")
    }
    if (order_here == 0) {
      run[i] <- run[i - 1]
    }
  }
  counts <- integer(B)
  counts[ascending] <- B - run + 1L
  counts
}

# ref_root_combined_count() does for several degrees what ref_combined_count()
# in helper-gmp-reference.R does for several named scores: each column's
# smallest count over the degrees, compared with the observed smallest count.
ref_root_combined_count <- function(Z, Y, k, c, degrees, Z.perm) {
  null_counts <- NULL
  observed_counts <- NULL
  for (degree in degrees) {
    parts <- ref_root_parts(length(Y), sum(Z), degree)
    null_counts <- cbind(null_counts, ref_root_counts_at_least(parts, Z.perm))
    observed_counts <- c(observed_counts, ref_root_count(Z, Y, k, c, degree, Z.perm))
  }
  sum(apply(null_counts, 1, min) <= min(observed_counts))
}

# polynomial() returns the list that tells CMRSS to use polynomial scores of
# this degree, as cmrss() builds them.
polynomial <- function(degree, std = TRUE, scale = FALSE) {
  list(name = "Polynomial", r = degree, std = std, scale = scale)
}

# treated_columns() returns a Z.perm whose columns treat the given sets of
# ranks among n units, one set for each column. With outcomes 1 to n, rank r
# is unit r.
treated_columns <- function(n, sets) {
  Z.perm <- matrix(0, nrow = n, ncol = length(sets))
  for (j in seq_along(sets)) {
    Z.perm[sets[[j]], j] <- 1
  }
  Z.perm
}
