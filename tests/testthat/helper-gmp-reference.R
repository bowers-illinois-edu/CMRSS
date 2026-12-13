# Reference p-values and shared examples for test-whole-number-cre.R and
# test-whole-number-cre-unchanged.R.
#
# The tests need p-values that are correct by construction, from code that
# shares no arithmetic with CMRSS. Here every rank score is a whole number
# held by the gmp package, which adds and compares whole numbers of any size
# without rounding. A p-value from these helpers is the p-value that the
# listed assignments give for the rank-sum statistic. The tests call it the
# reference p-value. It is the randomization p-value itself only when every
# possible assignment is listed.

# ref_scores() returns whole-number scores for ranks 1 to n: r for Wilcoxon
# scores, choose(r - 1, s - 1) for Stephenson scores, r^(degree - 1) for
# polynomial scores, 1 at the top j ranks and 0 below for TopCount scores,
# and 1, 2, ..., j at the top j ranks and 0 below for Ramp scores. CMRSS's
# own scores are these divided
# by one positive number (the largest score, (n + 1)^(degree - 1), or j), and
# with scale = TRUE they are also shifted by one number. The number of
# treated units is the same in every assignment, so neither step changes
# which sums of scores are at least as large as another. The whole numbers
# therefore define the same test.
ref_scores <- function(n, method.list) {
  if (method.list$name == "Wilcoxon") {
    return(gmp::as.bigz(1:n))
  }
  if (method.list$name == "Stephenson") {
    return(gmp::chooseZ(0:(n - 1), method.list$s - 1))
  }
  if (method.list$name == "Polynomial") {
    return(gmp::as.bigz(1:n)^(method.list$r - 1))
  }
  if (method.list$name == "TopCount") {
    return(gmp::as.bigz(as.numeric(1:n > n - method.list$j)))
  }
  if (method.list$name == "Ramp") {
    return(gmp::as.bigz(pmax(0, 1:n - n + method.list$j)))
  }
  stop("ref_scores() does not know the score ", method.list$name)
}

# ref_treated_ranks() returns the ranks that the treated units have under
# the hypothesis that the k-th smallest effect is at most c. It repeats what
# CMRSS's min_stat() does. It subtracts c from every treated outcome. The
# hypothesis lets the min(m, n - k) treated units with the largest outcomes
# have any effect, so the function subtracts Inf from their outcomes, which
# gives them the lowest ranks and so the smallest sum of scores that the
# hypothesis allows. The steps are written out here so that the reference
# does not call the code under test.
ref_treated_ranks <- function(Z, Y, k, c) {
  n <- length(Y)
  m <- sum(Z)
  sorted_units <- order(rank(Y, ties.method = "first"))
  sorted_treated <- sorted_units[Z[sorted_units] == 1]
  xi <- rep(c, n)
  if (k < n) {
    xi[sorted_treated[(m + 1 - min(m, n - k)):m]] <- Inf
  }
  rank(Y - Z * xi, ties.method = "first")[Z == 1]
}

# ref_null() returns the statistic of each column of Z.perm, with no
# rounding. Z.perm is a matrix of 0s and 1s with one column for each
# assignment. A 1 in row r means that the unit of rank r is treated.
ref_null <- function(Z.perm, scores) {
  do.call("c", lapply(seq_len(ncol(Z.perm)), function(j) {
    sum(scores[Z.perm[, j] == 1])
  }))
}

# ref_count() returns how many of the assignments in Z.perm have a statistic
# at least as large as the sum of the scores at the ranks that
# ref_treated_ranks() gives. The reference p-value is this count divided by
# ncol(Z.perm). The tests compare
# counts so that a failure prints two whole numbers.
ref_count <- function(Z, Y, k, c, method.list, Z.perm) {
  scores <- ref_scores(length(Y), method.list)
  observed <- sum(scores[ref_treated_ranks(Z, Y, k, c)])
  sum(ref_null(Z.perm, scores) >= observed)
}

# ref_counts_at_least() returns, for each assignment, how many assignments
# have a statistic at least as large as its own. gmp has no rank(), so each whole number becomes a string
# of digits padded with zeros to one width. Strings of digits of one width
# sort in the order of the numbers they spell.
ref_counts_at_least <- function(x) {
  key <- as.character(x)
  key <- paste0(strrep("0", max(nchar(key)) - nchar(key)), key)
  values <- sort(unique(key), method = "radix")
  place <- match(key, values)
  how_many <- tabulate(place, nbins = length(values))
  below <- cumsum(how_many) - how_many
  length(x) - below[place]
}

# ref_combined_count() returns the reference count for the combined test of
# comb_p_val_cre(). Each statistic gives every assignment a count: how many
# assignments are at least as large on that statistic. A small count means
# that the assignment is extreme on that statistic. The combined test takes
# each assignment's smallest count over the statistics, so that an
# assignment that is extreme on any one statistic is extreme for the
# combined test. It does the same for the observed data. Its p-value is the
# share of assignments whose smallest count is at most the observed smallest
# count, and this function returns the number of such assignments.
ref_combined_count <- function(Z, Y, k, c, methods.list, Z.perm) {
  n <- length(Y)
  null_counts <- NULL
  observed_counts <- NULL
  for (method.list in methods.list) {
    scores <- ref_scores(n, method.list)
    null <- ref_null(Z.perm, scores)
    observed <- sum(scores[ref_treated_ranks(Z, Y, k, c)])
    null_counts <- cbind(null_counts, ref_counts_at_least(null))
    observed_counts <- c(observed_counts, sum(null >= observed))
  }
  sum(apply(null_counts, 1, min) <= min(observed_counts))
}

# ranks_as_outcomes() returns an experiment in which the outcomes are 1 to
# n, so that unit i has rank i, and the units listed in `treated` are
# treated. Z.perm holds every assignment with the same number of treated
# units, which assign_CRE() lists when its third argument is Inf.
ranks_as_outcomes <- function(n, treated) {
  Z <- as.numeric(seq_len(n) %in% treated)
  list(n = n, Z = Z, Y = seq_len(n), Z.perm = assign_CRE(n, length(treated), Inf))
}

# stephenson() returns the list that tells CMRSS to use Stephenson scores
# with parameter s, as CMRSS builds them by default.
stephenson <- function(s, ...) {
  list(name = "Stephenson", s = s, scale = FALSE, ...)
}

# The two examples of the memo for Luke Miratrix about RIQITE
# (li-xinran/RIQITE pull request 2). In both, the outcomes are 1 to n, two
# units are treated, every assignment of two treated units is listed, and
# the hypothesis is that no effect is above 0 (k = n, c = 0).
sixty_units <- function() {
  c(ranks_as_outcomes(60, c(11, 60)), list(s = 10))
}
hundred_units <- function() {
  c(ranks_as_outcomes(100, c(31, 100)), list(s = 30))
}

# pval_cre() returns a share. The tests turn it back into a count. The count
# is not rounded, so a share that is not a whole number of assignments fails
# the comparison with the reference count.
count_from <- function(p, e) {
  p * ncol(e$Z.perm)
}
