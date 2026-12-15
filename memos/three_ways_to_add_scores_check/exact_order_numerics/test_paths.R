# Checks of the routes inside exact_cmp() that tests (a) and (b) do not
# reach: ties on paper between different sets of ranks, decided by whole
# numbers (the kernel route) and, with the exact whole numbers and the table
# of all ranks forbidden, by bounds plus arithmetic modulo primes (the
# numeric route).
#
# Run from this folder:  Rscript test_paths.R

source("exact_order.R")

report <- function(label, got, want) {
  cat(sprintf("%-72s got %2d, want %2d  %s\n", label, got, want,
              if (got == want) { "ok" } else { "WRONG" }))
}

# zeta = 2.5, so r^(3/2): 1^1.5 + 144^1.5 = 1 + 1728 = 1729 and
# 81^1.5 + 100^1.5 = 729 + 1000 = 1729 (the taxicab number).
ctx <- make_context(200, 2.5, 1)
report("zeta 2.5: {144, 1} vs {100, 81}, whole numbers",
       exact_cmp(c(144L, 1L), c(100L, 81L), ctx), 0L)
report("zeta 2.5: {144, 1} vs {100, 81}, bounds and residues only",
       exact_cmp(c(144L, 1L), c(100L, 81L), ctx, t_budget = 0, use_table = FALSE), 0L)
report("zeta 2.5: {144, 2} vs {100, 81}, bounds and residues only",
       exact_cmp(c(144L, 2L), c(100L, 81L), ctx, t_budget = 0, use_table = FALSE), 1L)
# Mixed kernels: 2 = 2 * 1^2 and 8 = 2 * 2^2 share the kernel 2;
# 2^1.5 + 8^1.5 = 2 sqrt(2) + 16 sqrt(2) = 18 sqrt(2) and 18^1.5 = 54 sqrt(2).
report("zeta 2.5: {144, 8, 2, 1} vs {100, 81, 18}, whole numbers",
       exact_cmp(c(144L, 8L, 2L, 1L), c(100L, 81L, 18L), ctx), -1L)
report("zeta 2.5: {144, 8, 2, 1} vs {100, 81, 18}, bounds and residues only",
       exact_cmp(c(144L, 8L, 2L, 1L), c(100L, 81L, 18L), ctx, t_budget = 0, use_table = FALSE), -1L)

# zeta = 5, so r^4: Euler's 59^4 + 158^4 = 133^4 + 134^4.
ctx <- make_context(200, 5, 0)
report("zeta 5: {158, 59} vs {134, 133}, whole numbers",
       exact_cmp(c(158L, 59L), c(134L, 133L), ctx), 0L)
report("zeta 5: {158, 59} vs {134, 133}, bounds and residues only",
       exact_cmp(c(158L, 59L), c(134L, 133L), ctx, t_budget = 0, use_table = FALSE), 0L)
# The same tie times 600 (94800^4 + 35400^4 = 80400^4 + 79800^4), decided
# by two units far below: the difference 2^4 - 1^4 = 15 is about 2 * 10^-19
# of the largest term, below what the keys in doubles can see.
ctx <- make_context(100000, 5, 0)
report("zeta 5: {94800, 35400, 2} vs {80400, 79800, 1}, whole numbers",
       exact_cmp(c(94800L, 35400L, 2L), c(80400L, 79800L, 1L), ctx), 1L)
report("zeta 5: {94800, 35400, 2} vs {80400, 79800, 1}, bounds and residues only",
       exact_cmp(c(94800L, 35400L, 2L), c(80400L, 79800L, 1L), ctx, t_budget = 0, use_table = FALSE), 1L)
report("zeta 5: {94800, 35400} vs {80400, 79800}, bounds and residues only",
       exact_cmp(c(94800L, 35400L), c(80400L, 79800L), ctx, t_budget = 0, use_table = FALSE), 0L)
st <- as.list(ctx$stats)
cat(sprintf("    routes taken at zeta 5, n = 100000: whole numbers %d, bounds %d, ties found %d\n",
            as.integer(st$kernel_path), as.integer(st$numeric_path), as.integer(st$ties_on_paper)))

# zeta = 1.5, so sqrt(r): sqrt(1) + sqrt(36) = sqrt(4) + sqrt(25).
ctx <- make_context(100000, 1.5, 2)
report("n = 100000, zeta 1.5: {99999, 36, 1} vs {99999, 25, 4}",
       exact_cmp(c(99999L, 36L, 1L), c(99999L, 25L, 4L), ctx), 0L)

# Complements: with m > n/2 the store keeps control units. Every one of the
# 4950 assignments of 98 treated among 100 units, ordered through the
# control units, against the order of the 4950 two-unit control sets
# reversed, at zeta = 50 (a/q = 49) and zeta = 1.5.
for (zeta in c(50, 1.5)) {
  ctx <- make_context(100, zeta, 2)
  pairs <- combn(100, 2)
  ctl <- rbind(pairs[2, ], pairs[1, ])
  storage.mode(ctl) <- "integer"
  st_ctl <- matrix_store(100, ctl, list(ctx))
  ord_ctl <- order_exact(st_ctl, ctx)
  st_flip <- st_ctl
  st_flip$flip <- TRUE
  st_flip$m_treated <- 98L
  ord_flip <- order_exact(st_flip, ctx)
  same <- identical(ord_flip$grp, max(ord_ctl$grp) + 1L - ord_ctl$grp)
  prep <- prepare_queries(st_flip, ord_flip)
  treated <- function(d) { setdiff(seq_len(100), ctl[, d]) }
  qc <- vapply(seq_len(ncol(ctl)), function(d) { count_at_least(treated(d), prep, ctx) }, numeric(1))
  report(sprintf("zeta %s: m = 98 of 100, counts through control units", zeta),
         as.integer(identical(as.integer(qc), as.integer(counts_at_least(ord_flip$grp))) && same), 1L)
}
