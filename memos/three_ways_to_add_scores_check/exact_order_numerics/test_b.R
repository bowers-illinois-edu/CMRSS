# Tests (b) and (c): the cases where 60 digits of the largest score failed
# (sixty_digits.py): n = 100,000, the three largest zeta, 100,000 drawn
# assignments, m = 1,000 or 100 treated units. Also times every step, and
# runs other m and zeta when asked.
#
# Usage, from this folder:
#   Rscript test_b.R <m> <draws> <outdir> <K> [zeta ...]
# K is the number of largest ranks kept for each draw ("all" keeps every
# rank). The draws are made as CMRSS makes them, one sample.int(n, m) per
# draw in chunks of 1000, after set.seed(20261214), so the same m and number
# of draws give the same draws for every zeta and every K.
#
# With every rank kept, the script writes to <outdir> the sorted ranks of
# the draws (int32, draw after draw), and for each zeta the exact order
# (grp) and the counts of the observed statistics, for check_b.py. With
# fewer ranks kept, it compares grp and the counts with those files when
# they exist.

source("exact_order.R")

args <- commandArgs(trailingOnly = TRUE)
m <- as.integer(args[1])
D <- as.integer(args[2])
outdir <- args[3]
K <- if (args[4] == "all") { Inf } else { as.integer(args[4]) }
zetas <- if (length(args) > 4) { as.numeric(args[-(1:4)]) } else { c(10801.06, 23238.89, 50000) }
n <- 100000L
tag <- sprintf("m%d_D%d", m, D)
full_store <- !is.finite(K) || K >= min(m, n - m)

ctxs <- lapply(zetas, function(z) { make_context(n, z, digits = 2) })
set.seed(20261214)
t0 <- proc.time()[["elapsed"]]
store <- draw_store(n, m, D, ctxs, K = K)
t_draw <- proc.time()[["elapsed"]] - t0
cat(sprintf("n = %d, m = %d, %d draws, %s ranks kept per draw%s: drawing, sorting, and keys at %d zeta %.1f s; store %.0f MB\n",
            n, m, D, if (full_store) { "all" } else { as.character(store$K) },
            if (store$flip) { " (control units kept, m > n/2)" } else { "" },
            length(zetas), t_draw, as.numeric(object.size(store$R)) / 2^20))

# Drawing one chunk again from its saved state.
if (!full_store) {
  t0 <- proc.time()[["elapsed"]]
  again <- full_ranks(store, 6001L)
  cat(sprintf("drawing one chunk of 1000 again: %.2f s; its K largest ranks match the store: %s\n",
              proc.time()[["elapsed"]] - t0,
              identical(again[seq_len(store$K), 1L], store$R[, 6001L])))
  rm(list = ls(store$cache), envir = store$cache)
  assign("chunks", 0, envir = store$redraws)
  assign("held", 0, envir = store$redraws)
}

# Observed statistics, as treated ranks: 1000 new assignments, 500 copies
# of drawn assignments (equal on paper to a draw), and 500 drawn
# assignments with their lowest treated rank moved one rank down when that
# rank is free (unequal, and as close as two sets of m ranks can be).
make_queries <- function() {
  set.seed(7)
  fresh <- matrix(replicate(1000, sort(sample.int(n, m), decreasing = TRUE)), nrow = m)
  treated_of <- function(d) {
    S <- full_ranks(store, d)[, 1L]
    if (store$flip) { S <- which(tabulate(S, nbins = n) == 0L) }
    sort(S, decreasing = TRUE)
  }
  picks <- sample.int(D, 1000)
  # One call, so that each chunk is drawn again at most once.
  invisible(full_ranks(store, picks))
  copies <- matrix(vapply(picks[1:500], treated_of, integer(m)), nrow = m)
  near <- matrix(vapply(picks[501:1000], treated_of, integer(m)), nrow = m)
  for (j in seq_len(ncol(near))) {
    low <- near[m, j]
    if (low > 1L && !((low - 1L) %in% near[, j])) {
      near[m, j] <- low - 1L
    }
  }
  out <- cbind(fresh, matrix(copies, nrow = m), matrix(near, nrow = m))
  storage.mode(out) <- "integer"
  out
}
Q <- make_queries()
if (!full_store) {
  # Drawing the query copies again is not part of the timing below.
  rm(list = ls(store$cache), envir = store$cache)
  assign("chunks", 0, envir = store$redraws)
  assign("held", 0, envir = store$redraws)
}
if (full_store) {
  writeBin(as.vector(store$R), file.path(outdir, sprintf("ranks_%s.bin", tag)), size = 4L)
  writeBin(as.vector(Q), file.path(outdir, sprintf("queries_%s.bin", tag)), size = 4L)
}

for (h in seq_along(zetas)) {
  zeta <- zetas[h]
  ctx <- ctxs[[h]]
  redraws_before <- get0("chunks", envir = store$redraws, inherits = FALSE, ifnotfound = 0)
  ord <- order_exact(store, ctx, h)
  t0 <- proc.time()[["elapsed"]]
  tail_counts <- counts_at_least(ord$grp)
  t_tail <- proc.time()[["elapsed"]] - t0
  redraws_order <- get0("chunks", envir = store$redraws, inherits = FALSE, ifnotfound = 0) - redraws_before
  t0 <- proc.time()[["elapsed"]]
  prep <- prepare_queries(store, ord, h)
  qcounts <- vapply(seq_len(ncol(Q)), function(j) { count_at_least(Q[, j], prep, ctx) }, numeric(1))
  t_query <- proc.time()[["elapsed"]] - t0
  redraws_all <- get0("chunks", envir = store$redraws, inherits = FALSE, ifnotfound = 0) - redraws_before
  g <- function(name) { as.integer(get_stat(ctx, name)) }
  cat(sprintf(paste0("zeta %9.2f (a/q = %d/%d): sort and settle %.1f s, tail counts %.2f s, ",
                     "%d observed statistics %.1f s (%.2f ms each); chunks drawn again: %d for the order, %d in all\n",
                     "    pieces after the first sort: %d holding %d draws (largest %d); settle calls %d, deepest %d, ",
                     "most top ranks shared %d; pieces sent to exact comparison %d (%d draws); exact_cmp calls %d ",
                     "(kernel path %d, numeric path %d); queries needing full sets %d; distinct values %d of %d\n"),
              zeta, ctx$a, ctx$q, ord$seconds, t_tail, ncol(Q), t_query, 1000 * t_query / ncol(Q),
              as.integer(redraws_order), as.integer(redraws_all),
              g("pieces_level0"), g("draws_in_pieces_level0"), g("largest_piece_level0"),
              g("settle_calls"), g("max_depth"), g("max_shared_rows"),
              g("fallback_groups"), g("fallback_members"), g("exact_cmp"),
              g("kernel_path"), g("numeric_path"), g("query_full_sets"), max(ord$grp), D))
  ztag <- sprintf("%s_zeta%s", tag, format(zeta, nsmall = 2))
  grp_file <- file.path(outdir, sprintf("grp_%s.bin", ztag))
  q_file <- file.path(outdir, sprintf("qcounts_%s.bin", ztag))
  if (full_store) {
    writeBin(as.integer(ord$grp), grp_file, size = 4L)
    writeBin(as.integer(qcounts), q_file, size = 4L)
    # The keys and their error bounds, for check_keys.py.
    writeBin(c(store$keys[[h]]$L, store$keys[[h]]$eps),
             file.path(outdir, sprintf("keys_%s.bin", ztag)), size = 8L)
  } else if (file.exists(grp_file)) {
    old_grp <- readBin(grp_file, "integer", n = D, size = 4L)
    old_q <- readBin(q_file, "integer", n = ncol(Q), size = 4L)
    cat(sprintf("    same order as with every rank kept: %s; same counts: %s\n",
                identical(old_grp, as.integer(ord$grp)), identical(old_q, as.integer(qcounts))))
  }
}
gcm <- gc()
cat(sprintf("R peak memory (gc max used): %.0f MB\n", sum(gcm[, ncol(gcm)])))
