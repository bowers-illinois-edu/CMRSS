# The same sampler must generate new draws and reconstruct old batches
# from their saved seeds when exact polynomial comparisons need more ranks.
cre_draws <- function(n, m, nperm, batch_size, storage = "double") {
  fastRI::complete_randomization_batches(
    n, m, nperm, batch_size = batch_size, storage = storage, sampler = "cpp_rule"
  )
}

# Match fastRI's default matrix budget. The caller may request fewer
# columns. Save the actual width in the store so replay starts at the
# right assignment even when the budget shortens a batch.
cre_batch_size <- function(n, chunk_size) {
  max(1L, min(as.integer(chunk_size), floor(1e6 / n)))
}

# For ordinary scores add only treated entries. Multiplying an
# unselected infinite or missing score by zero would contaminate a sum.
cre_draw_sums <- function(score, A, m) {
  selected <- score[(which(A == 1L) - 1L) %% nrow(A) + 1L]
  colSums(matrix(selected, nrow = m, ncol = ncol(A)))
}
