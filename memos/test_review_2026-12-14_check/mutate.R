# Usage: Rscript mutate.R <mutant> [files...]
args <- commandArgs(trailingOnly = TRUE)
mutant <- args[1]
files <- if (length(args) > 1) { args[-1] } else { "test-whole-number-polynomial-cre.R" }
Sys.setenv(NOT_CRAN = "true")
suppressMessages(devtools::load_all(".", quiet = TRUE))
ns <- asNamespace("CMRSS")
put <- function(name, value) {
  if (bindingIsLocked(name, ns)) { unlockBinding(name, ns) }
  if (is.function(value)) { environment(value) <- ns }
  assign(name, value, envir = ns)
}
edit_body <- function(name, pattern, replacement, fixed = TRUE) {
  f <- get(name, envir = ns)
  txt <- deparse(f, width.cutoff = 500L)
  hit <- grep(pattern, txt, fixed = fixed)
  stopifnot(length(hit) >= 1)
  txt <- sub(pattern, replacement, txt, fixed = fixed)
  put(name, eval(parse(text = txt)))
}
counts <- new.env()
bump <- function(key) { counts[[key]] <- (if (is.null(counts[[key]])) { 0 } else { counts[[key]] }) + 1 }
assign("bump", bump, envir = globalenv())

if (mutant == "double" || mutant == "double_tol0") {
  orig <- get("cre_score_route", ns)
  put("cre_score_route", function(n, method.list, equal_counts) {
    r <- orig(n, method.list, equal_counts)
    if (r == "exact") { return("double") }
    r
  })
  if (mutant == "double_tol0") { put("tie_tolerance", function(x) { 0 }) }
}
if (mutant == "safety0") { put("exact_safety", 0) }
if (mutant == "safety_small") { put("exact_safety", 1e-3) }
if (mutant == "tailflip") {
  put("exact_tail_shares", function(x) {
    grp <- exact_null_order(x); D <- x$D; up_to <- cumsum(tabulate(grp))
    below <- c(0L, up_to)[grp]
    (D - below) / D
  })
}
if (mutant == "strictflip") { edit_body("exact_share_at_least", "strict = TRUE", "strict = FALSE") }
if (mutant == "strictnonflip") { edit_body("exact_share_at_least", "strict = FALSE", "strict = TRUE") }
if (mutant == "setsflip") {
  edit_body("exact_sets_from_indices", "[rev(seq_len(store$mm)), , drop = FALSE]", "[seq_len(store$mm), , drop = FALSE]")
}
if (mutant == "tieTRUE") { put("exact_tie_on_paper", function(A, B, ctx) { TRUE }) }
if (mutant == "bisect") { edit_body("exact_count_kept", "sum(grp[W] >= g[lo_i])", "sum(grp[W] > g[lo_i])") }
if (mutant == "merge") {
  edit_body("exact_sign_disjoint", "if (ctx$q == 1 && ctx$a * log2(max(A, B)) <= 4096) {", "if (TRUE) { return(0L) }; if (FALSE) {")
}
if (mutant == "rule2wide") { edit_body("exact_cheap_rule", "if (ctx$q * d <= ctx$q + ctx$a) {", "if (ctx$q * d <= 2 * (ctx$q + ctx$a)) {") }
if (mutant == "budget") { put("exact_store_budget", 100) }
if (mutant == "count") {
  o_rule <- get("exact_cheap_rule", ns)
  put("exact_cheap_rule", function(A, B, ctx) {
    r <- o_rule(A, B, ctx)
    As <- sort(A, decreasing = TRUE); Bs <- sort(B, decreasing = TRUE)
    r1 <- (length(As) >= length(Bs) && all(As[seq_along(Bs)] > Bs)) || (length(Bs) >= length(As) && all(Bs[seq_along(As)] > As))
    bump(if (is.na(r)) { "cheap_rule_NA" } else if (r1) { "cheap_rule_1" } else { "cheap_rule_2" })
    r
  })
  o_bits <- get("exact_sign_bits", ns)
  put("exact_sign_bits", function(A, B, ctx, G = 128) { bump("sign_bits_calls"); r <- o_bits(A, B, ctx, G); bump(paste0("sign_bits_result_", r)); r })
  o_enc <- get("exact_enclose", ns)
  put("exact_enclose", function(r, d, a, q, G) { if (G > 128) { bump("enclose_G_doubled") }; o_enc(r, d, a, q, G) })
  o_tie <- get("exact_tie_on_paper", ns)
  put("exact_tie_on_paper", function(A, B, ctx) { r <- o_tie(A, B, ctx); bump(paste0("tie_on_paper_", r)); r })
  o_full <- get("exact_store_full", ns)
  put("exact_store_full", function(store, ids) { if (store$K < store$mm) { bump("store_full_truncated") }; o_full(store, ids) })
  o_cd <- get("exact_compare_draw", ns)
  put("exact_compare_draw", function(x, d, S) { bump(if (x$store$K < x$store$mm) { "compare_draw_slack" } else { "compare_draw_whole" }); o_cd(x, d, S) })
  o_ins <- get("exact_insertion", ns)
  put("exact_insertion", function(ids, X, ctx) { bump("insertion_calls"); o_ins(ids, X, ctx) })
  o_new <- get("exact_store_new", ns)
  put("exact_store_new", function(n, m, D, contexts, chunk_size, Z.perm = NULL) {
    s <- o_new(n, m, D, contexts, chunk_size, Z.perm)
    bump(if (s$flip) { "store_flip" } else { "store_noflip" }); if (s$K < s$mm) { bump("store_truncated") }
    if (length(contexts) > 1) { bump(if (s$flip) { "store_flip_several_degrees" } else { "store_noflip_several_degrees" }) }
    if (is.null(Z.perm)) { bump(if (s$flip) { "store_flip_drawn" } else { "store_noflip_drawn" }) }
    s
  })
  o_ts <- get("exact_tail_shares", ns)
  put("exact_tail_shares", function(x) { bump(if (x$store$flip) { "tail_shares_flip" } else { "tail_shares_noflip" }); o_ts(x) })
  edit_body("exact_sign_disjoint", "difference <- sum(gmp::as.bigz(A)^ctx$a) - sum(gmp::as.bigz(B)^ctx$a)", "bump('q1_gmp_branch'); difference <- sum(gmp::as.bigz(A)^ctx$a) - sum(gmp::as.bigz(B)^ctx$a)")
  edit_body("exact_count_kept", "grp <- exact_null_order(x)", "bump('count_kept_bisection'); grp <- exact_null_order(x)")
  edit_body("exact_count_kept", "s <- vapply(W, function(d) {", "bump('count_kept_one_by_one'); s <- vapply(W, function(d) {")
}
for (f in files) {
  r <- as.data.frame(testthat::test_file(file.path("tests/testthat", f), reporter = "silent", load_package = "none"))
  bad <- r$failed > 0 | r$error
  cat(sprintf("[%s] %s: %d tests, %d fail or error, %d skipped\n", mutant, f, nrow(r), sum(bad), sum(r$skipped)))
  for (t in r$test[bad]) { cat("   FAILS:", substr(t, 1, 110), "\n") }
  for (t in r$test[!bad & !r$skipped]) { cat("   passes:", substr(t, 1, 110), "\n") }
}
if (mutant == "count") { for (k in sort(ls(counts))) { cat(sprintf("   %-32s %d\n", k, counts[[k]])) } }
