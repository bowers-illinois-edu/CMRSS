# Run test-cmrss-default-degrees.R and test-cmrss.R and print, for each
# test that fails, the first line of its first failure.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
for (f in c("test-cmrss-default-degrees.R", "test-cmrss.R")) {
  res <- testthat::test_file(file.path("/Users/jwbowers/repos/CMRSS_jake/tests/testthat", f),
                             reporter = "silent", package = "CMRSS", load_package = "none")
  df <- as.data.frame(res)
  bad <- df$failed > 0 | df$error
  cat(sprintf("%s: %d tests, %d fail, %d skipped\n", f, nrow(df), sum(bad), sum(df$skipped)))
  for (i in which(bad)) {
    first <- Filter(function(r) { inherits(r, c("expectation_failure", "expectation_error")) }, res[[i]]$results)[[1]]
    cat(sprintf("  %s\n    %s\n", df$test[i], strsplit(conditionMessage(first), "\n")[[1]][1]))
  }
}
