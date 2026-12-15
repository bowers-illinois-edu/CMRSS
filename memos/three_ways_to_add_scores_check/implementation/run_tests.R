# Run every test of the package and write one line per test: file, test,
# number of expectations, failures, errors, skips, seconds.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) { args[1] } else { "test_results.csv" }
res <- devtools::test(reporter = "silent", stop_on_failure = FALSE)
df <- as.data.frame(res)
df <- df[, c("file", "test", "nb", "failed", "skipped", "error", "real")]
write.csv(df, out, row.names = FALSE)
cat("tests:", nrow(df), " failed:", sum(df$failed > 0 | df$error), " skipped:", sum(df$skipped), "\n")
bad <- df[df$failed > 0 | df$error, c("file", "test")]
print(bad, row.names = FALSE)
