suppressMessages(devtools::load_all(".", quiet = TRUE))
for (f in c("test-whole-number-polynomial-cre.R", "test-cmrss-default-degrees.R", "test-cmrss.R")) {
  t0 <- Sys.time()
  r <- as.data.frame(testthat::test_file(file.path("tests/testthat", f), reporter = "silent", load_package = "none"))
  cat(f, ": tests", nrow(r), "failed", sum(r$failed > 0), "errors", sum(r$error), "skipped", sum(r$skipped), "secs", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "\n")
  if (any(r$failed > 0 | r$error)) { print(r$test[r$failed > 0 | r$error]) }
}
