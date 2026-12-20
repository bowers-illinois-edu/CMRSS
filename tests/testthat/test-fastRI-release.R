# CMRSS needs fastRI for assignment draws. A GitHub installation should
# request the tested tag even if the developer already has it installed.
test_that("CMRSS requests the released fastRI sampler from GitHub", {
  path <- file.path(getNamespaceInfo(asNamespace("CMRSS"), "path"), "DESCRIPTION")
  fields <- read.dcf(path, fields = c("Imports", "Remotes"))
  imports <- trimws(strsplit(fields[1, "Imports"], ",", fixed = TRUE)[[1]])
  remotes <- trimws(strsplit(fields[1, "Remotes"], ",", fixed = TRUE)[[1]])

  # An existing installation of 0.1.0 can still reproduce earlier draws.
  expect_true("fastRI (>= 0.1.0)" %in% imports)
  expect_identical(grep("/fastRI(@|$)", remotes, value = TRUE),
                   "bowers-illinois-edu/fastRI@v0.1.2")
})
