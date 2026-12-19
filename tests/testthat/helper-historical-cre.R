# Historical comparisons require the original sample.int() draws.
# Limit the substitution to one test so all other calls use the new sampler.
local_historical_cre_draws <- function() {
  skip_if_not_installed("testthat", "3.2.0")
  original <- fastRI::complete_randomization_batches
  historical <- function(n, m, nperm, batch_size = max(1, floor(1e6 / n)),
                         storage = "double", sampler = "R") {
    original(n, m, nperm, batch_size, storage, sampler = "R")
  }
  local_mocked_bindings(complete_randomization_batches = historical,
                        .package = "fastRI", .env = parent.frame())
}
