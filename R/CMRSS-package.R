# R checks the minimum fastRI version when it loads these imports.
#' @keywords internal
#' @importFrom fastRI blocked_randomization_batches complete_randomization_batches
#' @importFrom stats uniroot var
#' @importFrom utils combn
#' @useDynLib CMRSS, .registration = TRUE, .fixes = "C_"
"_PACKAGE"
