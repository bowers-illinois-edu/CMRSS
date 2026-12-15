# Compare the teacher results: saved in the paper's repository, rerun with
# the paper's packages (A), and rerun with the new packages (B).
args <- commandArgs(TRUE)
saved <- readRDS(args[1]); A <- readRDS(args[2]); B <- readRDS(args[3])
rows <- c("RIQITE s = 2", "RIQITE s = 6", "RIQITE s = 10", "RIQITE s = 30", "CMRSS combined")
rows3 <- c("Chen and Li s = 2", "Chen and Li s = 6", "Chen and Li s = 10", "Chen and Li s = 30", "CMRSS combined")
compare <- function(x, y, what) {
  for (part in c("result1", "result2", "result3")) {
    labels <- if (part == "result3") { rows3 } else { rows }
    group <- c(result1 = "treated", result2 = "control", result3 = "all")[[part]]
    for (i in 1:5) {
      a <- x[[part]][i, ]; b <- y[[part]][i, ]
      differ <- sum(a != b)
      gap <- if (differ > 0) { max(abs(a - b)[is.finite(a) & is.finite(b)], 0) } else { 0 }
      cat(sprintf("%-22s %-8s %-18s limits %3d  differ %3d  largest difference %.3f\n", what, group, labels[i], length(a), differ, gap))
    }
  }
}
compare(saved, A, "saved vs paper pkgs")
compare(A, B, "paper pkgs vs new")
