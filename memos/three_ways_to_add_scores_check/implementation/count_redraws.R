# How often the store draws a chunk again, at n = 400, m = 100, degree 2,
# and 2,000 drawn assignments, with the budget lowered so that only the top
# 64 ranks of each draw are kept. Degree 2 ties many statistics, so tied
# pieces need whole sets.
suppressMessages(devtools::load_all("/Users/jwbowers/repos/CMRSS_jake", quiet = TRUE))
ns <- asNamespace("CMRSS")
unlockBinding("exact_store_budget", ns)
assign("exact_store_budget", 2e4, envir = ns)
lockBinding("exact_store_budget", ns)
redraws <- 0
trace("sample.int", tracer = quote(redraws <<- redraws + 1), print = FALSE, where = baseenv())
polynomial <- function(degree) { list(name = "Polynomial", r = degree, std = TRUE, scale = FALSE) }
n <- 400
m <- 100
set.seed(1100)
Z <- as.numeric(seq_len(n) %in% sample(n, m))
Y <- rnorm(n)
set.seed(77)
redraws <- 0
p <- comb_p_val_cre(Z, Y, k = n, c = 0, methods.list = list(polynomial(2), polynomial(1.01)), nperm = 2000)
cat("calls of sample.int():", redraws, "; the first drawing makes 2000, so",
    redraws - 2000, "come from drawing chunks again\n")
