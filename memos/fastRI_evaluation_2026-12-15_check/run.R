
a <- commandArgs(TRUE); v <- a[1]; sc <- a[2]; seed <- as.integer(a[3]); B <- as.integer(a[4])
S <- Sys.getenv("CMRSS_EVAL_DIR")
if (v == "cpp") { for (f in c("joint-observed","whole-tail")) assign(f, dyn.load(file.path(S, "bench", paste0(f, ".so"))))
 options(cm.jo = getNativeSymbolInfo("joint_observed", `joint-observed`), cm.wt = getNativeSymbolInfo("whole_tail_count", `whole-tail`)) }
options(keep.source = FALSE)
suppressMessages(library(CMRSS, lib.loc = file.path(S, paste0("lib_", v))))
n <- 500L; set.seed(314); z <- as.numeric(seq_len(n) %in% sample.int(n, n/2)); d <- data.frame(z = z, y = rnorm(n) + z)
set.seed(seed)
q <- if (length(a) > 4) as.numeric(a[5]) else .95
f <- function() if (sc == "stephenson") cmrss(y ~ z, d, quantile = q, c = 0, set = "all", scores = sc, s = c(2,6,10,30), nperm = B, tol = .01) else cmrss(y ~ z, d, quantile = q, c = 0, set = "all", nperm = B, tol = .01)
e <- system.time(fit <- f())[["elapsed"]]
out <- list(fit$test, fit$bounds, .Random.seed)
saveRDS(out, file.path(S, "bench", paste(v, sc, seed, q, "rds", sep = ".")))
cat(v, sc, seed, B, round(e, 3), "p", fit$test$p.value, "k37", fit$bounds$lower[37], "k475", fit$bounds$lower[475], digest <- unname(tools::md5sum(file.path(S, "bench", paste(v, sc, seed, q, "rds", sep = ".")))), "\n")
