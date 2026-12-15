library(CMRSS, lib.loc=file.path(Sys.getenv("CMRSS_EVAL_DIR"), "lib_base"))
y <- 1:64; z <- as.numeric(y %in% c(seq(2,59,3),61:64)); d <- data.frame(y,z)
one <- function(scores, s) {
  set.seed(902)
  fit <- cmrss(y~z, d, quantile=1, c=0, set="all", scores=scores, s=s, nperm=1001, tol=.01)
  state <- .Random.seed
  ml <- lapply(s, function(v) if (scores=="stephenson") list(name="Stephenson",s=v,scale=FALSE) else list(name="Polynomial",r=v,std=TRUE,scale=FALSE))
  set.seed(902)
  p <- c(comb_p_val_cre(z,y,64,0,ml,nperm=1001), comb_p_val_cre(1-z,-y,64,0,ml,nperm=1001))
  list(p=fit$test$p.value, lower=fit$bounds$lower, side_p=p, state=state)
}
r <- list(stephenson=one("stephenson",c(2,6,10,30)), polynomial=one("polynomial",c(1.01,2,6.5,30)))
for(x in r){cat(x$p, x$side_p*1001, 2*min(x$side_p), "finite", sum(is.finite(x$lower)),"\n"); print(tail(x$lower,24))}
saveRDS(r,"tests/testthat/fixtures/cre_limits_0.2.25.rds",version=2)
