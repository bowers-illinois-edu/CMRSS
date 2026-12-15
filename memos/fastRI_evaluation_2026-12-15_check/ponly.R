a<-commandArgs(TRUE);S <- Sys.getenv("CMRSS_EVAL_DIR")
suppressMessages(library(CMRSS, lib.loc = file.path(S, paste0("lib_", a[1]))))
n <- 500L; set.seed(314); z <- as.numeric(seq_len(n) %in% sample.int(n, n/2)); y <- rnorm(n)+z
ml <- lapply(c(2,6,10,30),function(s) list(name="Stephenson",s=s,scale=FALSE))
t <- sapply(1:5,function(i){set.seed(i);system.time(p<<-comb_p_val_cre(z,y,475,0.6,ml,nperm=1e4))[[3]]}); cat(a[1],"one test, median s",median(t),"p",p,"\n")
