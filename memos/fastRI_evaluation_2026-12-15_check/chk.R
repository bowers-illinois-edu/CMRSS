S <- Sys.getenv("CMRSS_EVAL_DIR")
library(CMRSS, lib.loc=file.path(S,"lib_r5b")); ns <- asNamespace("CMRSS")
cmp <- function(n,m,s,nperm,obs){ x <- ns$null_stats_cre(n,m,list(list(name="Stephenson",s=s,scale=FALSE)),nperm)[[1]]
 bad <- 0; ties <- 0
 for(i in seq_len(ncol(obs))){ r<-obs[,i]; t<-numeric(n); t[r]<-1
  w<-RIQITE::whole_sums(matrix(t,ncol=1),x$scores)
  a<-ns$whole_share_at_least(x,w); b<-ns$fast_whole_share(x,r); bad<-bad+(a!=b); ties <- ties + any(RIQITE::whole_compare(x$sorted,w)==0)}
 cat("n",n,"m",m,"s",s,"observed sets",ncol(obs),"with ties",ties,"disagreements",bad,"digits",ncol(x$sorted),"\n")}
for(s in c(2,5,10)) cmp(12,6,s,Inf,combn(12,6))
set.seed(1); for(s in c(2,10,30)) cmp(60,30,s,2000,replicate(500,sample.int(60,30)))
# sums that differ only in their lowest digits: ranks 1:29 swapped under s=30
cmp(60,2,10,Inf,combn(60,2))
for(s in c(30,250)) cmp(500,250,s,500,replicate(200,sample.int(500,250)))
for(s in c(1000)) try(cmp(2400,1200,s,50,replicate(20,sample.int(2400,1200))))
x <- ns$null_stats_cre(2400,1200,list(list(name="Stephenson",s=1000,scale=FALSE)),50)[[1]]
cat("2400 units: all stored numbers finite", all(is.finite(x$approx)), "distinct", length(unique(x$approx)), "\n")
