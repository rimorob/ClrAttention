ds <- commandArgs(TRUE)[1]; setwd("/home/boris/Projects/ClrAttention"); source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
X <- wl_load(ds, TRUE)$X; G<-nrow(X)
tp <- function(Y){f<-gl_fit(Y,6L);S<-gl_unclipped_clr(f$mi);f$release();t(apply(S,1,function(s) sort(s,decreasing=TRUE)[1:400]))}
q<-function(v) paste(signif(quantile(v,c(.1,.5,.9)),3),collapse="/")
exc<-function(T,k) rowMeans(T[,1:k])-T[,k+1]; set.seed(1)
O<-tp(X); gc(); P<-tp(t(apply(X,1,sample)))
for(k in c(10,20,50,100,floor(sqrt(G)))) cat(ds,"k",k,"observed",q(exc(O,k)),"permuted",q(exc(P,k)),"\n"); cat("peak GB",gl_vmhwm_gb(),"\n")
