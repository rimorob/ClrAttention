# label-free: held-out profile prediction error of each width rule (weights + scale from one half of experiments, error in the other), both directions
ds <- commandArgs(TRUE)[1]; setwd("/home/boris/Projects/ClrAttention")
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
X <- wl_load(ds, TRUE)$X; G <- nrow(X); L <- sqrt(2*log(G-1))
fitS <- function(Y) { f <- gl_fit(Y, 6L); S <- gl_unclipped_clr(f$mi); f$release(); S }
std <- function(Y){Y<-Y-rowMeans(Y);Y<-Y/sqrt(rowSums(Y^2));Y[!is.finite(Y)]<-0;Y}
eff <- function(p) exp(-sum(p*log(pmax(p,1e-300))))
solve_e <- function(S,k) vapply(seq_len(G),function(i){s<-S[i,-i];s<-s-max(s); lo<-log(1e-3);hi<-log(1e2); for(z in 1:30){m<-(lo+hi)/2; p<-exp(s/exp(m)); if(eff(p/sum(p))>k) hi<-m else lo<-m}; exp(lo)},0)
TW<-list(); one <- function(Y, YB, seed) { set.seed(seed); S<-fitS(Y); A<-std(Y);B<-std(YB); sg<-sign(tcrossprod(A)); S0<-S; diag(S0)<-NA
  W <- list(critical=apply(S0,1,sd,na.rm=TRUE)/L); for(k in c(5,10,20,40,80,160,320)) W[[paste0("eff",k)]]<-solve_e(S,k)
  TT<-t(apply(S0,1,function(s) sort(s,decreasing=TRUE)[1:400])); exc<-function(T,k) rowMeans(T[,1:k])-T[,k+1]; sl<-function(T,r){x<-log(r)-mean(log(r)); -as.numeric(T[,r]%*%x)/sum(x^2)}
  Yp<-t(apply(Y,1,sample)); Sp<-fitS(Yp); TP<-t(apply(Sp,1,function(s) sort(s,decreasing=TRUE)[1:400])); rm(Sp)
  W$tail_top20<-exc(TT,20);W$tail_top100<-exc(TT,100);W$tail_51_400<-sl(TT,51:400);W$tail_pooled<-rep(median(exc(TT,20)),G);W$tail_permuted<-rep(median(exc(TP,20)),G)
  TW<<-c(TW,list(list(W=as.data.frame(W[grep("tail|crit",names(W))]),perm20=exc(TP,20),top=TT[,1],e=sapply(W[grep("tail|crit",names(W))],function(w) vapply(seq_len(G),function(i){s<-S[i,-i];p<-exp((s-max(s))/w[i]);eff(p/sum(p))},0)))))
  for(w in 2^seq(-2,1,by=.5)) W[[paste0("w",round(w,2))]]<-rep(w,G)
  diag(S)<--Inf; mx<-apply(S,1,max); rm(S0)
  sapply(W,function(w){P<-exp((S-mx)/w);P<-P/rowSums(P);Q<-P*sg;pa<-Q%*%A;pb<-Q%*%B;bt<-rowSums(pa*A)/pmax(rowSums(pa^2),1e-12);rowSums((B-bt*pb)^2)})}
set.seed(2); a <- sort(sample(ncol(X), ncol(X)%/%2)); b <- setdiff(seq_len(ncol(X)), a)
E1<-one(X[,a],X[,b],1);E2<-one(X[,b],X[,a],1); cat("==",ds,"\n"); print(round(rbind(dir1=colMeans(E1),dir2=colMeans(E2)),4))
fx<-grep("^w",colnames(E1)); c1<-max.col(-E1[,fx]); pb<-which.min(colMeans(E1[,fx])); c2<-max.col(-E2[,fx]); pb2<-which.min(colMeans(E2[,fx]))
cat("per-gene choice of width, tested in other direction:",round(c(mean(E2[cbind(1:G,fx[c1])]),mean(E1[cbind(1:G,fx[c2])])),4)," one pooled width:",round(c(mean(E2[,fx[pb]]),mean(E1[,fx[pb2]])),4),colnames(E1)[fx[c(pb,pb2)]],"\n")
fe<-grep('^eff',colnames(E1)); d1<-max.col(-E1[,fe]); d2<-max.col(-E2[,fe]); k1<-which.min(colMeans(E1[,fe])); k2<-which.min(colMeans(E2[,fe])); cat('per-gene choice of effective number:',round(c(mean(E2[cbind(1:G,fe[d1])]),mean(E1[cbind(1:G,fe[d2])])),4),' one pooled number:',round(c(mean(E2[,fe[k1]]),mean(E1[,fe[k2]])),4),colnames(E1)[fe[c(k1,k2)]],'Spearman',round(cor(d1,d2,method='spearman'),2),'\n')
q<-function(v) paste(signif(quantile(v,c(.1,.5,.9)),3),collapse="/")
for(k in names(TW[[1]]$W)) cat(k,"width",q(TW[[1]]$W[[k]]),"eff",q(TW[[1]]$e[,k]),"below1.5",round(mean(TW[[1]]$e[,k]<1.5),2),"split-half",round(suppressWarnings(cor(TW[[1]]$W[[k]],TW[[2]]$W[[k]],method="spearman")),2),"cor with row max",round(suppressWarnings(cor(TW[[1]]$W[[k]],TW[[1]]$top,method="spearman")),2),"\n"); cat("permuted per-gene tail",q(TW[[1]]$perm20),"\n")
cat("peak GB",gl_vmhwm_gb(),"\n")
