# label-free; synthetic=TRUE so that no truth is opened
ds <- commandArgs(TRUE)[1]; setwd("/home/boris/Projects/ClrAttention"); D0 <- "results/all_partners/critical/review_logs"
source("analysis/pareto/pa_lib.R"); source("analysis/popularity_dial/pd_lib.R")
X <- wl_load(ds, TRUE)$X; G <- nrow(X); L <- sqrt(2*log(G-1))
fitS <- function(Y) { f <- gl_fit(Y, 6L); S <- gl_unclipped_clr(f$mi); f$release(); S }
eff <- function(p) exp(-sum(p*log(pmax(p,1e-300))))
gr <- exp(seq(log(.05), log(4), length.out = 45))
soft <- function(s,w){p<-exp((s-max(s))/w);p/sum(p)}
rule <- function(S, full=FALSE) t(vapply(seq_len(G), function(i){ s<-S[i,-i]; g<-sd(s); wc<-g/L
  h<-vapply(gr,function(w){p<-soft(s,w);m<-sum(p*s);sum(p*(s-m)^2)/w^2},0); wh<-gr[which.max(h)]
  loc <- exp(uniroot(function(l) log(eff(soft(s,exp(l))))-log(10), c(log(1e-3),log(1e3)))$root)
  np <- sum(diff(sign(diff(h)))<0); pc<-soft(s,wc); pf<-soft(s,.28); z<-(s-mean(s))/g
  c(wc=wc,wh=wh,wl=loc,ec=eff(pc),eh=eff(soft(s,wh)),ef=eff(pf),tv=sum(abs(pc-pf))/2,skew=mean(z^3),kurt=mean(z^4),max=max(z),peaks=np)}, numeric(11)))
S <- fitS(X); R <- rule(S); rm(S); gc()
q <- function(v) paste(signif(quantile(v,c(.1,.5,.9)),3),collapse="/")
cat("\n==",ds,"G",G,"N",ncol(X),"expected max z",round(L,2),"\n")
for(k in colnames(R)) cat(k,q(R[,k]),"\n")
cat("cor log eff critical vs eff at fixed 0.28:",round(cor(log(R[,"ec"]),log(R[,"ef"]),method="spearman"),3)," sd(log wc)",round(sd(log(R[,"wc"])),3)," sd(log local w)",round(sd(log(R[,"wl"])),3),"cor(wc,wl)",round(cor(R[,"wc"],R[,"wl"],method="spearman"),3),"\n")
# split halves
set.seed(2); a <- sort(sample(ncol(X), ncol(X)%/%2)); b <- setdiff(seq_len(ncol(X)), a)
S1 <- fitS(X[,a]); S2 <- fitS(X[,b]); R1 <- rule(S1); R2 <- rule(S2)
for(k in c("wc","wh","wl","ec","eh","ef")) cat("split-half Spearman",k,round(cor(R1[,k],R2[,k],method="spearman"),3),"\n")
# held-out choice of width: weights from one half, scored in the other
W <- 2^seq(-4,3,by=.5)
std <- function(Y){Y<-Y-rowMeans(Y);Y<-Y/sqrt(rowSums(Y^2));Y[!is.finite(Y)]<-0;Y}
XA<-std(X[,a]);XB<-std(X[,b])
ho <- function(S,SB,XA,XB){ diag(S)<--Inf; sg<-sign(tcrossprod(XA)); mx<-apply(S,1,max); diag(SB)<-0
 o<-lapply(W,function(w){P<-exp((S-mx)/w);P<-P/rowSums(P); e<-rowSums(P*SB); Q<-P*sg; pa<-Q%*%XA; pb<-Q%*%XB; bt<-rowSums(pa*XA)/pmax(rowSums(pa^2),1e-12); list(e,rowSums((XB-bt*pb)^2))})
 list(sc=sapply(o,`[[`,1),re=sapply(o,`[[`,2))}
H1<-ho(S1,S2,XA,XB);H2<-ho(S2,S1,XB,XA)
c1<-W[max.col(H1$sc)];c2<-W[max.col(H2$sc)];r1<-W[max.col(-H1$re)];r2<-W[max.col(-H2$re)]
tb<-function(v) paste(round(100*c(mean(v<=2^-4),mean(v>=8))),collapse="% low edge, ")
cat("held-out partner score: width",q(c1),tb(c1),"% high edge; two directions Spearman",round(cor(c1,c2,method="spearman"),3)," pooled best",W[which.max(colMeans(H1$sc))],"\n")
cat("held-out profile prediction: width",q(r1),tb(r1),"% high edge; two directions Spearman",round(cor(r1,r2,method="spearman"),3)," pooled best",W[which.min(colMeans(H1$re))],"\n")
cat(" profile error by width",round(colMeans(H1$re),3),"\n")
# does per-gene choice from direction 1 beat the pooled width in direction 2?
ix<-cbind(seq_len(G),match(r1,W)); p<-which.min(colMeans(H1$re)); cat(" direction-2 error: per-gene choice",round(mean(H2$re[ix]),4)," one pooled width",round(mean(H2$re[,p]),4),"\n")
write.csv(R,file.path(D0,paste0("lf_",ds,".csv")),row.names=FALSE); cat("peak GB",gl_vmhwm_gb(),"\n")
