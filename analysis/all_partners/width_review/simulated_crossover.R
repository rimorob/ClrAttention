set.seed(1); eff<-function(p) exp(-sum(p*log(pmax(p,1e-300))))
cat("iid normal rows: width as multiple c of sd/sqrt(2 ln n)\n")
for(n in c(1000,4000,10000,1e5,1e6)) { L<-sqrt(2*log(n)); r<-replicate(if(n>2e5) 40 else 300,{z<-rnorm(n); sapply(c(.5,.75,1,1.5,2),function(c){p<-exp((z-max(z))*L/c);p<-p/sum(p);c(eff(p),1/sum(p^2),max(p),1-sum(sort(p,decreasing=TRUE)[1:50]))})})
 m<-apply(r,c(1,2),median); rownames(m)<-c("shannon","ipr","max","outside50"); colnames(m)<-paste0("c",c(.5,.75,1,1.5,2)); cat("n",n,"\n"); print(round(m,3))}
# specific heat peak location for normal rows, and for heavier-tailed rows of equal sd
heat<-function(z,g){v<-sapply(g,function(w){p<-exp((z-max(z))/w);p<-p/sum(p);m<-sum(p*z);sum(p*(z-m)^2)/w^2}); g[which.max(v)]}
for(n in c(4000,10000)){L<-sqrt(2*log(n)); g<-exp(seq(log(.03),log(3),length=80))
 for(nm in c("normal","t5","skewed gamma4")){ R<-replicate(200,{z<-switch(nm,normal=rnorm(n),t5=rt(n,5),`skewed gamma4`=rgamma(n,4)); z<-(z-mean(z))/sd(z); h<-heat(z,g); ef<-function(w){p<-exp((z-max(z))/w);eff(p/sum(p))}; c(h*L,ef(h),ef(1/L))})
 cat(n,nm,"heat-peak width / critical:",round(quantile(R[1,],c(.1,.5,.9)),2)," eff at heat peak:",round(quantile(R[2,],c(.1,.5,.9)),1)," eff at critical:",round(quantile(R[3,],c(.1,.5,.9)),1),"\n")}}
