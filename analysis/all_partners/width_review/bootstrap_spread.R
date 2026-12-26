setwd("/home/boris/Projects/ClrAttention"); dss <- c("m3d","ecomac","yeast","kemmeren","k562","hepg2")
B<-lapply(setNames(dss,dss),function(d) readRDS(sprintf("results/all_partners/boot_%s.rds",d))); print(names(B[[1]]))
f<-function(d,ty,x,y,m) Reduce(`+`,lapply(m,function(a) log(B[[d]][[ty]][[a]][x,]/B[[d]][[ty]][[a]][y,])))
for(m in list(c("tf","co"),"tf","co")) for(ty in c("plain","cluster")) for(pr in list(c("local_all","unit_all"),c("unit_all_matched","unit_all"))){ M<-sapply(dss,f,ty=ty,x=pr[1],y=pr[2],m=m)
 cat(paste(m,collapse="x"),ty,pr,"SD per dataset",round(apply(M,2,sd),3),"| mean of six",round(sd(rowMeans(M)),3),"| non-yeast four",round(sd(rowMeans(M[,-(3:4)])),3),"\n")}
