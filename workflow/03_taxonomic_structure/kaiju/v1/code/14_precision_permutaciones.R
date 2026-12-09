#!/usr/bin/env Rscript
# Post-analysis numerical precision check because primary P=0.054 is close to0.05.
# Fixed single extension to9999 requested permutations, no threshold search.
# Does not replace the primary999-requested Figure1 reproduction.
suppressPackageStartupMessages({library(vegan);library(permute)})
args<-commandArgs(TRUE);stopifnot(length(args)==3)
m<-read.csv(file.path(args[2],'metadata_analysis.csv'),stringsAsFactors=FALSE)
m$locality<-factor(m$locality);m$profile_id<-factor(m$profile_id)
m$restoration4<-factor(m$restoration4,levels=c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'))
m$depth_cm<-factor(m$depth_cm,levels=c(5,20,40))
tab<-read.delim(args[1],check.names=FALSE);x<-t(as.matrix(tab[,-1]));x<-x[m$sample_id,]
z<-log(x+1);z<-sweep(z,1,rowMeans(z),'-');d<-dist(z)
ctl<-how(nperm=9999,blocks=m$locality,plots=Plots(strata=m$profile_id,type='free'),within=Within(type='none'))
set.seed(123);p<-as.matrix(unique(as.data.frame(shuffleSet(nrow(m),nset=9999,control=ctl))))
for(i in seq_len(nrow(p))){stopifnot(all(m$locality[p[i,]]==m$locality),all(m$depth_cm[p[i,]]==m$depth_cm))
 for(g in split(seq_len(nrow(m)),m$profile_id))stopifnot(length(unique(m$profile_id[p[i,g]]))==1L)}
a<-adonis2(d~locality+depth_cm+restoration4,data=m,permutations=p,by='margin')
result<-data.frame(role='post_analysis_Monte_Carlo_precision_check',seed=123,n_requested=9999,n_unique=nrow(p),
 R2=a$R2[3],F=a$F[3],p_value=a[3,'Pr(>F)'])
write.csv(result,file.path(args[3],'permutation_precision.csv'),row.names=FALSE)
write.csv(p,file.path(args[3],'permutations_precision_51.csv'),row.names=FALSE)
print(result)
