#!/usr/bin/env Rscript
# Additional exploratory conditional tests for the existing Figure 1D fractions.
# Usage: Rscript 18_test_unique_fractions.R MATRIX.tsv TABLES14 OUTDIR
options(stringsAsFactors=FALSE, digits=16, warn=1)
suppressPackageStartupMessages({library(vegan);library(permute)})
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
out<-args[3];if(file.exists(out))stop('Refusing to overwrite ',out)
dir.create(out,recursive=TRUE);writeLines('RUNNING',file.path(out,'STATUS.txt'))
write_table<-function(x,n)write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE)
m<-read.csv(file.path(args[2],'metadata_analysis.csv'),colClasses=c(profile_id='character',lat_block='character'))
tab<-read.delim(args[1],check.names=FALSE,colClasses=c(taxon_id='character'))
stopifnot(nrow(tab)==22220,nrow(m)==51,!anyDuplicated(m$sample_id),!anyDuplicated(tab$taxon_id))
x<-t(as.matrix(tab[,-1]));x<-x[m$sample_id,,drop=FALSE]
stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)),all(rowSums(x)>0))
z<-log(x+1);z<-sweep(z,1,rowMeans(z),'-')
original<-read.csv(file.path(args[2],'kaiju_full_varpart.csv'))
NPERM<-9999L
make_perm<-function(blocks,seed){
  set.seed(seed);n<-length(blocks);p<-matrix(integer(),ncol=n)
  ctl<-how(nperm=NPERM,blocks=blocks,within=Within(type='free'))
  while(nrow(p)<NPERM){
    new<-shuffleSet(n,nset=NPERM-nrow(p),control=ctl)
    p<-as.matrix(unique(as.data.frame(rbind(p,new))))
    p<-p[apply(p,1,function(i)!all(i==seq_len(n))),,drop=FALSE]
  }
  p<-p[seq_len(NPERM),,drop=FALSE]
  stopifnot(!anyDuplicated(as.data.frame(p)),all(apply(p,1,function(i)all(sort(i)==seq_len(n)))))
  for(i in seq_len(nrow(p)))stopifnot(all(blocks[p[i,]]==blocks))
  p
}
results<-list();diagnostics<-list()
for(depth in c(5L,20L,40L)){
  md<-m[m$depth_cm==depth,];md<-md[order(md$profile_id),]
  md$locality<-factor(md$locality,levels=c('Carmen','Cozumel','Tuxpan'))
  md$restoration4<-factor(md$restoration4,levels=c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved'))
  stopifnot(nrow(md)==17L,!anyDuplicated(md$profile_id),!anyNA(md[,c('locality','restoration4','ECI_PC1')]))
  y<-z[match(md$sample_id,m$sample_id),,drop=FALSE]
  yc<-scale(y,center=TRUE,scale=FALSE);g<-tcrossprod(yc)
  ee<-eigen(g,symmetric=TRUE);keep<-ee$values>max(ee$values)*1e-12
  compact<-sweep(ee$vectors[,keep,drop=FALSE],2,sqrt(ee$values[keep]),'*')
  stopifnot(isTRUE(all.equal(tcrossprod(compact),g,tolerance=1e-10,check.attributes=FALSE)))
  write_table(md,paste0('18_metadata_',depth))
  permutations<-list(locality=make_perm(md$locality,18000L+depth),
                     restoration4=make_perm(md$restoration4,18100L+depth))
  for(block in names(permutations))write_table(permutations[[block]],paste0('18_permutations_',depth,'_within_',block))
  full_design<-model.matrix(~restoration4+ECI_PC1+locality,md)
  stopifnot(qr(full_design)$rank==ncol(full_design),ncol(full_design)==8L)
  diagnostics[[as.character(depth)]]<-data.frame(depth_cm=depth,n_profiles=17,
    design_rank=qr(full_design)$rank,residual_df=17-qr(full_design)$rank,
    max_leverage=max(diag(qr.Q(qr(full_design))%*%t(qr.Q(qr(full_design))))),
    response_axes=ncol(compact),max_gram_error=max(abs(tcrossprod(compact)-g)))
  for(term in c('restoration4','ECI_PC1','locality')){
    nuisance<-setdiff(c('restoration4','ECI_PC1','locality'),term)
    formula<-as.formula(paste('compact ~',term,'+ Condition(',paste(nuisance,collapse='+'),')'))
    fit<-rda(formula,data=md)
    block<-if(term=='locality')'restoration4' else 'locality'
    a<-anova(fit,permutations=permutations[[block]],model='reduced',parallel=1)
    adjusted<-RsquareAdj(fit)$adj.r.squared
    reference<-original[original$depth_cm==depth&original$component==term,]
    stopifnot(nrow(reference)==1,isTRUE(all.equal(adjusted,reference$unique_adjusted_R2,tolerance=1e-10)))
    # Direct full-response fit verifies the lossless orthogonal representation.
    full_fit<-rda(as.formula(paste('y ~',term,'+ Condition(',paste(nuisance,collapse='+'),')')),data=md)
    obs_full<-(full_fit$CCA$tot.chi/full_fit$CCA$qrank)/(full_fit$CA$tot.chi/9)
    stopifnot(isTRUE(all.equal(as.numeric(a$F[1]),obs_full,tolerance=1e-10)))
    null<-as.numeric(attr(a,'F.perm'))
    stopifnot(length(null)==NPERM)
    p_manual<-(1+sum(null>=a$F[1]-sqrt(.Machine$double.eps)))/(NPERM+1)
    stopifnot(abs(p_manual-a[1,'Pr(>F)'])<1e-12)
    key<-paste(depth,term,sep='_')
    results[[key]]<-data.frame(depth_cm=depth,component=term,
      unique_adjusted_R2=adjusted,percentage_total_variation=100*adjusted,
      relative_share_percent=reference$relative_share_percent,
      df_num=a$Df[1],df_den=a$Df[2],pseudo_F=a$F[1],p_value=a[1,'Pr(>F)'],
      n_profiles=17,n_permutations=NPERM,permutation_block=block,
      seed=if(block=='locality')18000L+depth else 18100L+depth,
      model=paste(deparse(formula),collapse=''),permutation_model='reduced')
    write_table(data.frame(iteration=seq_along(null),F=null),paste0('18_null_',key))
    saveRDS(fit,file.path(out,paste0('18_model_',key,'.rds')))
    cat(depth,term,'F=',a$F[1],'P=',a[1,'Pr(>F)'],'\n')
  }
}
results<-do.call(rbind,results);results$q_BH_9<-p.adjust(results$p_value,'BH')
results$significance<-ifelse(results$q_BH_9<.001,'***',ifelse(results$q_BH_9<.01,'**',ifelse(results$q_BH_9<.05,'*','ns')))
write_table(results,'18_unique_fraction_tests');write_table(do.call(rbind,diagnostics),'18_design_diagnostics')
capture.output(sessionInfo(),file=file.path(out,'18_sessionInfo.txt'))
writeLines('COMPLETED',file.path(out,'STATUS.txt'));print(results)
