#!/usr/bin/env Rscript
# Figure 1 reanalysis. Original methods: repository commit bb1fb1e092219dc1716f02710afce3634adface8.
# Dependencies: vegan, permute, diptest. No automatic installation or historical P-value reuse.
# Usage: Rscript 14_figura1_Kaiju.R MATRIX.tsv METADATA.csv OUTDIR [KRAKEN_INPUT_DIR]
options(stringsAsFactors=FALSE, warn=1, digits=16)
suppressPackageStartupMessages({library(vegan);library(permute);library(diptest)})
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4)
out <- args[3]
if (dir.exists(out)) stop('Output directory already exists: ',out)
dir.create(out,recursive=TRUE)
writeLines('RUNNING',file.path(out,'STATUS.txt'))
write.csv <- function(x,file,...) utils::write.csv(x,file,row.names=FALSE,na='',...)
save_table <- function(x,name) write.csv(x,file.path(out,paste0(name,'.csv')))
STAGES <- c('Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved')
SEED <- 123L; NPERM <- 999L
read_meta <- function(path) {
  m <- read.csv(path,check.names=FALSE,colClasses=c(lat_block='character'))
  stopifnot(!anyDuplicated(m$sample_id),nrow(m)==51L)
  m$locality <- factor(m$locality,levels=c('Carmen','Cozumel','Tuxpan'))
  m$restoration4 <- factor(m$restoration4,levels=STAGES,ordered=FALSE)
  m$depth_cm <- factor(m$depth_cm,levels=c(5,20,40))
  m$profile_id <- paste(m$locality,m$lat_block,sep='::')
  stopifnot(!anyNA(m[,c('sample_id','locality','restoration4','depth_cm','profile_id','ECI_PC1')]))
  m <- m[order(m$locality,m$profile_id,m$depth_cm),];rownames(m)<-m$sample_id
  profiles <- split(m,m$profile_id)
  stopifnot(length(profiles)==17L,all(vapply(profiles,function(z)nrow(z)==3 &&
    identical(as.character(z$depth_cm),c('5','20','40')) && length(unique(z$restoration4))==1L,logical(1))))
  m
}
clr <- function(x,pseudo=1) {z<-log(x+pseudo);sweep(z,1,rowMeans(z),'-')}
permutations <- function(m,profile_level=FALSE,seed=SEED) {
  ctl <- if(profile_level) how(nperm=NPERM,blocks=m$locality,within=Within(type='free')) else
    how(nperm=NPERM,blocks=m$locality,plots=Plots(strata=factor(m$profile_id),type='free'),within=Within(type='none'))
  set.seed(seed);p<-as.matrix(unique(as.data.frame(shuffleSet(nrow(m),nset=NPERM,control=ctl))))
  stopifnot(nrow(p)>0L,all(apply(p,1,function(i)identical(sort(as.integer(i)),seq_len(nrow(m))))))
  for(i in seq_len(nrow(p))) {
    stopifnot(all(m$locality[p[i,]]==m$locality))
    if(!profile_level) {
      stopifnot(all(m$depth_cm[p[i,]]==m$depth_cm))
      for(g in split(seq_len(nrow(m)),m$profile_id)) stopifnot(length(unique(m$profile_id[p[i,g]]))==1L)
    }
  }
  p
}
profile_meta <- function(m) m[!duplicated(m$profile_id),c('profile_id','locality','restoration4')]
screen <- function(x) {
  audit <- data.frame(taxon_id=colnames(x),prevalence=colSums(x>0),total=colSums(x))
  audit$pass_abundance <- audit$prevalence>=5 & audit$total>=20
  z <- clr(x[,audit$pass_abundance,drop=FALSE])
  s <- apply(z,2,sd);keep<-is.finite(s)&s>=0.05
  audit$SD_CLR<-NA_real_;audit$SD_CLR[audit$pass_abundance]<-s
  audit$pass_screen <- audit$pass_abundance & !is.na(audit$SD_CLR) & audit$SD_CLR>=0.05
  z <- z[,keep,drop=FALSE]
  stopifnot(ncol(z)>=10L)
  metrics<-t(vapply(seq_len(ncol(z)),function(j) {
    a<-z[,j];if(length(unique(a))<4L)return(c(BC=NA_real_,dip=NA_real_,p=NA_real_))
    v<-a-mean(a);m2<-mean(v^2);sk<-mean(v^3)/m2^1.5;ku<-mean(v^4)/m2^2
    d<-dip.test(a);c(BC=(sk^2+1)/ku,dip=as.numeric(d$statistic),p=d$p.value)
  },numeric(3)))
  metrics<-data.frame(taxon_id=colnames(z),metrics)
  metrics$q_BH<-p.adjust(metrics$p,'BH');metrics$candidate<-metrics$BC>0.555 & metrics$q_BH<=0.05
  stopifnot(!anyNA(metrics$candidate))
  list(audit=audit,metrics=metrics,ids=metrics$taxon_id[metrics$candidate])
}
alpha <- function(x,m,pp,tag,save=TRUE) {
  prob<-x/rowSums(x); lp<-matrix(0,nrow(x),ncol(x));lp[prob>0]<-log(prob[prob>0])
  h<-data.frame(sample_id=m$sample_id,profile_id=m$profile_id,q0_richness=rowSums(x>0),
    q1_exp_shannon=exp(-rowSums(prob*lp)),q2_inverse_simpson=1/rowSums(prob^2),
    log10_library_size=log10(rowSums(x)))
  keys<-profile_meta(m)
  hp<-aggregate(h[,3:6],list(profile_id=h$profile_id),mean)
  hp<-merge(keys,hp,by='profile_id',sort=FALSE);hp<-hp[match(keys$profile_id,hp$profile_id),]
  stopifnot(identical(hp$profile_id,keys$profile_id))
  tests<-list();emm<-list();diagnostics<-list();perms<-list()
  for(adjust in c(FALSE,TRUE))for(metric in names(h)[3:5]) {
    redrhs<-if(adjust)'locality + log10_library_size' else 'locality'
    fullrhs<-paste(redrhs,'+ restoration4')
    xr<-model.matrix(as.formula(paste('~',redrhs)),hp);xf<-model.matrix(as.formula(paste('~',fullrhs)),hp)
    qr0<-qr(xr);qr1<-qr(xf);stopifnot(qr1$rank==ncol(xf))
    y<-hp[[metric]];fitted0<-qr.fitted(qr0,y);res0<-qr.resid(qr0,y)
    df1<-qr1$rank-qr0$rank;df2<-length(y)-qr1$rank
    stat<-function(z)((sum(qr.resid(qr0,z)^2)-sum(qr.resid(qr1,z)^2))/df1)/(sum(qr.resid(qr1,z)^2)/df2)
    f<-stat(y);fs<-apply(pp,1,function(i)stat(fitted0+res0[i]))
    role<-if(adjust)'library_size_sensitivity' else 'primary'
    key<-paste(metric,role,sep='_')
    tests[[key]]<-data.frame(response=metric,role=role,F=f,df_num=df1,df_den=df2,
      p_value=(1+sum(fs>=f))/(1+length(fs)),n_permutations=nrow(pp),seed=SEED+20L,
      reduced_model=redrhs,full_model=fullrhs)
    perms[[key]]<-data.frame(response=metric,role=role,iteration=seq_along(fs),F=fs)
    if(!adjust) {
      fit<-lm(reformulate(c('locality','restoration4'),metric),hp)
      grid<-expand.grid(locality=levels(hp$locality),restoration4=STAGES)
      grid$locality<-factor(grid$locality,levels=levels(hp$locality));grid$restoration4<-factor(grid$restoration4,levels=STAGES)
      des<-model.matrix(delete.response(terms(fit)),grid,contrasts.arg=fit$contrasts)
      emm[[metric]]<-do.call(rbind,lapply(STAGES,function(stage){
        a<-colMeans(des[grid$restoration4==stage,,drop=FALSE]);estimate<-as.numeric(a%*%coef(fit))
        se<-sqrt(as.numeric(t(a)%*%vcov(fit)%*%a));ci<-qt(.975,df.residual(fit))*se
        data.frame(response=metric,restoration4=stage,estimate=estimate,standard_error=se,conf_low=estimate-ci,conf_high=estimate+ci)
      }))
      diagnostics[[metric]]<-data.frame(response=metric,profile_id=hp$profile_id,fitted=fitted(fit),residual=residuals(fit),
        standardized_residual=rstandard(fit),leverage=hatvalues(fit),cooks_distance=cooks.distance(fit))
    }
  }
  tests<-do.call(rbind,tests);tests$q_BH<-ave(tests$p_value,tests$role,FUN=function(a)p.adjust(a,'BH'))
  ans<-list(samples=h,profiles=hp,tests=tests,emm=do.call(rbind,emm))
  if(save){save_table(h,paste0(tag,'_hill_samples'));save_table(hp,paste0(tag,'_hill_profiles'))
    save_table(tests,paste0(tag,'_hill_tests'));save_table(ans$emm,paste0(tag,'_hill_emm'))
    save_table(do.call(rbind,diagnostics),paste0(tag,'_hill_diagnostics'));save_table(do.call(rbind,perms),paste0(tag,'_hill_null_F'))}
  ans
}
composition <- function(x,m,p,tag,pseudo=1,save=TRUE) {
  stopifnot(ncol(x)>1L,all(rowSums(x)>0))
  z<-clr(x,pseudo);d<-dist(z)
  mm<-model.matrix(~locality+depth_cm+restoration4,m);stopifnot(qr(mm)$rank==ncol(mm))
  a<-adonis2(d~locality+depth_cm+restoration4,data=m,permutations=p,by='margin')
  ta<-data.frame(term=rownames(a),as.data.frame(a),check.names=FALSE)
  names(ta)<-c('term','df','sum_squares','R2','F','p_under_scheme')
  ta$p_value<-ifelse(ta$term=='restoration4',ta$p_under_scheme,NA_real_)
  # Nuisance-term permutations cannot test locality or depth under this design.
  ta$p_under_scheme<-NULL;ta$n_permutations<-nrow(p);ta$n_taxa<-ncol(x);ta$pseudocount<-pseudo
  bd<-betadisper(d,m$restoration4,type='median',bias.adjust=TRUE,add='lingoes')
  b<-as.data.frame(permutest(bd,permutations=p)$tab)
  tb<-data.frame(F=b$F[1],p_value=b[1,'Pr(>F)'],df_num=b$Df[1],df_den=b$Df[2],n_permutations=nrow(p))
  ord<-wcmdscale(d,k=2,eig=TRUE,add='lingoes')
  pts<-data.frame(m,PCoA1=ord$points[,1],PCoA2=ord$points[,2],PCoA1_variance=ord$eig[1]/sum(ord$eig[ord$eig>0]),
    PCoA2_variance=ord$eig[2]/sum(ord$eig[ord$eig>0]))
  if(save){save_table(ta,paste0(tag,'_composition'));save_table(tb,paste0(tag,'_dispersion'))
    save_table(pts,paste0(tag,'_pcoa'));save_table(data.frame(sample_id=m$sample_id,distance_to_median=bd$distances),paste0(tag,'_dispersion_distances'))
    save_table(data.frame(axis=seq_along(ord$eig),eigenvalue=ord$eig),paste0(tag,'_pcoa_eigenvalues'))
    saveRDS(list(adonis=a,dispersion=bd,ordination=ord),file.path(out,paste0(tag,'_models.rds')))}
  list(tests=ta,dispersion=tb,scores=pts)
}
partition <- function(x,m,tag,save=TRUE) {
  z<-clr(x);result<-list();allfrac<-list()
  for(depth in c('5','20','40')) {
    md<-droplevels(m[m$depth_cm==depth,]);y<-z[m$depth_cm==depth,,drop=FALSE]
    vp<-varpart(y,~restoration4,~ECI_PC1,~locality,data=md)
    tab<-as.data.frame(vp$part$indfract)
    result[[depth]]<-data.frame(depth_cm=as.numeric(depth),component=c('restoration4','ECI_PC1','locality'),
      unique_adjusted_R2=tab$Adj.R.square[1:3])
    allfrac[[depth]]<-data.frame(depth_cm=as.numeric(depth),fraction=rownames(tab),tab,check.names=FALSE)
    if(save)saveRDS(vp,file.path(out,paste0(tag,'_varpart_',depth,'.rds')))
  }
  a<-do.call(rbind,result);a$percentage_total_variation<-100*a$unique_adjusted_R2
  a$display_nonnegative<-pmax(a$unique_adjusted_R2,0)
  a$relative_share_percent<-ave(a$display_nonnegative,a$depth_cm,FUN=function(v){stopifnot(sum(v)>0);100*v/sum(v)})
  if(save){save_table(a,paste0(tag,'_varpart'));save_table(do.call(rbind,allfrac),paste0(tag,'_varpart_all_fractions'))}
  a
}
m<-read_meta(args[2]);tab<-read.delim(args[1],check.names=FALSE,colClasses=c(taxon_id='character'))
stopifnot(names(tab)[1]=='taxon_id',!anyDuplicated(tab$taxon_id),setequal(names(tab)[-1],m$sample_id))
x<-t(as.matrix(tab[,-1]));colnames(x)<-tab$taxon_id;x<-x[m$sample_id,,drop=FALSE]
stopifnot(nrow(x)==51,ncol(x)==22220,all(is.finite(x)),all(x>=0),all(x==round(x)),all(colSums(x)>0),all(rowSums(x)>0))
p<-permutations(m);pm<-profile_meta(m);pp<-permutations(pm,TRUE,SEED+20L)
save_table(m,'metadata_analysis');save_table(pm,'profile_metadata')
save_table(as.data.frame(p),'permutations_51');save_table(as.data.frame(pp),'permutations_17')
save_table(data.frame(check=c('complete_profiles','unique_samples','nonnegative_integer_counts','whole_profile_permutations','depth_order_preserved','locality_preserved'),passed=TRUE),'design_checks')
cat('Samples:',nrow(x),'Taxids:',ncol(x),'row permutations:',nrow(p),'profile permutations:',nrow(pp),'\n')

# Reproduce Kraken reference before interpreting Kaiju. Extract its numerical S4
# matrix without registering phyloseq classes; no reclassification is performed.
if(length(args)==4) {
  root<-args[4];ps<-readRDS(file.path(root,'001_phyloseq_canon_51.rds'))
  oo<-attr(ps,'otu_table');taxa_rows<-attr(oo,'taxa_are_rows');attributes(oo)<-attributes(oo)[c('dim','dimnames')]
  old<-if(taxa_rows)t(oo) else oo;old<-old[m$sample_id,,drop=FALSE]
  scold<-screen(old);save_table(scold$metrics,'kraken_screen_metrics')
  archived<-read.csv(file.path(root,'201_metricas_bimodalidad_todas_especies.csv'),colClasses=c(Original_Taxon_ID='character'))
  sel<-archived$Original_Taxon_ID[archived$observed_joint_raw]
  stopifnot(setequal(sel,scold$ids),length(sel)==1031L)
  ka<-alpha(old,m,pp,'kraken')
  kc<-composition(old,m,p,'kraken_full');ks<-composition(old[,sel,drop=FALSE],m,p,'kraken_candidate')
  kv<-partition(old,m,'kraken_full')
  cmp<-list()
  check<-function(name,new,expected,tolerance=1e-8) {
    ok<-isTRUE(all.equal(as.numeric(new),as.numeric(expected),tolerance=tolerance,check.attributes=FALSE))
    cmp[[name]]<<-data.frame(check=name,passed=ok,max_abs_difference=max(abs(new-expected)))
  }
  ht<-read.csv(file.path(root,'archived_tables/301_pruebas_Hill_comunidad_completa.csv'))
  ht<-ht[ht$analysis_role=='primary_observed_Hill_profile_mean',];hn<-ka$tests[ka$tests$role=='primary',];ht<-ht[match(hn$response,ht$response),]
  check('Kraken alpha F',hn$F,ht$observed_F);check('Kraken alpha P',hn$p_value,ht$p_value);check('Kraken alpha BH',hn$q_BH,ht$q_value_BH_within_role)
  ct<-read.csv(file.path(root,'archived_tables/301_resultados_restauracion_orden_manuscrito.csv'))
  ct<-ct[ct$metric=='Aitchison_primary'&ct$model_role=='primary_adjusted_locality_depth',]
  for(kind in c('full','candidate')){
    new<-if(kind=='full')kc else ks;prefix<-if(kind=='full')'01_' else '03_'
    oldct<-ct[startsWith(ct$community,prefix),];newct<-new$tests[new$tests$term=='restoration4',]
    check(paste('Kraken',kind,'composition F R2 P'),c(newct$F,newct$R2,newct$p_value),c(oldct$pseudo_F,oldct$R2,oldct$p_value))
    dt<-read.csv(file.path(root,'archived_tables/301_dispersion_restauracion.csv'))
    dt<-dt[startsWith(dt$community,prefix)&dt$metric=='Aitchison_primary',]
    check(paste('Kraken',kind,'dispersion'),c(new$dispersion$F,new$dispersion$p_value),c(dt$pseudo_F,dt$p_value),1e-6)
  }
  checks<-do.call(rbind,cmp);save_table(checks,'kraken_reproduction_checks')
  if(!all(checks$passed))stop('Kraken reference reproduction mismatch: inspect checks before proceeding')
  cat('Kraken benchmark passed, including all permutation P values and 1031 candidates.\n')
}

sc<-screen(x);save_table(sc$audit,'kaiju_screen_filter_audit');save_table(sc$metrics,'kaiju_screen_metrics')
save_table(data.frame(taxon_id=sc$ids),'kaiju_candidate_ids')
candidate_estimable <- length(sc$ids)>1L && all(rowSums(x[,sc$ids,drop=FALSE])>0)
save_table(data.frame(objective=c('complete_community','candidate_subcomposition'),
  status=c('viable',if(candidate_estimable)'viable' else 'no_estimable'),
  reason=c('51 samples, 17 complete profiles, valid additive design',
    if(candidate_estimable)'At least two candidates and positive totals' else paste(length(sc$ids),'taxa selected; no threshold changes'))),'objectives')
cat('New candidate count:',length(sc$ids),'\n')
ha<-alpha(x,m,pp,'kaiju')
full<-composition(x,m,p,'kaiju_full')
candidate<-if(candidate_estimable)composition(x[,sc$ids,drop=FALSE],m,p,'kaiju_candidate') else NULL
vp<-partition(x,m,'kaiju_full')
# Prespecified representation sensitivities; primary counts are unchanged.
sens<-list()
for(s in c('pseudocount_0.5','pseudocount_2','prevalence5_total20')){
  xx<-if(s=='prevalence5_total20')x[,sc$audit$pass_abundance,drop=FALSE] else x
  pc<-switch(s,pseudocount_0.5=.5,pseudocount_2=2,prevalence5_total20=1)
  ans<-composition(xx,m,p,paste0('sensitivity_',s),pseudo=pc,save=FALSE)
  z<-ans$tests[ans$tests$term=='restoration4',];z$sensitivity<-s;sens[[s]]<-z
}
save_table(do.call(rbind,sens),'composition_sensitivity')
# Leave-one-complete-profile-out influence: same unit, fresh valid permutations.
lopo<-list()
for(j in seq_len(nrow(pm))){
  keep<-m$profile_id!=pm$profile_id[j];md<-m[keep,];pi<-permutations(md,seed=SEED+100L+j)
  for(universe in if(candidate_estimable)c('full','candidate') else 'full'){
    xx<-if(universe=='full')x[keep,,drop=FALSE] else x[keep,sc$ids,drop=FALSE]
    d<-dist(clr(xx));a<-adonis2(d~locality+depth_cm+restoration4,data=md,permutations=pi,by='margin')
    lopo[[paste(j,universe)]]<-data.frame(universe=universe,omitted_profile=pm$profile_id[j],omitted_locality=pm$locality[j],
      n_profiles=16,n_samples=nrow(md),R2=a$R2[3],F=a$F[3],p_value=a[3,'Pr(>F)'],n_permutations=nrow(pi),seed=SEED+100L+j)
  }
}
save_table(do.call(rbind,lopo),'leave_one_profile_out')
save_table(data.frame(n_samples=nrow(x),n_profiles=nrow(pm),n_taxa=ncol(x),n_screen_abundance=sum(sc$audit$pass_abundance),
  n_screen_SD=sum(sc$audit$pass_screen),n_candidates=length(sc$ids),read_pairs=sum(x),
  seed_composition=SEED,seed_alpha=SEED+20L,n_permutations_rows=nrow(p),n_permutations_profiles=nrow(pp)), 'run_summary')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines('COMPLETED',file.path(out,'STATUS.txt'))
cat('COMPLETED\n');print(ha$tests);print(full$tests);if(candidate_estimable)print(candidate$tests);print(vp)
