# Tables S38 S39 S47 | Check the conditional model families for Tables S38, S39 and S47.
args<-commandArgs(FALSE);OUT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'..'));BASE<-dirname(dirname(OUT));ROOT<-file.path(BASE,'meta/宏基因组_DOM功能互补分析_2026-10-27')
.libPaths(c(file.path(ROOT,'b2_环境校正关联网络/R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(lmerTest)})
z<-readRDS(file.path(OUT,'reproducibility/field_models.rds'));r<-z$results
# Figure examples fixed by manuscript network question and earlier functional screen.
sel<-r[(Family=='Network_DOM' & Predictor=='Overall_CTAs' & grepl('^RaoQ',Response)) | (Family=='Network_function' & Predictor=='betweenness_centralization' & Response%in%c('M00632','M00035'))]
ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000),check.conv.singular='ignore');rows<-list()
for(i in seq_len(nrow(sel))){
 s<-sel[i];f<-z$models[[paste(s$Family,s$Predictor,s$Response,sep='|')]];d<-model.frame(f);sites<-unique(as.character(d$Station_ID))
 for(site in sites){ff<-suppressWarnings(lmerTest::lmer(formula(f),data=d[as.character(d$Station_ID)!=site,],REML=TRUE,control=ctrl));co<-coef(summary(ff));rows[[length(rows)+1]]<-data.table(Family=s$Family,Predictor=s$Predictor,Response=s$Response,Removed_station=site,Beta=co['x','Estimate'],P_raw=co['x','Pr(>|t|)'],Singular=isSingular(ff))}
}
o<-rbindlist(rows);fwrite(o,file.path(OUT,'data/12_leave_one_station_out.csv'));su<-o[,.(n_models=.N,min_beta=min(Beta),max_beta=max(Beta),n_positive=sum(Beta>0),n_negative=sum(Beta<0)),by=.(Family,Predictor,Response)];fwrite(su,file.path(OUT,'data/13_influence_summary.csv'));print(su)
