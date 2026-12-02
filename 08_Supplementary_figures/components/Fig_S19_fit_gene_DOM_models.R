# Fig S19 | Functional units and DOM mixed models.
# Extend the fixed b2 analysis with gene--DOM associations.
# User-directed figure criterion: two-sided, unadjusted p < 0.05, all solid links.
# No AIC selection, outcome-driven module changes, or inferred mediation effects.
args<-commandArgs(trailingOnly=FALSE)
HERE<-dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)][1])))
OUT<-dirname(HERE);ROOT<-dirname(OUT);BASE<-dirname(dirname(ROOT))
PREV<-file.path(ROOT,'b2_环境校正关联网络')
.libPaths(c(file.path(PREV,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(lme4);library(lmerTest)
 library(sandwich);library(DHARMa);library(openxlsx)})
set.seed(20261028)
csv<-function(x,n)fwrite(x,file.path(OUT,'分析表格',n),bom=TRUE)
prev_path<-file.path(PREV,'中间数据/b2_adjusted_results.rds')
master_path<-file.path(BASE,'meta/分析数据_2026-10-27/00_联合分析主表_132.csv')
before<-tools::md5sum(prev_path)
q<-readRDS(prev_path);m<-fread(master_path)
covars<-c('season','ln_CDDU','pH','ln_DOC','ln_TN','ln_TP','WT','ln_Conductivity')
dd<-q$data[,c('Sample_ID','Station_ID',covars),drop=FALSE]
m<-m[match(dd$Sample_ID,Sample_ID)]
stopifnot(identical(m$Sample_ID,dd$Sample_ID),identical(rownames(q$responses),dd$Sample_ID),nrow(dd)==132)
dom<-data.table(Response=c('Mol_Richness','Mol_Shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC'),
 Label=c('Molecular richness','Molecular Shannon','RaoQ (H/C)','RaoQ (N/C)','RaoQ (AImod)','RaoQ (NOSC)'),
 Label_CN=c('分子丰富度','分子Shannon指数','RaoQ (H/C)','RaoQ (N/C)','RaoQ (AImod)','RaoQ (NOSC)'),
 Group=c(rep('Molecular diversity',2),rep('Molecular trait diversity',4)),Order=1:6)
dv<-dom$Response;Y<-as.matrix(m[,..dv]);Z<-function(x)as.numeric(scale(x))
Xgene<-apply(sqrt(q$responses/100),2,Z)
rownames(Xgene)<-dd$Sample_ID
stopifnot(!anyNA(Y),!anyNA(Xgene),all(is.finite(Y)),all(is.finite(Xgene)))
csv(dom,'01_DOM_indicator_dictionary.csv')
csv(data.table(Response=dv,Minimum=apply(Y,2,min),Maximum=apply(Y,2,max),
 Mean=colMeans(Y),SD=apply(Y,2,sd),Transformation='Original metric, then z-score'),
 '02_DOM_response_scaling.csv')
csv(q$modules,'03_fixed_carbon_functions.csv')
csv(cbind(data.table(dd),as.data.table(Y),as.data.table(q$responses)),
 '04_complete_input_132.csv')
csv(data.table(Path=c(prev_path,master_path),MD5=unname(tools::md5sum(c(prev_path,master_path)))),
 '05_input_checksums.csv')
writeLines(c('Analysis fixed before new gene--DOM fits:',
 'Six DOM responses: molecular richness, Shannon, RaoQ(H/C), RaoQ(N/C), RaoQ(AImod), RaoQ(NOSC).',
 'All sixteen existing candidate carbon-processing units retained; all 132 samples retained.',
 'DOM responses: original metric standardized; gene predictor: sqrt(relative_percent/100), standardized.',
 'Each LMM: DOM_z ~ gene_z + season + ln_CDDU_z + pH_z + ln_DOC_z + ln_TN_z + ln_TP_z + WT_z + ln_conductivity_z + (1|Station_ID).',
 'Same environmental variables and nominal station definition as b2. One gene predictor per model.',
 '96 two-sided Satterthwaite tests; figure uses raw p < 0.05 as explicitly requested.',
 'No BH filter. Solid green/orange edges encode positive/negative coefficients.',
 'Original b2 240 models are reused unchanged and displayed with the same raw-p criterion.',
 'Cluster-robust and untransformed gene-predictor fits are sensitivity checks, not alternative edge selectors.',
 'Two links sharing a gene node do not establish mediation, temporal direction, metabolic flux, or complementarity.'),
 file.path(OUT,'分析方案_拟合前固定.txt'))
adj<-paste(covars,collapse=' + ')
form<-as.formula(paste('y ~ x +',adj,'+ (1|Station_ID)'))
ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000),check.conv.singular='ignore')
rows<-list();models<-list();curves<-list();obs<-list();warns<-list();k<-0L
for(v in dv){
 dd$y<-Z(m[[v]])
 cat('DOM response:',v,'\n');flush.console()
 for(id in colnames(Xgene)){
  k<-k+1L;dd$x<-Xgene[,id];w<-character()
  fit<-withCallingHandlers(lmerTest::lmer(form,data=dd,REML=TRUE,control=ctrl),
   warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')})
  sm<-coef(summary(fit));b<-sm['x','Estimate'];se<-sm['x','Std. Error'];df<-sm['x','df']
  vc<-as.data.frame(VarCorr(fit));ci<-b+c(-1,1)*qt(.975,df)*se
  fc<-lm(as.formula(paste('y ~ x +',adj)),data=dd)
  cv<-sandwich::vcovCL(fc,cluster=dd$Station_ID,type='HC1');sec<-sqrt(cv['x','x'])
  pc<-2*pt(-abs(coef(fc)['x']/sec),df=nlevels(dd$Station_ID)-1)
  d2<-dd;d2$x<-Z(q$responses[,id])
  fr<-suppressWarnings(lmerTest::lmer(form,data=d2,REML=TRUE,control=ctrl));sr<-coef(summary(fr))
  sim<-suppressWarnings(DHARMa::simulateResiduals(fit,n=250,plot=FALSE,
   seed=20261028+k,simulateREs='unconditional'))
  tu<-DHARMa::testUniformity(sim,plot=FALSE);td<-DHARMa::testDispersion(sim,plot=FALSE)
  rows[[k]]<-data.table(Module=id,Response=v,n=nrow(dd),n_stations=nlevels(dd$Station_ID),
   Beta=b,SE=se,df=df,CI_low=ci[1],CI_high=ci[2],P_raw=sm['x','Pr(>|t|)'],
   Station_ICC=vc$vcov[vc$grp=='Station_ID']/sum(vc$vcov),Singular=isSingular(fit,tol=1e-4),
   Converged=is.null(fit@optinfo$conv$lme4$messages),
   Cluster_beta=coef(fc)['x'],Cluster_p_raw=pc,
   Original_gene_signal_beta=sr['x','Estimate'],Original_gene_signal_p_raw=sr['x','Pr(>|t|)'],
   DHARMa_uniformity_p=tu$p.value,DHARMa_dispersion_p=td$p.value,
   Shapiro_p=shapiro.test(residuals(fit))$p.value)
  key<-paste(id,v,sep='__');models[[key]]<-fit
  if(length(w))warns[[length(warns)+1L]]<-data.table(Module=id,Response=v,Warning=unique(w))
  nd<-dd[rep(1,100),,drop=FALSE]
  for(cc in setdiff(covars,'season'))nd[[cc]]<-0
  nd$season<-factor('Spring',levels=levels(dd$season));nd$x<-seq(min(dd$x),max(dd$x),length.out=100)
  mm<-model.matrix(reformulas::nobars(form),nd)[,names(fixef(fit)),drop=FALSE]
  pr<-as.numeric(mm%*%fixef(fit));ps<-sqrt(rowSums((mm%*%as.matrix(vcov(fit)))*mm))
  curves[[k]]<-data.table(Module=id,Response=v,X_z=nd$x,Fitted=pr,Lower=pr-1.96*ps,Upper=pr+1.96*ps)
  obs[[k]]<-data.table(Module=id,Response=v,Sample_ID=dd$Sample_ID,season=as.character(dd$season),
   X_z=dd$x,Y_z=dd$y,Fitted=fitted(fit),Residual=residuals(fit),DHARMa_residual=sim$scaledResiduals)
 }
}
r<-rbindlist(rows);stopifnot(nrow(r)==96L,!anyNA(r$P_raw),all(r$Converged))
r[,`:=`(Displayed=P_raw<.05,Direction=ifelse(Beta>0,'Positive','Negative'),
 Same_sign_cluster=sign(Beta)==sign(Cluster_beta),
 Same_sign_original_gene=sign(Beta)==sign(Original_gene_signal_beta))]
r<-merge(r,q$modules[,.(Module,Family,Function=Label,Function_CN=Label_CN)],by='Module',all.x=TRUE,sort=FALSE)
r<-merge(r,dom[,.(Response,DOM=Label,DOM_CN=Label_CN,DOM_Group=Group,Order)],by='Response',all.x=TRUE,sort=FALSE)
setorder(r,Order,Module)
# Preserve original beta, SE, CI and raw p on the left; no refitting of b2.
left<-q$results[,.(Module,Variable,Label,Label_CN,Group,Order,Family,Function,Function_CN,
 Beta,SE,CI_low,CI_high,P_raw,Direction,Cluster_robust_beta,Cluster_robust_p,Singular,Converged)]
left[,Displayed:=P_raw<.05]
le<-left[Displayed==TRUE];re<-r[Displayed==TRUE]
chains<-merge(le[,.(Module,Variable,Biological=Label,Biological_CN=Label_CN,Group,
 Beta_bio_gene=Beta,P_bio_gene=P_raw)],
 re[,.(Module,Response,DOM,DOM_CN,Beta_gene_DOM=Beta,P_gene_DOM=P_raw)],by='Module',allow.cartesian=TRUE)
chains[,Sign_combination:=paste(ifelse(Beta_bio_gene>0,'positive','negative'),
 ifelse(Beta_gene_DOM>0,'positive','negative'),sep=' / ')]
chains[,Interpretation:='Two nominal associations sharing a gene unit; not a tested indirect effect']
rs<-r[,.(Tests=.N,Displayed=sum(Displayed),Positive=sum(Displayed & Beta>0),Negative=sum(Displayed & Beta<0),
 Cluster_nominal_same_sign=sum(Displayed & Cluster_p_raw<.05 & Same_sign_cluster)),by=.(Response,DOM,DOM_CN)]
csv(r,'06_all_96_gene_DOM_models.csv');csv(left,'07_original_240_bio_gene_models_rawP.csv')
csv(le,'08_displayed_32_bio_gene_edges.csv');csv(re,'09_displayed_gene_DOM_edges.csv')
csv(chains,'10_two_link_descriptive_connections_NOT_mediation.csv');csv(rs,'11_DOM_summary.csv')
csv(rbindlist(curves),'12_all_96_conditional_curves.csv');csv(rbindlist(obs),'13_all_96_residuals.csv')
wl<-rbindlist(warns,fill=TRUE);if(!nrow(wl))wl<-data.table(Module=character(),Response=character(),Warning=character())
csv(wl,'14_model_warnings.csv')
saveRDS(list(results=r,left=left,left_edges=le,right_edges=re,chains=chains,models=models,
 curves=rbindlist(curves),observations=rbindlist(obs),data=dd,dom=dom,modules=q$modules,
 bdict=q$bdict,summary=rs),file.path(OUT,'中间数据/b3_three_column_results.rds'))
write.xlsx(list(Gene_DOM_all_96=r,Bio_gene_all_240=left,Bio_gene_links=le,Gene_DOM_links=re,
 Descriptive_two_link_chains=chains,DOM_summary=rs,DOM_dictionary=dom,Functions=q$modules,
 Biological_dictionary=q$bdict,Input_data=cbind(data.table(dd[,setdiff(names(dd),c('x','y'))]),as.data.table(Y),as.data.table(q$responses)),Warnings=wl),
 file.path(OUT,'分析表格/b3_三列关联_完整结果.xlsx'),overwrite=TRUE)
stopifnot(identical(before,tools::md5sum(prev_path)))
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
cat(sprintf('DONE: reused %d bio--gene links; new gene--DOM links %d/%d (%d positive / %d negative), raw p < 0.05.\n',
 nrow(le),nrow(re),nrow(r),sum(re$Beta>0),sum(re$Beta<0)))
