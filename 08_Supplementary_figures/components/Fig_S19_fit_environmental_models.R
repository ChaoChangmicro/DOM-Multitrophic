# Fig S19 | Upstream mixed models and covariates.
# Biological attributes -> selected carbon-processing gene signals.
# Primary analysis fixed before fitting: 15 predictors x 16 responses = 240 tests.
# One biological predictor per LMM; adjustment set is fixed, not selected by AIC/p.
# Bipartite is a visualization of coefficients, not a second inference method.
args <- commandArgs(trailingOnly=FALSE)
HERE <- dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)][1])))
OUT <- dirname(HERE); ROOT <- dirname(OUT); BASE <- dirname(dirname(ROOT))
.libPaths(c(file.path(OUT,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(lme4);library(lmerTest)
 library(sandwich);library(openxlsx);library(DHARMa)})
set.seed(20261027)
for(x in c('分析表格','图件','模型诊断','中间数据','文献方法'))
 dir.create(file.path(OUT,x),recursive=TRUE,showWarnings=FALSE)
csv <- function(d,n)fwrite(d,file.path(OUT,'分析表格',n),bom=TRUE)
mpath<-file.path(BASE,'meta/分析数据_2026-10-27/00_联合分析主表_132.csv')
rpath<-file.path(BASE,'分析过程/9层次分割和随机森林/随机森林/richness.csv')
apath<-file.path(ROOT,'a2_群落碳加工功能谱预览/分析表格/a2_plot_inputs.rds')
m<-fread(mpath);rf<-fread(rpath);a<-readRDS(apath)
stopifnot(nrow(m)==132,!anyDuplicated(m$Sample_ID),!anyDuplicated(rf$site))
rf<-rf[match(m$Sample_ID,site)];stopifnot(identical(rf$site,m$Sample_ID))
Y<-t(a$relative_percent[,match(m$Sample_ID,colnames(a$relative_percent)),drop=FALSE])
Yraw<-t(a$raw[,match(m$Sample_ID,colnames(a$raw)),drop=FALSE])
stopifnot(all(Y>=0),!anyNA(Y),identical(rownames(Y),m$Sample_ID))
checks<-data.table(Check=c('Matched samples','Duplicate sample IDs','Module count','Spring samples','Autumn samples',
 'PC1 environmental matrix/master max difference','Shannon environmental matrix/master max difference','DOC(environmental matrix)/TOC(master) max difference',
 'Edge = WTA + CTA max error','WTA = positive + negative max error','CTA = positive + negative max error'),
 Value=c(nrow(m),anyDuplicated(m$Sample_ID),ncol(Y),sum(m$season=='Spring'),sum(m$season=='Autumn'),
 max(abs(rf$PC1-m$PC1_all)),max(abs(rf$Shannon-m$Total_shannon)),max(abs(rf$DOC-m$TOC)),
 max(abs(rf$Edge_num-rf$Overall_WTAs-rf$Overall_CTAs)),
 max(abs(rf$Overall_WTAs-rf$Positive_WTAs-rf$Negative_WTAs)),
 max(abs(rf$Overall_CTAs-rf$Positive_CTAs-rf$Negative_CTAs))))
stopifnot(all(checks$Value[6:11]<1e-8))
csv(checks,'00_input_validation.csv')

bio<-c('Richness','Shannon','PC1','PC2','Node_num','AvgK','AvgCC','Graph_density',
 'betweenness_centralization','degree_centralization','Modularity',
 'Negative_WTAs','Positive_WTAs','Negative_CTAs','Positive_CTAs')
lab<-c('Biological richness','Biological Shannon','Composition PC1','Composition PC2','Node number',
 'Mean degree','Clustering coefficient','Network density','Betweenness centralization',
 'Degree centralization','Modularity','Negative WTAs','Positive WTAs','Negative CTAs','Positive CTAs')
cn<-c('综合生物丰富度','综合生物Shannon指数','群落组成PC1','群落组成PC2','节点数','平均度',
 '聚类系数','网络密度','介数中心化','度中心化','模块度','负向同营养级关联',
 '正向同营养级关联','负向跨营养级关联','正向跨营养级关联')
group<-c(rep('Diversity',2),rep('Composition',2),rep('Complexity',7),rep('Association',4))
log_bio<-c('Node_num','AvgK','Negative_WTAs','Positive_WTAs','Negative_CTAs','Positive_CTAs')
bd<-data.table(Variable=bio,Label=lab,Label_CN=cn,Group=group,Order=1:15,
 Transformation=ifelse(bio%in%log_bio,'ln(x+1), then z-score','z-score'))
md<-copy(a$modules)
md[,Label:=c('Galactose utilization','Galacturonate utilization','Glucuronate utilization','Galactonate utilization',
 'Catechol ortho-cleavage','Catechol meta-cleavage','Salicylate transformation','Cinnamate transformation',
 'Leucine metabolism','Histidine metabolism','Lysine metabolism','Methionine metabolism',
 'Fatty-acid beta-oxidation','VLCFA beta-oxidation','Acylglycerol degradation','Sphingosine metabolism')]
md[,Label_CN:=c('半乳糖利用','半乳糖醛酸利用','葡萄糖醛酸利用','半乳糖酸利用',
 '邻苯二酚邻位开环','邻苯二酚间位开环','水杨酸转化','肉桂酸转化','亮氨酸代谢','组氨酸代谢',
 '赖氨酸代谢','甲硫氨酸代谢','脂肪酸β氧化','超长链脂肪酸β氧化','酰基甘油分解','鞘氨醇代谢')]
csv(bd,'01_biological_predictors.csv');csv(md,'02_carbon_function_definitions.csv')
csv(data.table(Variable=c('Edge_num','Overall_WTAs','Overall_CTAs'),
 Reason=c('Exact total of WTA and CTA counts','Exact sum of positive and negative WTAs','Exact sum of positive and negative CTAs'),
 Decision='Retain signed components; omit redundant totals from the primary hypothesis family'),
 '03_redundant_total_exclusions.csv')

Z<-function(x)as.numeric(scale(x))
dd<-data.frame(Sample_ID=m$Sample_ID,Station_ID=factor(sub('-2$','',m$Sample_ID)),
 season=factor(m$season,levels=c('Spring','Autumn')),
 ln_CDDU=Z(log1p(m$Network)),pH=Z(rf$pH),ln_DOC=Z(log1p(rf$DOC)),
 ln_TN=Z(log1p(rf$TN)),ln_TP=Z(log1p(rf$TP)),WT=Z(rf$WT),ln_Conductivity=Z(log1p(rf$Conductivity)))
for(v in bio){x<-rf[[v]];if(v%in%log_bio)x<-log1p(x);dd[[v]]<-Z(x)}
stopifnot(!anyNA(dd),!anyDuplicated(dd$Sample_ID))
covars<-c('season','ln_CDDU','pH','ln_DOC','ln_TN','ln_TP','WT','ln_Conductivity')
csv(data.table(Variable=c(covars,'Station_ID'),Role=c(rep('Fixed adjustment',8),'Random intercept'),
 Definition=c('Spring / Autumn','ln(CDDU+1), z-score','pH, z-score','ln(DOC+1), z-score',
 'ln(TN+1), z-score','ln(TP+1), z-score','Water temperature, z-score',
 'ln(conductivity+1), z-score','Nominal sample station: remove terminal -2 from sample ID')),
 '04_adjustment_set.csv')
csv(cbind(data.table(dd),as.data.table(Y)),'05_analysis_input_132_samples.csv')
csv(data.table(Source=c(mpath,rpath,apath),MD5=unname(tools::md5sum(c(mpath,rpath,apath)))),
 '06_input_checksums.csv')
bio_cor<-cor(rf[,..bio]);csv(data.table(Variable=bio,as.data.table(bio_cor)),'07_predictor_correlations.csv')
# Outcome-independent collinearity check of the fixed adjustment set only.
X<-model.matrix(reformulate(covars),dd)[,-1,drop=FALSE]
vifs<-sapply(seq_len(ncol(X)),function(j)1/(1-summary(lm(X[,j]~X[,-j,drop=FALSE]))$r.squared))
csv(data.table(Variable=colnames(X),VIF=vifs),'08_adjustment_VIF.csv')

rows<-list();mods<-list();curves<-list();warnings_log<-list();diag_rows<-list();obs<-list()
adjust<-paste(covars,collapse=' + ')
form<-as.formula(paste('y ~ x +',adjust,'+ (1|Station_ID)'))
form0<-y~x+season+(1|Station_ID)
ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000),check.conv.singular='ignore')
fit_lmm<-function(f,d)lmerTest::lmer(f,data=d,REML=TRUE,control=ctrl)
key<-0L
for(j in seq_len(ncol(Y))){
 id<-colnames(Y)[j];cat(sprintf('[%02d/16] %s\n',j,id));flush.console()
 dd$y<-Z(sqrt(Y[,j]/100));dd$y_original<-dd$y
 for(v in bio){
  key<-key+1L;dd$x<-dd[[v]];w<-character()
  fit<-withCallingHandlers(tryCatch(fit_lmm(form,dd),error=function(e)e),
   warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')})
  if(inherits(fit,'error'))stop('Primary model failed: ',id,' / ',v,': ',conditionMessage(fit))
  sm<-coef(summary(fit));b<-sm['x','Estimate'];se<-sm['x','Std. Error'];df<-sm['x','df'];p<-sm['x','Pr(>|t|)']
  ci<-b+c(-1,1)*qt(.975,df)*se
  sg<-isSingular(fit,tol=1e-4);vc<-as.data.frame(VarCorr(fit));icc<-vc$vcov[vc$grp=='Station_ID']/sum(vc$vcov)
  # Baseline and normalization checks are supplementary, not used to select primary edges.
  f0<-suppressWarnings(fit_lmm(form0,dd));s0<-coef(summary(f0))
  dd$y<-Z(Y[,j]);fu<-suppressWarnings(fit_lmm(form,dd));su<-coef(summary(fu));dd$y<-dd$y_original
  # Cluster-robust fixed-effects sensitivity to the station distribution assumption.
  ff<-lm(as.formula(paste('y ~ x +',adjust)),data=dd)
  cv<-sandwich::vcovCL(ff,cluster=dd$Station_ID,type='HC1');sec<-sqrt(cv['x','x'])
  pc<-2*pt(-abs(coef(ff)['x']/sec),df=nlevels(dd$Station_ID)-1)
  rows[[key]]<-data.table(Module=id,Variable=v,n=nrow(dd),n_stations=nlevels(dd$Station_ID),
   Beta=b,SE=se,df=df,CI_low=ci[1],CI_high=ci[2],P_raw=p,
   Station_ICC=icc,Singular=sg,Converged=is.null(fit@optinfo$conv$lme4$messages),
   Baseline_beta=s0['x','Estimate'],Baseline_p=s0['x','Pr(>|t|)'],
   Untransformed_response_beta=su['x','Estimate'],Untransformed_response_p=su['x','Pr(>|t|)'],
   Cluster_robust_beta=coef(ff)['x'],Cluster_robust_p=pc,
   Marginal_R2=var(predict(fit,re.form=NA))/(var(predict(fit,re.form=NA))+sum(vc$vcov)))
  mods[[paste(id,v,sep='__')]]<-fit
  if(length(w))warnings_log[[length(warnings_log)+1L]]<-data.table(Module=id,Variable=v,Warning=unique(w))
  # Population-level conditional curve, other continuous covariates at mean, Spring reference.
  nd<-dd[rep(1,100),,drop=FALSE];for(z in setdiff(covars,'season'))nd[[z]]<-0
  nd$season<-factor('Spring',levels=levels(dd$season));nd$x<-seq(min(dd$x),max(dd$x),length.out=100)
  mm<-model.matrix(reformulas::nobars(form),nd);mm<-mm[,names(fixef(fit)),drop=FALSE]
  pr<-as.numeric(mm%*%fixef(fit));ps<-sqrt(rowSums((mm%*%as.matrix(vcov(fit)))*mm))
  curves[[key]]<-data.table(Module=id,Variable=v,X_z=nd$x,Fitted=pr,Lower=pr-1.96*ps,Upper=pr+1.96*ps)
  # Conditional residuals and simulation tests are retained for every primary model.
  sim<-suppressWarnings(DHARMa::simulateResiduals(fit,n=250,plot=FALSE,seed=20261027+key,simulateREs='unconditional'))
  tu<-suppressWarnings(DHARMa::testUniformity(sim,plot=FALSE))
  td<-suppressWarnings(DHARMa::testDispersion(sim,plot=FALSE))
  res<-residuals(fit);hat<-hatvalues(fit)
  diag_rows[[key]]<-data.table(Module=id,Variable=v,DHARMa_uniformity_p=tu$p.value,
   DHARMa_dispersion_p=td$p.value,Max_abs_standardized_residual=max(abs(res/sigma(fit))),
   Max_leverage=max(hat),Shapiro_p=shapiro.test(res)$p.value)
  obs[[key]]<-data.table(Module=id,Variable=v,Sample_ID=m$Sample_ID,Station_ID=as.character(dd$Station_ID),
   season=m$season,X_z=dd$x,Y_z=dd$y,Fitted=fitted(fit),Residual=res,DHARMa_residual=sim$scaledResiduals)
 }
}
rr<-rbindlist(rows);stopifnot(nrow(rr)==240L,!anyNA(rr$P_raw),all(rr$Converged))
rr[,P_BH:=p.adjust(P_raw,method='BH')]
rr[,Baseline_P_BH:=p.adjust(Baseline_p,method='BH')]
rr[,Cluster_robust_P_BH:=p.adjust(Cluster_robust_p,method='BH')]
rr[,Untransformed_response_P_BH:=p.adjust(Untransformed_response_p,method='BH')]
rr[,`:=`(Supported=P_BH<.05,Nominal_only=P_raw<.05 & P_BH>=.05,
 Direction=ifelse(Beta>0,'Positive','Negative'),
 Sign_agrees_untransformed=sign(Beta)==sign(Untransformed_response_beta),
 Sign_agrees_cluster_robust=sign(Beta)==sign(Cluster_robust_beta))]
rr<-merge(rr,bd,by='Variable',all.x=TRUE,sort=FALSE)
rr<-merge(rr,md[,.(Module,Family,Function=Label,Function_CN=Label_CN)],by='Module',all.x=TRUE,sort=FALSE)
rr<-merge(rr,rbindlist(diag_rows),by=c('Module','Variable'),all.x=TRUE,sort=FALSE)
setorder(rr,Module,Order)
csv(rr,'09_all_240_adjusted_associations.csv')
csv(rr[Supported==TRUE],'10_primary_bipartite_edges_BH.csv')
csv(rr[P_raw<.05],'11_exploratory_edges_raw_p.csv')
csv(rbindlist(curves),'12_all_conditional_curves.csv')
csv(rbindlist(obs),'13_all_fitted_residuals.csv')
wl<-rbindlist(warnings_log,fill=TRUE);if(!nrow(wl))wl<-data.table(Module=character(),Variable=character(),Warning=character())
csv(wl,'14_model_warnings.csv')
summary<-rr[,.(Tests=.N,FDR_supported=sum(Supported),Positive=sum(Supported & Beta>0),
 Negative=sum(Supported & Beta<0),Nominal_only=sum(Nominal_only),
 Supported_cluster_FDR=sum(Supported & Cluster_robust_P_BH<.05),
 Supported_same_sign_raw_response=sum(Supported & Sign_agrees_untransformed)),by=.(Group,Variable,Label)]
csv(summary,'15_predictor_summary.csv')
fs<-rr[,.(Tests=.N,FDR_supported=sum(Supported),Positive=sum(Supported & Beta>0),Negative=sum(Supported & Beta<0),
 Nominal_only=sum(Nominal_only)),by=.(Family,Module,Function)]
csv(fs,'16_function_summary.csv')
saveRDS(list(results=rr,models=mods,data=dd,responses=Y,raw_responses=Yraw,bdict=bd,modules=md,
 curves=rbindlist(curves),observations=rbindlist(obs),summary=summary,function_summary=fs),
 file.path(OUT,'中间数据/b2_adjusted_results.rds'))
tabs<-list(All_240_tests=rr,Primary_edges=rr[Supported==TRUE],Nominal_p_edges=rr[P_raw<.05],
 Predictor_summary=summary,Function_summary=fs,Predictors=bd,Functions=md,
 Adjustment=fread(file.path(OUT,'分析表格/04_adjustment_set.csv')),
 Input_validation=checks,Model_input=cbind(data.table(dd[,setdiff(names(dd),c('y','y_original','x'))]),as.data.table(Y)),
 Adjustment_VIF=fread(file.path(OUT,'分析表格/08_adjustment_VIF.csv')),Warnings=wl)
openxlsx::write.xlsx(tabs,file.path(OUT,'分析表格/b2_环境校正关联_完整结果.xlsx'),overwrite=TRUE)
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
cat(sprintf('DONE: 240 models; %d BH-supported links (%d positive; %d negative); %d nominal-only.\n',
 sum(rr$Supported),sum(rr$Supported & rr$Beta>0),sum(rr$Supported & rr$Beta<0),sum(rr$Nominal_only)))
