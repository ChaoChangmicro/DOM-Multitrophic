# Tables S38 S39 S47 | Conditional field analyses with six biological groups.
args<-commandArgs(FALSE);OUT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'..'));BASE<-dirname(dirname(OUT))
ROOT<-file.path(BASE,'meta/宏基因组_DOM功能互补分析_2026-10-27');SH<-file.path(ROOT,'00_共享预处理与功能定义');INPUT<-file.path(BASE,'meta/分析数据_2026-10-27')
.libPaths(c(file.path(ROOT,'b2_环境校正关联网络/R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(lmerTest);library(sandwich)})
setDTthreads(4);set.seed(20261027);D<-file.path(OUT,'data');wr<-function(x,n)fwrite(x,file.path(D,n),na='NA')
G<-c('Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates')
m<-fread(file.path(SH,'分析表格/22_analysis_master_132.csv'));rf<-fread(file.path(BASE,'分析过程/9层次分割和随机森林/随机森林/richness.csv'));rf<-rf[match(m$Sample_ID,site)]
stopifnot(nrow(m)==132,!anyDuplicated(m$Sample_ID),identical(rf$site,m$Sample_ID),max(abs(rf$DOC-m$TOC))<1e-8)

# Reconstruct all six biological categories separately. Never pool A/B/F.
bio<-file.path(INPUT,'2_生物群落与网络');nd<-fread(file.path(SH,'官方定义/原全局邻接矩阵_完整节点.csv'))$label
ed<-fread(file.path(bio,'原始来源/全局_network.edge_list.txt.gz'));present<-matrix(FALSE,length(nd),nrow(m),dimnames=list(nd,m$Sample_ID));ng<-setNames(rep(NA_character_,length(nd)),nd)
for(gu in G){
 mp<-fread(file.path(bio,'06_ASV分类注释',paste0(gu,'_分类及网络节点对应.csv.gz')));ct<-fread(file.path(bio,'05_群落计数',paste0(gu,'_ASV丰度_132.csv.gz')))
 mp<-mp[Network_node_ID%chin%nd];ii<-match(mp$Feature_ID,ct$Feature_ID);stopifnot(!anyNA(ii));sc<-m$Sample_ID
 present[mp$Network_node_ID,]<-as.matrix(ct[ii,..sc])>0;ng[mp$Network_node_ID]<-gu
}
stopifnot(!anyNA(ng));ei<-match(ed$source,nd);ej<-match(ed$target,nd);cross<-ng[ei]!=ng[ej];positive<-ed$correlation>0
net<-rbindlist(lapply(seq_len(nrow(m)),function(i){
 e<-present[ei,i]&present[ej,i];nn<-table(factor(ng[present[,i]],levels=G));poss<-(sum(nn)^2-sum(nn^2))/2
 data.table(Sample_ID=m$Sample_ID[i],Node_num=sum(present[,i]),Edge_num=sum(e),Overall_WTAs=sum(e&!cross),Positive_WTAs=sum(e&!cross&positive),Negative_WTAs=sum(e&!cross&!positive),Overall_CTAs=sum(e&cross),Positive_CTAs=sum(e&cross&positive),Negative_CTAs=sum(e&cross&!positive),Cross_possible_pairs=poss,Positive_CTA_density=sum(e&cross&positive)/poss,Negative_CTA_density=sum(e&cross&!positive)/poss)
}))
stopifnot(all(net$Node_num==m$nodes_num),all(net$Edge_num==m$edges_num),all(net$Edge_num==net$Overall_WTAs+net$Overall_CTAs))
wr(net,'01_six_group_network_counts.csv');wr(data.table(Node=nd,Guild=unname(ng)),'02_network_node_groups.csv')
wr(data.table(Sample_ID=m$Sample_ID,Node_difference=net$Node_num-m$nodes_num,Edge_difference=net$Edge_num-m$edges_num,CTA_change_after_separating_groups=net$Overall_CTAs-m$cross_all_num_end),'03_reconstruction_audit.csv')
for(v in setdiff(names(net),'Sample_ID'))rf[[v]]<-net[[v]]

network<-c('Node_num','Edge_num','AvgK','AvgCC','Graph_density','betweenness_centralization','degree_centralization','Modularity','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs','Positive_CTA_density','Negative_CTA_density')
logvars<-c('Node_num','Edge_num','AvgK','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs')
alpha<-c('S(Archaea)','S(Bacteria)','S(Fungi)','S(Algae)','S(Protozoa)','S(Invertebrate)','Archaea_Shannon','Bacteria_Shannon','Fungi_Shannon','Algae_Shannon','Protozoa_Shannon','Inver_Shannon')
community<-c('PC1_archaea','PC1_bacteria','PC1_fungi','PC1_algae','PC1_protozoa','PC1_inver')
DOM<-c('Mol_Richness','Mol_Shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')
fm<-fread(file.path(ROOT,'a2_群落碳加工功能谱预览/分析表格/a2_relative_gene_abundance_percent.csv'));Yfun<-t(as.matrix(fm[,..sc]));colnames(Yfun)<-fm$Module
md<-fread(file.path(ROOT,'b2_环境校正关联网络/分析表格/02_carbon_function_definitions.csv'));md<-md[,!grepl('_CN$',names(md)),with=FALSE];wr(md,'04_function_definitions.csv')
Z<-function(x)as.numeric(scale(x))
dd<-data.frame(Sample_ID=m$Sample_ID,Station_ID=factor(m$Station_ID),Coord_ID=factor(m$Coord_ID),season=factor(m$season,levels=c('Spring','Autumn')),ln_CDDU=Z(log1p(m$Network)),pH=Z(rf$pH),ln_DOC=Z(log1p(rf$DOC)),ln_TN=Z(log1p(rf$TN)),ln_TP=Z(log1p(rf$TP)),WT=Z(rf$WT),ln_Conductivity=Z(log1p(rf$Conductivity)),Node_size=Z(log1p(rf$Node_num)))
predictor_values<-cbind(as.data.frame(rf[,..network]),as.data.frame(m[,..alpha]),as.data.frame(m[,..community]));stopifnot(!anyNA(predictor_values))
covars<-c('season','ln_CDDU','pH','ln_DOC','ln_TN','ln_TP','WT','ln_Conductivity');adj<-paste(covars,collapse=' + ')
formula<-as.formula(paste('y ~ x +',adj,'+ (1|Station_ID)'));ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000),check.conv.singular='ignore')
fitone<-function(f,d)suppressWarnings(lmerTest::lmer(f,data=d,REML=TRUE,control=ctrl))
X<-model.matrix(reformulate(covars),dd)[,-1,drop=FALSE];wr(data.table(Covariate=colnames(X),VIF=sapply(seq_len(ncol(X)),function(j)1/(1-summary(lm(X[,j]~X[,-j,drop=FALSE]))$r.squared))),'05_adjustment_VIF.csv')
wr(cbind(data.table(dd),as.data.table(predictor_values),m[,..DOM],as.data.table(Yfun)),'06_analysis_input_132.csv')

specs<-rbindlist(list(CJ(Family='Network_DOM',Predictor=network,Response=DOM),CJ(Family='Network_function',Predictor=network,Response=colnames(Yfun)),CJ(Family='Alpha_function',Predictor=alpha,Response=colnames(Yfun)),CJ(Family='Community_function',Predictor=community,Response=colnames(Yfun)),CJ(Family='Function_DOM',Predictor=colnames(Yfun),Response=DOM)))
wr(specs,'07_fixed_test_families.csv')
results<-list();points<-list();curves<-list();models<-list();warnings<-list()
for(i in seq_len(nrow(specs))){
 s<-specs[i];pr<-s$Predictor;re<-s$Response;fn<-s$Family;if(i%%50==1){message(i,'/',nrow(specs),' ',fn,' ',pr,' ',re)}
 xx<-if(fn=='Function_DOM')sqrt(Yfun[,pr]/100)else predictor_values[[pr]]
 if(pr%in%logvars || pr%in%alpha[1:6])xx<-log1p(xx)
 yy<-if(re%in%DOM)m[[re]]else sqrt(Yfun[,re]/100)
 dd$x<-Z(xx);dd$y<-Z(yy);f<-fitone(formula,dd);co<-coef(summary(f));b<-co['x','Estimate'];se<-co['x','Std. Error'];df<-co['x','df'];ci<-b+c(-1,1)*qt(.975,df)*se
 lmfit<-lm(as.formula(paste('y ~ x +',adj)),dd);crse<-sqrt(vcovCL(lmfit,cluster=dd$Station_ID,type='HC1')['x','x']);crp<-2*pt(-abs(coef(lmfit)['x']/crse),df=nlevels(dd$Station_ID)-1)
 f0<-fitone(y~x+season+(1|Station_ID),dd);c0<-coef(summary(f0))
 nsb<-nsp<-NA_real_
 if(pr%in%c('Edge_num','AvgK','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs','Positive_CTA_density','Negative_CTA_density')){
  ff<-fitone(update(formula,.~.+Node_size),dd);cn<-coef(summary(ff));nsb<-cn['x','Estimate'];nsp<-cn['x','Pr(>|t|)']
 }
 rawrho<-cor(xx,yy,method='spearman');cp<-cor.test(xx,yy,method='spearman',exact=FALSE)$p.value
 vc<-as.data.frame(VarCorr(f));mx<-model.matrix(lmfit);condvif<-1/(1-summary(lm(mx[,'x']~mx[,setdiff(colnames(mx),c('(Intercept)','x')),drop=FALSE]))$r.squared)
 results[[i]]<-data.table(Family=fn,Predictor=pr,Response=re,n=132,n_stations=nlevels(dd$Station_ID),Beta=b,SE=se,df=df,CI_low=ci[1],CI_high=ci[2],P_raw=co['x','Pr(>|t|)'],Cluster_beta=coef(lmfit)['x'],Cluster_p=crp,Baseline_beta=c0['x','Estimate'],Baseline_p=c0['x','Pr(>|t|)'],Node_adjusted_beta=nsb,Node_adjusted_p=nsp,Spearman_rho=rawrho,Spearman_p=cp,Singular=isSingular(f),Converged=is.null(f@optinfo$conv$lme4$messages),Predictor_VIF=condvif,Shapiro_p=shapiro.test(residuals(f))$p.value,Max_abs_std_residual=max(abs(residuals(f)/sigma(f))),Station_variance=vc$vcov[vc$grp=='Station_ID'])
 key<-paste(fn,pr,re,sep='|');models[[key]]<-f
 points[[i]]<-data.table(Family=fn,Predictor=pr,Response=re,Sample_ID=dd$Sample_ID,season=dd$season,X_z=dd$x,Y_z=dd$y,Partial_residual=fixef(f)['(Intercept)']+b*dd$x+residuals(f))
 ndat<-dd[rep(1,100),];ndat$x<-seq(min(dd$x),max(dd$x),length.out=100);for(v in covars[covars!='season'])ndat[[v]]<-0
 ndat$season<-factor('Spring',levels=c('Spring','Autumn'));mm<-model.matrix(lme4::nobars(formula),ndat);mm<-mm[,names(fixef(f)),drop=FALSE];v<-as.matrix(vcov(f));est<-as.numeric(mm%*%fixef(f));ers<-sqrt(rowSums((mm%*%v)*mm));crit<-qt(.975,df)
 curves[[i]]<-data.table(Family=fn,Predictor=pr,Response=re,X_z=ndat$x,Fitted=est,Lower=est-crit*ers,Upper=est+crit*ers)
}
rr<-rbindlist(results);rr[,Q_BH:=p.adjust(P_raw,'BH'),by=Family];rr[,Cluster_q:=p.adjust(Cluster_p,'BH'),by=Family];rr[,Baseline_q:=p.adjust(Baseline_p,'BH'),by=Family];rr[,Node_adjusted_q:=p.adjust(Node_adjusted_p,'BH',n=.N),by=Family];rr[,Spearman_q:=p.adjust(Spearman_p,'BH'),by=Family]
stopifnot(nrow(rr)==736,all(rr$Converged));wr(rr,'08_all_associations.csv');wr(rbindlist(points),'09_partial_residuals.csv');wr(rbindlist(curves),'10_conditional_curves.csv');saveRDS(list(results=rr,models=models,data=dd,functions=Yfun,predictors=predictor_values,master=m,formula=formula),file.path(OUT,'reproducibility/field_models.rds'))
wr(rr[,.(n_tests=.N,positive_q05=sum(Q_BH<.05&Beta>0),negative_q05=sum(Q_BH<.05&Beta<0),singular=sum(Singular)),by=Family],'11_results_summary.csv')
capture.output(sessionInfo(),file=file.path(OUT,'reproducibility/R_sessionInfo.txt'));print(rr[Q_BH<.05 & Family%in%c('Network_DOM','Network_function'),.(Family,Predictor,Response,Beta,Q_BH,Cluster_q)]);message('Completed 736 models with all six groups kept separate.')
