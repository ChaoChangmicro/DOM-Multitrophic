# Fig 5b Fig S17 S18 | Pooled and seasonal ranks with a 999-draw station bootstrap.
# New, explicitly exploratory analysis requested by the user.
# Fixed gate BEFORE fitting: two-sided unadjusted Spearman p < 0.10.
# No BH, no absolute-rho cutoff, no environmental adjustment, no sample exclusions.
argv<-commandArgs(trailingOnly=FALSE)
HERE<-dirname(normalizePath(sub('^--file=','',argv[grepl('^--file=',argv)][1])))
OUT<-dirname(HERE);ROOT<-dirname(OUT);BASE<-dirname(dirname(ROOT))
.libPaths(c(file.path(ROOT,'b2_环境校正关联网络/R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(openxlsx)})
set.seed(20261027);THRESHOLD<-.10
csv<-function(d,n)fwrite(d,file.path(OUT,'分析表格',n),bom=TRUE)
mpath<-file.path(BASE,'meta/分析数据_2026-10-27/00_联合分析主表_132.csv')
apath<-file.path(ROOT,'a2_群落碳加工功能谱预览/分析表格/a2_plot_inputs.rds')
before<-tools::md5sum(c(mpath,apath));m<-fread(mpath);a<-readRDS(apath)
bio<-data.table(Taxon=rep(c('Archaea','Bacteria','Fungi','Algae','Protozoa','Invertebrates'),each=2),
 Taxon_CN=rep(c('古菌','细菌','真菌','藻类','原生生物','无脊椎动物'),each=2),
 Metric=rep(c('Richness','Shannon'),6),Metric_CN=rep(c('丰富度','Shannon指数'),6),
 Source=c('S(Archaea)','Archaea_Shannon','S(Bacteria)','Bacteria_Shannon',
 'S(Fungi)','Fungi_Shannon','S(Algae)','Algae_Shannon','S(Protozoa)','Protozoa_Shannon',
 'S(Invertebrate)','Inver_Shannon'))
bio[,Predictor:=paste(Taxon,Metric,sep='_')];bio[,Order:=.I]
dom<-data.table(Response=c('Mol_Richness','Mol_Shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC'),
 Label=c('Molecular richness','Molecular Shannon','RaoQ (H/C)','RaoQ (N/C)','RaoQ (AImod)','RaoQ (NOSC)'),
 Label_CN=c('分子丰富度','分子Shannon指数','RaoQ (H/C)','RaoQ (N/C)','RaoQ (AImod)','RaoQ (NOSC)'),
 Group=c(rep('Molecular diversity',2),rep('Molecular trait diversity',4)),Order=1:6)
md<-copy(a$modules)
md[,Label:=c('Galactose utilization','Galacturonate utilization','Glucuronate utilization','Galactonate utilization',
 'Catechol ortho-cleavage','Catechol meta-cleavage','Salicylate transformation','Cinnamate transformation',
 'Leucine metabolism','Histidine metabolism','Lysine metabolism','Methionine metabolism',
 'Fatty-acid beta-oxidation','VLCFA beta-oxidation','Acylglycerol degradation','Sphingosine metabolism')]
md[,Label_CN:=c('半乳糖利用','半乳糖醛酸利用','葡萄糖醛酸利用','半乳糖酸利用',
 '邻苯二酚邻位开环','邻苯二酚间位开环','水杨酸转化','肉桂酸转化','亮氨酸代谢','组氨酸代谢',
 '赖氨酸代谢','甲硫氨酸代谢','脂肪酸β氧化','超长链脂肪酸β氧化','酰基甘油分解','鞘氨醇代谢')]
md[,Order:=.I]
stopifnot(nrow(m)==132,!anyDuplicated(m$Sample_ID),all(bio$Source%in%names(m)),
 all(dom$Response%in%names(m)),setequal(colnames(a$relative_percent),m$Sample_ID))
xb<-as.matrix(m[,bio$Source,with=FALSE]);colnames(xb)<-bio$Predictor
xg<-t(a$relative_percent[md$Module,match(m$Sample_ID,colnames(a$relative_percent)),drop=FALSE])
dv<-dom$Response;y<-as.matrix(m[,..dv]);x<-cbind(xb,xg)
stopifnot(all(is.finite(x)),all(is.finite(y)),!anyNA(x),!anyNA(y))
writeLines(c('DOM-centred exploratory analysis; rule fixed before the new correlations:',
 'Left: six biological groups, each represented by richness and Shannon (12 predictors).',
 'Centre: the six existing DOM diversity metrics. Right: the same sixteen candidate functional units.',
 'Both association sets: pooled, two-sided Spearman correlation; p < 0.10; no BH and no rho cutoff.',
 'All 132 original samples retained; no environmental covariates and no selection of favourable seasons.',
 'The nominal p-values use the standard cor.test approximation, exact=FALSE for ties.',
 'Season-specific correlations and station-cluster bootstrap intervals are exported as descriptive sensitivity information, not as additional edge-selection gates.',
 'The paired-site structure is retained in the bootstrap. Nominal pooled p-values are exploratory and should not be interpreted as repeated-site-robust significance.',
 'This is a separate analysis of overall covariation, not a relabelled version of the earlier adjusted mixed models.',
 'The threshold will not be retuned after counting edges.'),file.path(OUT,'分析方案_预先固定.txt'))
csv(bio,'01_biological_dictionary.csv');csv(dom,'02_DOM_dictionary.csv');csv(md,'03_functional_dictionary.csv')
input<-data.table(Sample_ID=m$Sample_ID,season=m$season,Station_ID=sub('-2$','',m$Sample_ID),
 as.data.table(x),as.data.table(y))
csv(input,'04_complete_input_132.csv')
summ<-rbindlist(lapply(c(colnames(x),colnames(y)),function(v){z<-input[[v]]
 data.table(Variable=v,n=sum(is.finite(z)),Missing=sum(!is.finite(z)),Min=min(z),Max=max(z),
 Mean=mean(z),SD=sd(z),Unique=uniqueN(z))}))
csv(summ,'05_descriptive_summary.csv')

pair_test<-function(ix,season){
 rbindlist(lapply(colnames(x),function(v)rbindlist(lapply(colnames(y),function(d){
  xx<-x[ix,v];yy<-y[ix,d]
  t<-suppressWarnings(cor.test(xx,yy,method='spearman',alternative='two.sided',exact=FALSE))
  data.table(Predictor=v,Response=d,Season=season,n=length(ix),Rho=unname(t$estimate),P_raw=t$p.value)
 }))))
}
pooled<-pair_test(seq_len(nrow(m)),'Pooled')
seasonal<-rbindlist(lapply(c('Spring','Autumn'),function(s)pair_test(which(m$season==s),s)))
stopifnot(nrow(pooled)==168,!anyNA(pooled$P_raw),all(is.finite(pooled$Rho)))
pooled[,`:=`(Side=ifelse(Predictor%in%bio$Predictor,'Biology_DOM','Genes_DOM'),
 Displayed=P_raw<THRESHOLD,Direction=ifelse(Rho>0,'Positive','Negative'))]
pooled[,At_raw_p_005:=P_raw<.05]
seasonal[,Side:=ifelse(Predictor%in%bio$Predictor,'Biology_DOM','Genes_DOM')]

# Cluster bootstrap accounts for nominal repeated stations in its uncertainty intervals.
# It is NOT used to change the user-requested nominal-p display rule.
stations<-unique(input$Station_ID);indices<-split(seq_len(nrow(m)),input$Station_ID)
B<-999L;boot<-array(NA_real_,dim=c(ncol(x),ncol(y),B),dimnames=list(colnames(x),colnames(y),NULL))
for(i in seq_len(B)){
 ii<-unlist(indices[sample(stations,length(stations),replace=TRUE)],use.names=FALSE)
 boot[,,i]<-suppressWarnings(cor(x[ii,,drop=FALSE],y[ii,,drop=FALSE],method='spearman'))
}
ci<-rbindlist(lapply(colnames(x),function(v)rbindlist(lapply(colnames(y),function(d){
 z<-boot[v,d,];z<-z[is.finite(z)];qq<-quantile(z,c(.025,.975),names=FALSE)
 data.table(Predictor=v,Response=d,Cluster_CI95_low=qq[1],Cluster_CI95_high=qq[2],
 Cluster_bootstrap_valid=length(z))
}))))
pooled<-merge(pooled,ci,by=c('Predictor','Response'),all.x=TRUE,sort=FALSE)
seas<-dcast(seasonal,Predictor+Response~Season,value.var=c('Rho','P_raw'))
pooled<-merge(pooled,seas,by=c('Predictor','Response'),all.x=TRUE,sort=FALSE)
pooled[,Same_direction_both_seasons:=sign(Rho_Spring)==sign(Rho_Autumn)]
pooled<-merge(pooled,dom[,.(Response,DOM=Label,DOM_CN=Label_CN,DOM_Group=Group,DOM_Order=Order)],
 by='Response',all.x=TRUE,sort=FALSE)
bl<-merge(pooled[Side=='Biology_DOM'],bio,by='Predictor',all.x=TRUE,sort=FALSE)
ge<-merge(pooled[Side=='Genes_DOM'],md[,.(Predictor=Module,Family,Function=Label,Function_CN=Label_CN,Order)],
 by='Predictor',all.x=TRUE,sort=FALSE)
setorder(bl,Order,DOM_Order);setorder(ge,Order,DOM_Order)
all<-rbindlist(list(bl,ge),fill=TRUE);edges<-all[Displayed==TRUE]
counts<-all[,.(Tested=.N,Displayed=sum(Displayed),Positive=sum(Displayed & Rho>0),
 Negative=sum(Displayed & Rho<0),At_raw_p_005=sum(At_raw_p_005)),by=Side]
bydom<-all[,.(Tested=.N,Displayed=sum(Displayed),Positive=sum(Displayed & Rho>0),
 Negative=sum(Displayed & Rho<0)),by=.(Side,DOM_Order,DOM,DOM_CN)]
csv(bl,'06_all_72_biology_DOM_correlations.csv');csv(ge,'07_all_96_genes_DOM_correlations.csv')
csv(edges,'08_all_displayed_edges_p_lt_010.csv');csv(seasonal,'09_season_specific_correlations.csv')
csv(counts,'10_edge_counts.csv');csv(bydom,'11_edge_counts_by_DOM.csv')
csv(data.table(Path=c(mpath,apath),MD5=unname(before)),'12_input_checksums.csv')
saveRDS(list(bio_results=bl,gene_results=ge,all=all,edges=edges,counts=counts,bydom=bydom,
 seasonal=seasonal,bio=bio,dom=dom,modules=md,input=input,threshold=THRESHOLD),
 file.path(OUT,'中间数据/DOM_center_exploratory.rds'))
write.xlsx(list(Biology_DOM_72=bl,Genes_DOM_96=ge,Displayed_edges=edges,Counts=counts,
 Counts_by_DOM=bydom,Seasonal_correlations=seasonal,Biological_dictionary=bio,DOM_dictionary=dom,
 Functional_dictionary=md,Complete_input=input,Descriptive_summary=summ),
 file.path(OUT,'分析表格/DOM居中_宽松探索_完整结果.xlsx'),overwrite=TRUE)
stopifnot(identical(before,tools::md5sum(c(mpath,apath))))
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
cat('Fixed exploratory threshold:',THRESHOLD,'\n');print(counts)
