# Fig S19 | Generate the three covariate specifications for Table S23.
# Diagnostic comparison of three different conditional-association questions.
# DO NOT select a model by how many p<0.05 links it produces.
# Existing full-adjustment results and the main figure stay unchanged.
args<-commandArgs(trailingOnly=FALSE)
HERE<-dirname(normalizePath(sub('^--file=','',args[grepl('^--file=',args)][1])))
OUT<-dirname(HERE);ROOT<-dirname(OUT);PREV<-file.path(ROOT,'b2_环境校正关联网络')
.libPaths(c(file.path(PREV,'R_library'),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(lme4);library(lmerTest);library(openxlsx)})
DEST<-file.path(OUT,'分析口径对照_不替换主图')
dir.create(DEST,showWarnings=FALSE)
protected<-file.path(OUT,c('中间数据/b3_three_column_results.rds',
 '分析表格/06_all_96_gene_DOM_models.csv','分析表格/b3_三列关联_完整结果.xlsx'))
before<-tools::md5sum(protected)
q<-readRDS(protected[1]);p<-readRDS(file.path(PREV,'中间数据/b2_adjusted_results.rds'))
master<-fread(file.path(dirname(dirname(ROOT)),'meta/分析数据_2026-10-27/00_联合分析主表_132.csv'))
dd<-q$data;master<-master[match(dd$Sample_ID,Sample_ID)]
stopifnot(identical(master$Sample_ID,dd$Sample_ID),identical(rownames(p$responses),dd$Sample_ID))
Z<-function(x)as.numeric(scale(x));X<-apply(sqrt(p$responses/100),2,Z)
forms<-list(Season_station=y~x+season+(1|Station_ID),
 Season_river_station=y~x+season+ln_CDDU+(1|Station_ID))
ctrl<-lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=100000),check.conv.singular='ignore')
rows<-list();kk<-0L
writeLines(c('Diagnostic purpose: compare interpretations, NOT select the densest network.',
 'Fixed before these supplementary fits:',
 'A: DOM_z ~ gene_z + season + (1|Station_ID)',
 'B: DOM_z ~ gene_z + season + ln_CDDU_z + (1|Station_ID)',
 'C: the existing full adjustment model (reused unchanged).',
 'Same 96 gene-DOM pairs, same 132 samples, same transformations, REML and Satterthwaite tests.',
 'Report all models, coefficients, 95% CIs and raw p values. No model replaces C based on link count.',
 'A estimates season-conditional spatial covariation; B further conditions on river size; C also conditions on six water-quality variables.',
 'Changes between models are not estimates of mediation or proofs of overadjustment.'),
 file.path(DEST,'方案_拟合前固定.txt'))
for(v in q$dom$Response){
 cat('Covariate comparison:',v,'\n');flush.console();dd$y<-Z(master[[v]])
 for(id in colnames(X)){
  dd$x<-X[,id]
  for(s in names(forms)){
   f<-suppressWarnings(lmerTest::lmer(forms[[s]],data=dd,REML=TRUE,control=ctrl))
   z<-coef(summary(f));b<-z['x','Estimate'];se<-z['x','Std. Error'];df<-z['x','df']
   kk<-kk+1L;rows[[kk]]<-data.table(Stage=s,Module=id,Response=v,Beta=b,SE=se,df=df,
    CI_low=b-qt(.975,df)*se,CI_high=b+qt(.975,df)*se,P_raw=z['x','Pr(>|t|)'],
    Singular=isSingular(f,tol=1e-4),Converged=is.null(f@optinfo$conv$lme4$messages))
  }
 }
}
r<-rbindlist(rows)
full<-q$results[,.(Stage='Full_environment_station',Module,Response,Beta,SE,df,CI_low,CI_high,P_raw,Singular,Converged)]
r<-rbind(r,full);stopifnot(nrow(r)==288,all(r$Converged),!anyNA(r$P_raw))
r[,Stage:=factor(Stage,levels=c(names(forms),'Full_environment_station'))]
r<-merge(r,q$modules[,.(Module,Function=Label,Function_CN=Label_CN)],by='Module',all.x=TRUE,sort=FALSE)
r<-merge(r,q$dom[,.(Response,DOM=Label,DOM_CN=Label_CN,Order)],by='Response',all.x=TRUE,sort=FALSE)
r[,Nominal:=P_raw<.05];setorder(r,Stage,Order,Module)
counts<-r[,.(Tests=.N,Raw_p_below_005=sum(Nominal),Positive=sum(Nominal & Beta>0),Negative=sum(Nominal & Beta<0)),by=Stage]
counts_dom<-r[,.(Tests=.N,Raw_p_below_005=sum(Nominal),Positive=sum(Nominal & Beta>0),Negative=sum(Nominal & Beta<0)),by=.(Stage,Order,DOM,DOM_CN)]
wide<-dcast(r,Module+Response+Function+DOM~Stage,value.var=c('Beta','P_raw'))
write.xlsx(list(All_288_models=r,Overall_counts=counts,Counts_by_DOM=counts_dom,Side_by_side=wide),
 file.path(DEST,'协变量口径对照_完整结果.xlsx'),overwrite=TRUE)
fwrite(r,file.path(DEST,'all_three_model_sets.csv'),bom=TRUE)
fwrite(counts,file.path(DEST,'counts_by_model_set.csv'),bom=TRUE)
fwrite(counts_dom,file.path(DEST,'counts_by_DOM_and_model.csv'),bom=TRUE)
stopifnot(identical(before,tools::md5sum(protected)))
capture.output(print(counts),print(counts_dom),file=file.path(DEST,'结果摘要.txt'))
cat('Diagnostic comparison finished. Main model, graph edge set and workbook unchanged.\n')
print(counts)
