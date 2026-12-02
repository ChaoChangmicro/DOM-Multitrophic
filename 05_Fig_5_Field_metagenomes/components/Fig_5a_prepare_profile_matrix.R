# Fig 5a | Prepare relative KO signals and row-standardised scores.
# Standalone preview: pooled community genes; no six-guild inference, regressions, or significance selection.
args<-commandArgs(trailingOnly=FALSE)
ROOT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'../..'))
source(file.path(ROOT,'00_共享预处理与功能定义/R代码/config.R'))
suppressPackageStartupMessages(library(grid))
OUT<-file.path(ROOT,'a2_群落碳加工功能谱预览')
logmsg('Reading cached candidate-gene abundances; pooling all taxonomic assignments')
q<-readRDS(file.path(CACHE,'selected_gene_inputs.rds'))
md<-q$modules$modules;sm<-copy(q$samples);mat<-q$abundance;gm<-q$map[Type=='KO']
sm[,season:=factor(season,levels=c('Spring','Autumn'))]
setorder(sm,season,Network,Sample_ID);sm[,Plot_order:=.I]
stopifnot(nrow(sm)==132L,!anyDuplicated(sm$Sample_ID))
gene_ids<-unique(gm$GeneID);ii<-match(gene_ids,rownames(mat));stopifnot(!anyNA(ii))
# Denominator counts each candidate carbon-KO gene ONCE, even if linked to multiple modules.
denominator<-colSums(mat[ii,,drop=FALSE]);stopifnot(all(denominator>0))
raw<-matrix(0,nrow(md),ncol(mat),dimnames=list(md$Module,colnames(mat)))
audit<-list()
for(i in seq_len(nrow(md))) {
  ks<-unique(unlist(regmatches(md$Definition[i],gregexpr('K[0-9]{5}',md$Definition[i]))))
  genes<-unique(gm[Function %chin% ks,GeneID]);idx<-match(genes,rownames(mat));stopifnot(!anyNA(idx))
  raw[i,]<-colSums(mat[idx,,drop=FALSE])
  audit[[i]]<-data.table(Module=md$Module[i],Family=md$Family[i],n_KOs_in_definition=length(ks),n_matched_genes=length(genes))
}
relative<-sweep(raw,2,denominator,'/')*100
relative<-relative[,sm$Sample_ID,drop=FALSE];raw<-raw[,sm$Sample_ID,drop=FALSE]
zs<-t(apply(relative,1,function(x)if(sd(x)>0)(x-mean(x))/sd(x) else rep(0,length(x))))
dimnames(zs)<-dimnames(relative)
z_display<-zs;z_display[z_display< -2.5]<- -2.5;z_display[z_display>2.5]<-2.5
stopifnot(all(is.finite(relative)),all(is.finite(zs)),all(relative>=0),all(relative<=100+1e-8))
means<-rowMeans(relative)
csv(data.table(Module=rownames(relative),as.data.table(relative)),file.path(OUT,'分析表格/a2_relative_gene_abundance_percent.csv'))
csv(data.table(Module=rownames(zs),as.data.table(zs)),file.path(OUT,'分析表格/a2_row_z_scores_unclipped.csv'))
csv(data.table(Module=rownames(raw),as.data.table(raw)),file.path(OUT,'分析表格/a2_module_gene_abundance_original_units.csv'))
csv(sm,file.path(OUT,'分析表格/a2_sample_display_order.csv'))
csv(data.table(Sample_ID=names(denominator),Selected_carbon_gene_pool=denominator),file.path(OUT,'分析表格/a2_relative_abundance_denominator.csv'))
ss<-copy(md);ss[,`:=`(Mean_relative_percent=means,SD_relative_percent=apply(relative,1,sd),Detection_rate=rowMeans(raw>0),
  n_cells_clipped=rowSums(abs(zs)>2.5))]
ss<-merge(ss,rbindlist(audit),by=c('Module','Family'),sort=FALSE);ss<-ss[match(md$Module,Module)]
csv(ss,file.path(OUT,'分析表格/a2_function_summary.csv'))
long<-as.data.table(as.table(relative));setnames(long,c('Module','Sample_ID','Relative_percent'))
long<-merge(long,sm[,.(Sample_ID,season,Ecosystem,Network,Plot_order)],by='Sample_ID')
long[,z_score:=as.numeric(zs[cbind(match(Module,rownames(zs)),match(Sample_ID,colnames(zs)))] )]
csv(long[order(Module,Plot_order)],file.path(OUT,'分析表格/a2_plot_data_long.csv'))
# Fixed panel order is biological, not clustered or selected to make patterns look stronger.
label_en<-c('Galactose utilization','Galacturonate utilization','Glucuronate utilization','Galactonate utilization',
 'Catechol ortho-cleavage','Catechol meta-cleavage','Salicylate transformation','Cinnamate transformation',
 'Leucine metabolism','Histidine metabolism','Lysine metabolism','Methionine metabolism',
 'Fatty-acid beta-oxidation','Very-long-chain FA oxidation','Acylglycerol degradation','Sphingosine metabolism')
label_cn<-c('半乳糖利用','半乳糖醛酸利用','葡萄糖醛酸利用','半乳糖酸利用',
 '邻苯二酚邻位开环','邻苯二酚间位开环','水杨酸转化','肉桂酸转化',
 '亮氨酸代谢','组氨酸代谢','赖氨酸代谢','甲硫氨酸代谢',
 '脂肪酸β氧化','超长链脂肪酸β氧化','酰基甘油分解','鞘氨醇代谢')
families_en<-c('Sugar carbon','Aromatic carbon','N-containing\ncarbon','Lipid carbon')
families_cn<-c('糖类碳加工','芳香族碳加工','含氮有机碳加工','脂类碳加工')
heatcols<-c('#FCFAF5','#FBE5BE','#F3BD68','#CB812B','#8B4C16')
saveRDS(list(raw=raw,relative_percent=relative,z_score=zs,z_display=z_display,samples=sm,modules=ss),file.path(OUT,'分析表格/a2_plot_inputs.rds'))
