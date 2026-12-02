# Fig 2b | Independent 9,999-permutation check for composition using the original matrices.
project_root <- Sys.getenv("HANJIANG_PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set HANJIANG_PROJECT_ROOT to a working copy of the source project.")
library(vegan)
base <- file.path(project_root, "分析过程/7相关性分析/3mantel分析")
out <- file.path(project_root, "论文撰写/结果手稿_2026-10-14/统计核验")
ch<-read.csv(file.path(base,'chemo1.csv'),row.names=1,check.names=FALSE)
res<-list();k<-1
for(tax in c('archaea','bacteria','fungi','algae','protozoa','invertebrate')){
 x<-read.csv(file.path(base,paste0(tax,'-combo.csv')),row.names=1,check.names=FALSE)
 stopifnot(all(names(ch)%in%names(x)));x<-x[,names(ch),drop=FALSE]
 d<-vegdist(t(x),method='bray')
 for(v in rownames(ch)){
  set.seed(20261014)
  z<-mantel(d,dist(as.numeric(ch[v,])),permutations=9999,method='pearson')
  res[[k]]<-data.frame(taxon=tax,response=v,n=ncol(ch),taxa=nrow(x),r=unname(z$statistic),p=z$signif,permutations=9999,seed=20261014);k<-k+1
 }
}
tab<-do.call(rbind,res);tab$q<-p.adjust(tab$p,'BH')
write.csv(tab,file.path(out,'12_群落组成Mantel9999次复核.csv'),row.names=FALSE)
print(tab[tab$q<.05,]);cat('Saved correlation statistics verified separately; permutation p are new seeded estimates.\n')
