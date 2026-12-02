# Fig S3 S5 Fig S13 | DOC/DOM group comparisons and regressions for Figure S13.
project_root <- Sys.getenv("HANJIANG_PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set HANJIANG_PROJECT_ROOT to a working copy of the source project.")
root <- file.path(project_root, "论文撰写/结果补充整合_2026-10-17/核验")
d <- read.csv(file.path(root,'分组分析输入.csv'), check.names=FALSE)
metrics <- setdiff(names(d),c('site','season','Group','Network'))
desc<-list(); tests<-list(); k<-0; j<-0
for (m in metrics) for(s in c('Spring','Autumn')) {
 x<-d[d$season==s,]
 for(g in c('SN','MN','LN')){
  v<-x[x$Group==g,m]; v<-v[is.finite(v)]; k<-k+1
  desc[[k]]<-data.frame(metric=m,season=s,group=g,n=length(v),mean=mean(v),sd=sd(v),median=median(v),q25=unname(quantile(v,.25)),q75=unname(quantile(v,.75)))
 }
 local<-list()
 for(pair in list(c('SN','MN'),c('SN','LN'),c('MN','LN'))) {
  a<-x[x$Group==pair[1],m];b<-x[x$Group==pair[2],m]
  w<-wilcox.test(a,b,exact=FALSE,correct=TRUE)
  local[[length(local)+1]]<-data.frame(metric=m,season=s,group1=pair[1],group2=pair[2],W=unname(w$statistic),p=w$p.value,median1=median(a),median2=median(b))
 }
 y<-do.call(rbind,local);y$q<-p.adjust(y$p,'BH');j<-j+1;tests[[j]]<-y
}
write.csv(do.call(rbind,desc),file.path(root,'Table_S15_分组描述统计.csv'),row.names=FALSE)
y<-do.call(rbind,tests);y$q_global156<-p.adjust(y$p,'BH');write.csv(y,file.path(root,'Table_S16_分组比较完整统计.csv'),row.names=FALSE)
t<-read.csv(file.path(root,'S13分析输入.csv'),check.names=FALSE)
out<-list()
for(m in setdiff(names(t),c('variable','season','Network'))) for(s in c('Spring','Autumn')) {
 x<-t[t$season==s,]; fit<-lm(x[[m]]~log1p(x$Network));ss<-summary(fit);ci<-confint(fit)[2,]
 out[[length(out)+1]]<-data.frame(metric=m,season=s,n=nrow(x),slope=coef(fit)[2],r2=ss$r.squared,p=coef(ss)[2,4],ci_low=ci[1],ci_high=ci[2])
}
o<-do.call(rbind,out);o$q_S13_18<-p.adjust(o$p,'BH')
# Four repeated main-figure traits retain their original q values in main text.
new<-!(o$metric %in% c('H.C_wa','T_PEAK','I_DEG','IOS'))
o$q_added10<-NA_real_;o$q_added10[new]<-p.adjust(o$p[new],'BH')
write.csv(o,file.path(root,'Table_S18_Fig_S13回归核验.csv'),row.names=FALSE)
print(y[y$q<.05,c('metric','season','group1','group2','median1','median2','p','q')],row.names=FALSE)
print(o,digits=5,row.names=FALSE)
