# Tables S1 S12 S46 | Numerical source for gradients, Spearman, label permutations, subnetworks, SEM and random-forest checks.
project_root <- Sys.getenv("HANJIANG_PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set HANJIANG_PROJECT_ROOT to a working copy of the source project.")
options(stringsAsFactors=FALSE, digits=15)
base <- file.path(project_root, "分析过程")
out <- file.path(project_root, "论文撰写/结果手稿_2026-10-14/统计核验")
read <- function(path) read.csv(file.path(base,path),check.names=FALSE,row.names=1)
save <- function(x,name) write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE,fileEncoding='UTF-8')
capture.output(sessionInfo(),file=file.path(out,'R运行环境.txt'))
div <- read('1沿河网的多样性/diversity.csv')
desc <- do.call(rbind,lapply(c('All','Spring','Autumn'),function(g){
 d<-if(g=='All')div else div[div$season==g,]
 do.call(rbind,lapply(names(d)[-c(1,2)],function(v){x<-d[[v]];data.frame(group=g,metric=v,n=sum(is.finite(x)),mean=mean(x),sd=sd(x),median=median(x),q25=quantile(x,.25),q75=quantile(x,.75),min=min(x),max=max(x))}))
}))
save(desc,'01_多样性描述统计')
lm_table <- function(d,id,metrics){
 do.call(rbind,lapply(unique(d$season),function(s){sub<-d[d$season==s,];x<-log1p(sub$Network)
  do.call(rbind,lapply(metrics,function(v){y<-sub[[v]];fit<-lm(y~x);sm<-summary(fit);ci<-confint(fit)[2,]
   X<-model.matrix(fit);bread<-solve(crossprod(X));hc3<-bread%*%crossprod(X*(residuals(fit)/(1-hatvalues(fit))))%*%bread
   robust_se<-sqrt(hc3[2,2]);robust_p<-2*pt(abs(coef(fit)[2]/robust_se),df.residual(fit),lower.tail=FALSE)
   data.frame(source=id,season=s,metric=v,n=nobs(fit),slope=coef(fit)[2],se=sm$coefficients[2,2],ci_low=ci[1],ci_high=ci[2],t=sm$coefficients[2,3],df=df.residual(fit),p=sm$coefficients[2,4],r2=sm$r.squared,adj_r2=sm$adj.r.squared,p_HC3=robust_p,shapiro_p=shapiro.test(residuals(fit))$p.value)
  }))
 }))
}
lmres<-lm_table(div,'diversity.csv',names(div)[-c(1,2)])
lmres$family<-ifelse(lmres$metric%in%c('S(Mol)','H(Mol)','FD(N/C)','FD(H/C)','DF(AImod)','DF(NOSC)'),'DOM_12','Biology_24')
lmres$q<-ave(lmres$p,lmres$family,FUN=function(x)p.adjust(x,'BH'))
save(lmres,'02_河网梯度回归')
trait<-read('1沿河网的多样性/分子性质沿河网的模式/最新1/trait-main.csv')
save(lm_table(trait,'trait-main.csv',names(trait)[-c(1,2)]),'03_平均性状回归')
cor_table<-function(x,y,family){
 stopifnot(setequal(rownames(x),rownames(y)));y<-y[rownames(x),,drop=FALSE]
 res<-do.call(rbind,lapply(names(x),function(a)do.call(rbind,lapply(names(y),function(b){
  z<-suppressWarnings(cor.test(x[[a]],y[[b]],method='spearman'))
  data.frame(family=family,predictor=a,response=b,n=sum(complete.cases(x[[a]],y[[b]])),rho=unname(z$estimate),S=unname(z$statistic),p=z$p.value)
 }))))
 res$q<-p.adjust(res$p,'BH')
 set.seed(20261014)
 B<-2000
 boots<-replicate(B,{i<-sample(seq_len(nrow(x)),replace=TRUE);as.vector(cor(x[i,,drop=FALSE],y[i,,drop=FALSE],method='spearman'))})
 # cor matrix is column-major; table above is predictor-major, so remap explicitly.
 ord<-unlist(lapply(seq_len(ncol(x)),function(j)j+(seq_len(ncol(y))-1)*ncol(x)))
 res$ci_low<-apply(boots[ord,,drop=FALSE],1,quantile,.025)
 res$ci_high<-apply(boots[ord,,drop=FALSE],1,quantile,.975)
 res
}
bio<-read('7相关性分析/2spearman相关性/biodiversity.csv')
chemo<-read('7相关性分析/2spearman相关性/chemo.csv')
save(cor_table(bio,chemo,'72_biology_DOM'),'04_类群与DOM相关')
net<-read('9层次分割和随机森林/相关性/network.csv')
save(cor_table(net,chemo,'84_global_network_DOM'),'05_全局子网络与DOM相关')
mant<-read.csv(file.path(base,'7相关性分析/3mantel分析/mantel_result.csv'),check.names=FALSE)
mant$q<-p.adjust(mant$p,'BH');save(mant,'06_保存Mantel结果及BH核验')
message('Descriptive, regression and correlation checks completed')

# Replicate the existing subgroup comparisons; do not infer independent replicate networks.
subnet<-read('8网络指标和网络绘图/Subnet-拓扑属性.csv')
metrics<-names(subnet)[2:17]
ndesc<-do.call(rbind,lapply(c('SN','MN','LN'),function(g){d<-subnet[subnet$group==g,]
 do.call(rbind,lapply(metrics,function(v){x<-d[[v]];data.frame(group=g,metric=v,n=length(x),mean=mean(x),sd=sd(x),median=median(x),q25=quantile(x,.25),q75=quantile(x,.75),min=min(x),max=max(x))}))
}))
save(ndesc,'07_分组子网络描述统计')
tests<-do.call(rbind,lapply(metrics,function(v){
 res<-do.call(rbind,lapply(list(c('MN','SN'),c('LN','SN'),c('LN','MN')),function(g){x<-subnet[subnet$group==g[1],v];y<-subnet[subnet$group==g[2],v];z<-suppressWarnings(wilcox.test(x,y));u<-unname(z$statistic)
 data.frame(metric=v,group1=g[1],group2=g[2],n1=length(x),n2=length(y),W=u,p=z$p.value,rank_biserial=2*u/(length(x)*length(y))-1,method=z$method)
 }))
 res$q<-p.adjust(res$p,'BH');res
}))
save(tests,'08_分组子网络Wilcoxon复算')

# Distance-decay slopes are descriptive; label-permutation Mantel replaces naive pairwise p.
ddr<-read('2距离衰减模式/ddr_dom.csv')
library(vegan)
ddrres<-do.call(rbind,lapply(unique(ddr$type),function(tax){
 do.call(rbind,lapply(unique(ddr$season),function(s){
  do.call(rbind,lapply(unique(ddr$p),function(axis){
   d<-ddr[ddr$type==tax & ddr$season==s & ddr$p==axis,];fit<-lm(I(1-bray)~dist,d);sm<-summary(fit);ci<-confint(fit)[2,]
   n<-(1+sqrt(1+8*nrow(d)))/2;stopifnot(n==round(n));a<-matrix(0,n,n);b<-a;a[lower.tri(a)]<-d$bray;b[lower.tri(b)]<-d$dist;a<-a+t(a);b<-b+t(b)
   set.seed(20261014);mt<-mantel(as.dist(a),as.dist(b),method='pearson',permutations=9999)
   data.frame(taxon=tax,season=s,axis=axis,n_samples=n,n_pairs=nrow(d),slope=coef(fit)[2],ci_low=ci[1],ci_high=ci[2],r2=sm$r.squared,p_naive_pairwise=sm$coefficients[2,4],mantel_r=unname(mt$statistic),p_mantel=mt$signif,permutations=9999)
  }))
 }))
}))
ddrres$q_mantel<-p.adjust(ddrres$p_mantel,'BH');save(ddrres,'09_距离衰减及9999次样本标签置换')
message('Subnetwork and distance-decay checks completed')

# Fit the original seven nlme component models without the missing piecewiseSEM package.
# Keep original outcome-derived composite construction; record its exploratory status.
library(nlme)
semout<-list();fitsout<-list();warningsout<-character()
for(dir in c('richness','shannon','HC','NC','AIMOD','NOSC')){
 code<-readLines(file.path(base,'10结构方程模型',dir,'piecewiseSEM.R'),warn=FALSE)
 end<-grep('^#SEM',code)[1]-1
 code<-code[seq_len(end)]
 code<-code[!grepl('^library\\(|^coefs\\(',code)]
 code<-sub('Rt<-read.csv\\(file.choose\\(\\),header = T,row.names = 1\\)',paste0('Rt<-read.csv("',file.path(base,'10结构方程模型',dir,'env.csv'),'",header=TRUE,row.names=1)'),code)
 env<-new.env(parent=globalenv())
 capture.output(withCallingHandlers(eval(parse(text=code),envir=env),warning=function(w){warningsout<<-c(warningsout,paste(dir,conditionMessage(w)));invokeRestart('muffleWarning')}),file=file.path(out,paste0('SEM_',dir,'_原始组件复算.txt')))
 fitsout[[dir]]<-env$microbe.list1
 tab<-do.call(rbind,lapply(env$microbe.list1,function(f){
  y<-all.vars(formula(f))[1];tt<-summary(f)$tTable;d<-f$data
  do.call(rbind,lapply(setdiff(rownames(tt),'(Intercept)'),function(x){
   st<-tt[x,'Value']*sd(d[[x]])/sd(d[[y]]);se<-tt[x,'Std.Error']*sd(d[[x]])/sd(d[[y]]);df<-tt[x,'DF']
   data.frame(model=dir,response=y,predictor=x,n=nobs(f),estimate=tt[x,'Value'],se=tt[x,'Std.Error'],df=df,t=tt[x,'t-value'],p=tt[x,'p-value'],beta=st,beta_ci_low=st-qt(.975,df)*se,beta_ci_high=st+qt(.975,df)*se)
  }))
 }))
 semout[[dir]]<-tab
 message('SEM components checked: ',dir)
}
save(do.call(rbind,semout),'10_SEM组件路径精确复算')
saveRDS(fitsout,file.path(out,'SEM组件复算.rds'))
writeLines(warningsout,file.path(out,'SEM组件警告.txt'))

# Reproduce seeded train/test split and RF prediction only; saved permuted importance is separate.
library(randomForest)
rfresults<-list()
for(name in c('richness','diversity','HC','NC','AImod','NOSC')){
 d<-read(file.path('9层次分割和随机森林/随机森林',paste0(name,'.csv')))
 names(d)<-make.names(names(d)) # Match the original read.csv(check.names=TRUE) behavior.
 set.seed(123);ix<-sample(seq_len(nrow(d)),nrow(d)*.3);model<-randomForest(reformulate(names(d)[-1],names(d)[1]),data=d[-ix,],ntree=500,importance=TRUE)
 pred<-predict(model,newdata=d[ix,]);truth<-d[ix,1]
 rfresults[[name]]<-data.frame(response=names(d)[1],n_train=nrow(d)-length(ix),n_test=length(ix),ntree=500,seed=123,test_R2=1-sum((truth-pred)^2)/sum((truth-mean(truth))^2),test_RMSE=sqrt(mean((truth-pred)^2)),test_MAE=mean(abs(truth-pred)),final_OOB_R2=tail(model$rsq,1),mean_over_trees_OOB_R2=mean(model$rsq))
}
save(do.call(rbind,rfresults),'11_RF固定种子留出集预测核验')
message('All numerical checks completed')
