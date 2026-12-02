# Fig 5 | Supporting functions used by shared field analyses.
zsafe<-function(x) {if(!is.finite(sd(x))||sd(x)<1e-12)return(rep(0,length(x)));as.numeric(scale(x))}
prepare_covariates<-function(d) {
  d<-copy(d)
  d[,`:=`(z_lnCDDU=zsafe(log1p(Network)),z_pH=zsafe(pH),z_TN=zsafe(log1p(TN)),z_TP=zsafe(log1p(TP)),z_Temp=zsafe(Temp),
    z_nodes=zsafe(log1p(nodes_num)),z_gene=zsafe(log1p(Carbon_gene_richness)),z_KO=zsafe(Carbon_KO_richness),
    z_abundance=zsafe(log1p(Carbon_gene_abundance)),z_Lon=zsafe(Lon),z_Lat=zsafe(Lat))]
  d
}
BASE_COV<-c('season','z_lnCDDU','z_pH','z_TN','z_TP','z_Temp')
fit_effect<-function(d,x,y,extra=character(),tag='Primary',cluster='Station_ID') {
  cov<-unique(c(BASE_COV,extra));req<-unique(c(x,y,cov,'Station_ID',cluster,'Lon','Lat','Sample_ID'))
  ds<-copy(d[complete.cases(d[,..req])]);ds<-prepare_covariates(ds)
  cov<-cov[vapply(cov,function(k)uniqueN(ds[[k]])>1,logical(1))]
  ds[,`:=`(zx=zsafe(get(x)),zy=zsafe(get(y)))]
  empty<-data.table(Response=y,Predictor=x,Model=tag,n=nrow(ds),n_stations=uniqueN(ds$Station_ID),
    beta=NA_real_,CI_low=NA_real_,CI_high=NA_real_,p_raw=NA_real_,R2=NA_real_,Adjusted_R2=NA_real_,Delta_R2=NA_real_,
    status='Not estimable: constant predictor or response',SE_type='Cluster robust HC1',Cluster_variable=cluster,n_clusters=uniqueN(ds[[cluster]]),
    n_nonmodal=if(nrow(ds))nrow(ds)-max(table(ds[[x]])) else 0L)
  if(nrow(ds)<25||sd(ds[[x]])<1e-12||sd(ds[[y]])<1e-12)return(list(result=empty,data=ds,model=NULL))
  if(empty$n_nonmodal<5L) {
    empty[,status:='Not inferred: fewer than five non-modal predictor observations']
    return(list(result=empty,data=ds,model=NULL))
  }
  formula<-reformulate(c('zx',cov),'zy');fit<-lm(formula,ds)
  if(anyNA(coef(fit))) {
    empty[,status:='Not estimable: rank-deficient model'];return(list(result=empty,data=ds,model=NULL))
  }
  if(uniqueN(ds[[cluster]])>=20) {
    v<-sandwich::vcovCL(fit,cluster=ds[[cluster]],type='HC1');df<-uniqueN(ds[[cluster]])-1
  } else {v<-sandwich::vcovHC(fit,type='HC3');df<-df.residual(fit)}
  se<-sqrt(diag(v));be<-coef(fit);crit<-qt(.975,df);pv<-2*pt(abs(be/se),df,lower.tail=FALSE)
  ct<-data.table(Term=names(be),beta=unname(be),SE=se,CI_low=be-crit*se,CI_high=be+crit*se,p_raw=pv,
    Response=y,Predictor=x,Model=tag,n=nrow(ds),df_reference=df)
  reduced<-lm(reformulate(cov,'zy'),ds);su<-summary(fit)
  rr<-copy(empty);rr[,`:=`(beta=be['zx'],CI_low=be['zx']-crit*se['zx'],CI_high=be['zx']+crit*se['zx'],p_raw=pv['zx'],
    R2=su$r.squared,Adjusted_R2=su$adj.r.squared,Delta_R2=su$r.squared-summary(reduced)$r.squared,status='Estimated')]
  ds[,`:=`(fitted=as.numeric(fitted(fit)),residual=as.numeric(residuals(fit)),Cook_D=as.numeric(cooks.distance(fit)))]
  # Conditional predictions retain original x and y units. All continuous covariates are fixed at their sample means.
  grid<-rbindlist(lapply(levels(droplevels(ds$season)),function(sea) {
    xx<-ds[season==sea,zx];data.table(zx=seq(min(xx),max(xx),length.out=100),season=sea)
  }))
  for(k in setdiff(cov,'season'))grid[,(k):=0]
  if('season'%in%cov)grid[,season:=factor(season,levels=levels(ds$season))]
  mm<-model.matrix(delete.response(terms(fit)),grid);mm<-mm[,names(be),drop=FALSE]
  pred<-as.numeric(mm%*%be);prse<-sqrt(pmax(0,rowSums((mm%*%v)*mm)))
  grid[,`:=`(x=zx*sd(ds[[x]])+mean(ds[[x]]),y=pred*sd(ds[[y]])+mean(ds[[y]]),
    low=(pred-crit*prse)*sd(ds[[y]])+mean(ds[[y]]),high=(pred+crit*prse)*sd(ds[[y]])+mean(ds[[y]]))]
  mx<-model.matrix(fit)[,-1,drop=FALSE]
  vif<-vapply(seq_len(ncol(mx)),function(j){if(ncol(mx)<2)return(1);1/(1-summary(lm(mx[,j]~mx[,-j,drop=FALSE]))$r.squared)},numeric(1))
  vs<-data.table(Term=colnames(mx),VIF=vif,Response=y,Predictor=x,Model=tag)
  dg<-data.table(Response=y,Predictor=x,Model=tag,n=nrow(ds),Residual_Shapiro_p=shapiro.test(residuals(fit))$p.value,
    Breusch_Pagan_p=lmtest::bptest(fit)$p.value,Max_Cook_D=max(cooks.distance(fit)),Max_VIF=max(vif),Residual_Moran_I=NA_real_,Residual_Moran_p=NA_real_)
  ag<-ds[,.(residual=mean(residual)),by=.(Lon,Lat)]
  if(nrow(ag)>10&&!anyDuplicated(ag[,.(Lon,Lat)])) {
    try({nb<-spdep::knn2nb(spdep::knearneigh(as.matrix(ag[,.(Lon,Lat)]),k=5,longlat=TRUE),sym=TRUE)
      mi<-spdep::moran.test(ag$residual,spdep::nb2listw(nb,style='W'),alternative='two.sided')
      dg[,`:=`(Residual_Moran_I=unname(mi$estimate[1]),Residual_Moran_p=mi$p.value)]},silent=TRUE)
  }
  list(result=rr,coefficients=ct,data=ds,model=fit,prediction=grid,diagnostics=dg,vif=vs)
}
effect_plot<-function(fit,x,y,xlab,ylab,annotation_p=NULL) {
  p<-ggplot(fit$data,aes(x=.data[[x]],y=.data[[y]],colour=season))+
    geom_point(size=1.6,alpha=.72)+scale_colour_manual(values=SEASON_COL)+scale_fill_manual(values=SEASON_COL)+
    labs(x=xlab,y=ylab,colour=NULL,fill=NULL)+theme_paper()
  if(!is.null(fit$model)) {
    p<-p+geom_ribbon(data=fit$prediction,aes(x=x,ymin=low,ymax=high,fill=season),inherit.aes=FALSE,alpha=.09)+
      geom_line(data=fit$prediction,aes(x=x,y=y,colour=season),inherit.aes=FALSE,linewidth=.65)
    r<-fit$result;pv<-if(is.null(annotation_p))r$p_raw else annotation_p
    text<-sprintf('Adjusted beta = %.2f\np%s = %s',r$beta,if(is.null(annotation_p))'' else ' (BH)',
      if(is.na(pv))'NA' else if(pv>=.001)sprintf('%.3f',pv) else format.pval(pv,digits=3,eps=.0001))
  }else{text<-'Index constant or insufficiently replicated'}
  p+annotate('label',x=-Inf,y=Inf,label=text,hjust=-.02,vjust=1.05,size=2.7,colour='#333333',fill='white',
    linewidth=0,label.padding=unit(.08,'lines'),alpha=.92)
}
write_models<-function(fits,dir,prefix) {
  rr<-rbindlist(lapply(fits,`[[`,'result'),fill=TRUE);csv(rr,file.path(dir,'分析表格',paste0(prefix,'_models.csv')))
  cc<-rbindlist(lapply(fits,`[[`,'coefficients'),fill=TRUE);if(nrow(cc))csv(cc,file.path(dir,'分析表格',paste0(prefix,'_all_coefficients.csv')))
  dd<-rbindlist(lapply(fits,`[[`,'diagnostics'),fill=TRUE);if(nrow(dd))csv(dd,file.path(dir,'模型诊断',paste0(prefix,'_diagnostics.csv')))
  vv<-rbindlist(lapply(fits,`[[`,'vif'),fill=TRUE);if(nrow(vv))csv(vv,file.path(dir,'模型诊断',paste0(prefix,'_VIF.csv')))
  res<-rbindlist(lapply(fits,function(f) {if(is.null(f$model))return(NULL);f$data[,.(Sample_ID,Station_ID,season,fitted,residual,Cook_D)][,`:=`(Response=f$result$Response,Predictor=f$result$Predictor,Model=f$result$Model)]}),fill=TRUE)
  if(nrow(res))csv(res,file.path(dir,'模型诊断',paste0(prefix,'_residuals.csv')))
  pdf(file.path(dir,'模型诊断',paste0(prefix,'_residual_plots.pdf')),width=7,height=6)
  for(f in fits)if(!is.null(f$model)) {
    par(mfrow=c(2,2));plot(f$model,which=c(1,2,3,5),main=paste(f$result$Model,f$result$Response))
  };dev.off()
  saveRDS(fits,file.path(dir,'分析表格',paste0(prefix,'_fitted_objects.rds')))
  invisible(rr)
}
