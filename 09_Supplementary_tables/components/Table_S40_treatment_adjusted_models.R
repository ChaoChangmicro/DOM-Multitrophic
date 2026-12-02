# Table S40 | Within-treatment associations and sensitivity checks.
args<-commandArgs(FALSE);OUT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'..'));D<-file.path(OUT,'data')
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
s<-fread(file.path(D,'03_sample_analysis_input.csv'));t<-fread(file.path(D,'04_treatment_analysis_input.csv'))
traits<-c('Delta_RaoQ_HC','Delta_RaoQ_NC','Delta_RaoQ_AImod','Delta_RaoQ_NOSC')
allDOM<-c('Delta_n_formulas','Delta_shannon',traits)
network<-c('Node_num','Edge_num','AvgK','AvgCC','Graph_density','betweenness_centralization','degree_centralization','Modularity','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs','CTA_density','Positive_CTA_density')
mods<-fread(file.path(D,'Carbon_module_definition_audit.csv'))$Module
rows<-list();points<-list();curves<-list();i<-0L
permall<-function(v){if(length(v)==1)return(matrix(v,nrow=1));do.call(rbind,lapply(seq_along(v),function(j)cbind(v[j],permall(v[-j]))))}
block_indices<-function(g){
 blocks<-split(seq_along(g),g);bp<-lapply(blocks,permall);comb<-expand.grid(lapply(bp,function(b)seq_len(nrow(b))))
 out<-matrix(rep(seq_along(g),each=nrow(comb)),nrow=nrow(comb))
 for(j in seq_along(bp))out[,blocks[[j]]]<-bp[[j]][comb[[j]],,drop=FALSE]
 out
}
fit<-function(data,predictor,response,category,family,adjust=FALSE,primary=FALSE){
 d<-copy(data[carbon_class==category]);x<-d[[predictor]];y<-d[[response]]
 if(grepl('^M[0-9]',response))y<-sqrt(y)
 if(grepl('^M[0-9]',predictor))x<-sqrt(x)
 if(predictor=='Overall_CTAs')x<-x/1000
 if(adjust){
   x<-resid(lm(x~factor(d$treatment)));y<-resid(lm(y~factor(d$treatment)))
 }
 if(sd(x)<1e-12 || sd(y)<1e-12)return(invisible(NULL))
 if(adjust){x<-as.numeric(scale(x));y<-as.numeric(scale(y))}
 dd<-data.frame(x,y,treatment=d$treatment);ff<-if(adjust)lm(y~x+factor(treatment),dd)else lm(y~x,dd)
 co<-summary(ff)$coefficients;df<-df.residual(ff);b<-co['x','Estimate'];se<-co['x','Std. Error'];ci<-b+c(-1,1)*qt(.975,df)*se
 i<<-i+1L;id<-sprintf('Fit_%04d',i);rho<-cor(x,y)
 perm_p<-NA_real_;nperm<-NA_integer_
 if(adjust){
   pi<-block_indices(d$treatment);null<-apply(pi,1,function(ii)cor(x,y[ii]));perm_p<-mean(abs(null)>=abs(rho)-1e-10);nperm<-nrow(pi)
 }
 rows[[i]]<<-data.table(Fit_ID=id,Family=family,Primary=primary,Carbon_class=category,Predictor=predictor,Response=response,n=nrow(d),Residual_df=df,Adjusted_for_treatment=adjust,Intercept=coef(ff)[1],Slope=b,SE=se,CI_low=ci[1],CI_high=ci[2],Pearson_r=rho,R2=rho^2,P_raw=co['x','Pr(>|t|)'],P_block_permutation=perm_p,Permutation_count=nperm,n_nonzero_within_treatment_x=if(adjust)sum(abs(x)>1e-8)else NA_integer_)
 if(primary || (predictor=='Positive_CTA_density'&&response%in%traits&&family=='Network_DOM')){
   points[[length(points)+1]]<<-data.table(Fit_ID=id,Carbon_class=category,treatment=d$treatment,Sample=if('sample'%in%names(d))d$sample else d$treatment,X=x,Y=y)
   xx<-seq(min(x),max(x),length.out=80);bb<-coef(lm(y~x,dd));yy<-bb[1]+bb['x']*xx
   # Nominal fitted-mean CI uses the residual degrees of freedom of the actual model.
   semean<-sqrt(sum(resid(ff)^2)/df*(1/length(x)+(xx-mean(x))^2/sum((x-mean(x))^2)))
   curves[[length(curves)+1]]<<-data.table(Fit_ID=id,X=xx,Fitted=yy,Lower=yy-qt(.975,df)*semean,Upper=yy+qt(.975,df)*semean)
 }
}
for(category in c('Recalcitrant','Labile')){
 for(pred in network)for(resp in allDOM)fit(t,pred,resp,category,'Network_DOM',primary=pred=='Overall_CTAs'&&resp%in%traits)
 for(pred in network)for(resp in c('Carbon_KO_Shannon',mods))fit(s,pred,resp,category,'Network_function',adjust=TRUE,primary=pred=='Overall_CTAs'&&resp=='Carbon_KO_Shannon')
 for(pred in c('Carbon_KO_Shannon',mods))for(resp in allDOM)fit(t,pred,resp,category,'Function_DOM',primary=pred=='Carbon_KO_Shannon'&&resp%in%traits)
}
r<-rbindlist(rows);stopifnot(sum(r$Primary)==18)
r[,Q_primary:=NA_real_];r[Primary==TRUE,Q_primary:=p.adjust(P_raw,'BH')]
# Exploratory supplement families include both carbon-source categories.
r[,Q_screen:=p.adjust(P_raw,'BH'),by=Family]
r[,Q_block_screen:=NA_real_];r[Adjusted_for_treatment==TRUE,Q_block_screen:=p.adjust(P_block_permutation,'BH')]
r[,P_sensitivity:=ifelse(Adjusted_for_treatment,P_block_permutation,P_raw)]
r[,Q_primary_sensitivity:=NA_real_];r[Primary==TRUE,Q_primary_sensitivity:=p.adjust(P_sensitivity,'BH')]
fwrite(r,file.path(D,'05_all_regressions.csv'),na='NA');fwrite(r[Primary==TRUE],file.path(D,'06_primary_18_tests.csv'),na='NA')
fwrite(rbindlist(points),file.path(D,'07_plot_points.csv'));fwrite(rbindlist(curves),file.path(D,'08_fitted_curves.csv'))
interaction<-list()
for(pred in c('Overall_CTAs','Positive_CTA_density'))for(resp in traits){
 d<-copy(t);d$x<-as.numeric(scale(d[[pred]]));d$y<-as.numeric(scale(d[[resp]]));d$class<-factor(d$carbon_class,levels=c('Recalcitrant','Labile'))
 f<-lm(y~x*class,d);co<-coef(summary(f));term<-'x:classLabile'
 interaction[[length(interaction)+1]]<-data.table(Predictor=pred,Response=resp,n=6,Residual_df=df.residual(f),Interaction=co[term,1],SE=co[term,2],P_raw=co[term,4])
}
inter<-rbindlist(interaction);inter[,Q_BH:=p.adjust(P_raw,'BH')];fwrite(inter,file.path(D,'09_exploratory_slope_interactions.csv'))
capture.output(sessionInfo(),file=file.path(OUT,'code/R_sessionInfo.txt'))
print(r[Primary==TRUE,.(Family,Carbon_class,Response,n,Residual_df,Slope,R2,P_raw,Q_primary)])
