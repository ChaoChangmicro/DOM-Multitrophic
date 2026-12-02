# Fig S32 | Read-depth exclusion and field sensitivity analysis.
project_root <- Sys.getenv("HANJIANG_PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set HANJIANG_PROJECT_ROOT to a working copy of the source project.")
library(ggplot2)
B<-project_root;O<-file.path(B,'论文撰写/ISME_正文附件查缺补漏_2026-10-30');D<-file.path(O,'new_data')
x<-read.csv(file.path(B,'分析过程/1沿河网的多样性/diversity.csv'),check.names=FALSE);x$Network<-log1p(x$Network);print(names(x))
dg<-read.csv(file.path(D,'Table_S49_rarefaction_diagnostics.csv'));groups<-c('Archaea','Bacteria','Fungi','Algae','Protozoa','Invertebrate');display<-c('Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates')
dom<-tail(names(x),6);print(dom);out<-list();grad<-list()
for(g in 1:6)for(b in c('S','H')){pred<-paste0(b,'(',groups[g],')');keep<-!x$site%in%dg$Sample[dg$Group==display[g]&!dg$Depth_supported]
 for(m in dom)for(mode in c('Original','Depth_QC')){v<-x[if(mode=='Depth_QC')keep else rep(TRUE,nrow(x)),];ct<-cor.test(v[[pred]],v[[m]],method='spearman',exact=FALSE);out[[length(out)+1]]<-data.frame(Group=display[g],Biological_metric=pred,DOM_metric=m,Analysis=mode,n=nrow(v),rho=unname(ct$estimate),p_raw=ct$p.value)}
 for(se in c('Spring','Autumn'))for(mode in c('Original','Depth_QC')){v<-x[x$season==se & if(mode=='Depth_QC')keep else TRUE,];fit<-lm(v[[pred]]~v$Network);su<-summary(fit);grad[[length(grad)+1]]<-data.frame(Group=display[g],Biological_metric=pred,Season=se,Analysis=mode,n=nrow(v),slope=coef(fit)[2],R2=su$r.squared,p_raw=coef(su)[2,4])}}
o<-do.call(rbind,out);o$p_BH<-ave(o$p_raw,o$Analysis,FUN=function(p)p.adjust(p,'BH'));write.csv(o,file.path(D,'Table_S56_biodiversity_DOM_depth_QC.csv'),row.names=FALSE)
g<-do.call(rbind,grad);g$p_BH<-ave(g$p_raw,g$Analysis,FUN=function(p)p.adjust(p,'BH'));write.csv(g,file.path(D,'Table_S57_biodiversity_gradients_depth_QC.csv'),row.names=FALSE)
p<-merge(o[o$Analysis=='Original',],o[o$Analysis=='Depth_QC',],by=c('Group','Biological_metric','DOM_metric'),suffixes=c('_original','_QC'));p$Group<-factor(p$Group,display);p$Type<-ifelse(substr(p$Biological_metric,1,1)=='S','Richness','Shannon')
pl<-ggplot(p,aes(rho_original,rho_QC,colour=Type,shape=Type))+geom_abline(slope=1,intercept=0,linetype=2,colour='grey55')+geom_point(size=2)+facet_wrap(~Group,ncol=3)+coord_equal()+scale_colour_manual(values=c(Richness='#E69F00',Shannon='#009E73'))+labs(x='Original Spearman correlation',y='Correlation after depth QC',colour=NULL,shape=NULL)+theme_bw(base_family='Helvetica',base_size=10)+theme(panel.grid=element_blank(),strip.background=element_rect(fill='#E8ECEF'),legend.position='top')
ggsave(file.path(O,'figures/Fig_S32.pdf'),pl,width=8,height=5.3,device=pdf);ggsave(file.path(O,'figures/Fig_S32.png'),pl,width=8,height=5.3,dpi=300,device=ragg::agg_png)
print(aggregate(p_BH<.05~Analysis,o,sum));print(aggregate(p_BH<.05~Analysis,g,sum));print(p[(p$p_BH_original<.05) != (p$p_BH_QC<.05),c(1:3,7,8,12,13)])
