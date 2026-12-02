# Fig S27 S28 S30 S31 | Tables S49, S51, S53–S54 and supplementary graphics.
project_root <- Sys.getenv("HANJIANG_PROJECT_ROOT")
if (!nzchar(project_root)) stop("Set HANJIANG_PROJECT_ROOT to a working copy of the source project.")
library(ggplot2);library(patchwork)
B<-project_root
O<-file.path(B,'论文撰写/ISME_正文附件查缺补漏_2026-10-30');D<-file.path(O,'new_data');F<-file.path(O,'figures')
cols<-c(Spring='#E69F00',Autumn='#009E73',Recalcitrant='#E69F00',Labile='#009E73')
theme_set(theme_bw(base_size=10,base_family='Helvetica')+theme(panel.grid=element_blank(),strip.background=element_rect(fill='#E8ECEF',colour='#555555'),strip.text=element_text(colour='black'),legend.position='top',legend.title=element_blank(),plot.tag=element_text(face='bold',size=12)))
saveplot<-function(p,n,w,h){ggsave(file.path(F,paste0('Fig_S',n,'.pdf')),p,width=w,height=h,device=grDevices::pdf);ggsave(file.path(F,paste0('Fig_S',n,'.png')),p,width=w,height=h,dpi=300,device=ragg::agg_png)}
meta<-read.csv(file.path(B,'分析过程/1沿河网的多样性/diversity.csv'),check.names=FALSE)
groups<-c('Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates');files<-c('archaea_filter','bacteria_filter','fungi','algae','protozoa','invertebrate_filter');depths<-c(2708,33827,756,10508,19004,986)
if(!file.exists(file.path(D,'S27_rarefaction_curve_coordinates.csv'))){
curves<-list();diag<-list();ii<-1
for(g in seq_along(groups)){
 x<-read.csv(file.path(B,'分析过程/4SAD',paste0(files[g],'.csv')),row.names=1,check.names=FALSE)
 stopifnot(all(meta$site %in% names(x)))
 for(j in seq_len(nrow(meta))){z<-x[[meta$site[j]]];z<-z[z>0];stopifnot(all(z==floor(z)));N<-sum(z);freq<-table(z);a<-as.numeric(names(freq));f<-as.numeric(freq);dep<-depths[g]
 grid<-sort(unique(c(0,round(seq(1,N,length.out=55)),if(N>=dep)dep else N)))
 es<-function(n)sum(f*(-expm1(lchoose(N-a,n)-lchoose(N,n))))
 v<-vapply(grid,es,numeric(1));curves[[ii]]<-data.frame(Group=groups[g],Sample=meta$site[j],Season=meta$season[j],Reads=grid,Expected_richness=v)
 diag[[ii]]<-data.frame(Group=groups[g],Sample=meta$site[j],Season=meta$season[j],Available_reads=N,Observed_ASVs=length(z),Recorded_rarefaction_depth=dep,Depth_supported=N>=dep,Expected_richness_at_depth=if(N>=dep)es(dep) else NA,Observed_taxa_fraction_at_depth=if(N>=dep)es(dep)/length(z) else NA,Singleton_count=sum(z==1),Goods_coverage_available=1-sum(z==1)/N)
 ii<-ii+1
 };rm(x);gc();cat(groups[g],'done\n')
}
cv<-do.call(rbind,curves);dg<-do.call(rbind,diag);cv$Group<-factor(cv$Group,groups);dg$Group<-factor(dg$Group,groups)
write.csv(cv,file.path(D,'S27_rarefaction_curve_coordinates.csv'),row.names=FALSE);write.csv(dg,file.path(D,'Table_S49_rarefaction_diagnostics.csv'),row.names=FALSE)
} else {cv<-read.csv(file.path(D,'S27_rarefaction_curve_coordinates.csv'));dg<-read.csv(file.path(D,'Table_S49_rarefaction_diagnostics.csv'));cv$Group<-factor(cv$Group,groups);dg$Group<-factor(dg$Group,groups)}
cv$Season<-factor(cv$Season,c('Spring','Autumn'))
refs<-data.frame(Group=factor(groups,groups),Depth=depths,Lab=paste('Recorded depth =',format(depths,big.mark=',')))
p<-ggplot(cv,aes(Reads,Expected_richness,group=Sample,colour=Season))+geom_line(alpha=.25,linewidth=.25)+geom_vline(data=refs,aes(xintercept=Depth),inherit.aes=FALSE,linetype=2,colour='#444444',linewidth=.4)+facet_wrap(~Group,scales='free',ncol=3)+scale_colour_manual(values=cols)+scale_x_continuous(labels=function(x)format(x,big.mark=',',scientific=FALSE))+labs(x='Subsampled reads',y='Expected ASV richness')+geom_text(data=refs,aes(x=Inf,y=Inf,label=Lab),inherit.aes=FALSE,hjust=1.05,vjust=1.3,size=2.6)
p<-p+guides(colour=guide_legend(override.aes=list(alpha=1,linewidth=1)))
saveplot(p,27,9,5.6)
# Six-dimensional DOM diversity correlations: same 132 paired samples, separated by season.
print(names(meta))
mnames<-tail(names(meta),6);cat('DOM columns:',mnames,'\n')
# Select by known field names rather than positional assumptions.
mnames<-c('Mol_Richness','Mol_Shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')
x<-read.csv(file.path(B,'论文撰写/网络_DOM与功能基因_三图整合_2026-10-27/data/06_analysis_input_132.csv'),check.names=FALSE)
print(names(x))
if(!all(mnames %in% names(x)))stop('DOM metric names need mapping')
lab<-c('Richness','Shannon','RaoQ(H/C)','RaoQ(N/C)','RaoQ(AImod)','RaoQ(NOSC)');cc<-list()
for(se in c('Spring','Autumn'))for(i in 1:6)for(j in 1:6){v<-x[x$season==se,];ct<-if(i==j)NULL else cor.test(v[[mnames[i]]],v[[mnames[j]]],method='spearman',exact=FALSE);cc[[length(cc)+1]]<-data.frame(Season=se,Metric_x=lab[i],Metric_y=lab[j],rho=if(i==j)1 else unname(ct$estimate),p_raw=if(i==j)NA else ct$p.value,n=nrow(v))}
cc<-do.call(rbind,cc);write.csv(cc,file.path(D,'Table_S51_DOM_metric_correlations.csv'),row.names=FALSE)
cc$Season<-factor(cc$Season,c('Spring','Autumn'));cc$Metric_x<-factor(cc$Metric_x,lab);cc$Metric_y<-factor(cc$Metric_y,rev(lab))
p<-ggplot(cc,aes(Metric_x,Metric_y,fill=rho))+geom_tile(colour='white')+geom_text(aes(label=sprintf('%.2f',rho)),size=3)+scale_fill_gradient2(low='#D6604D',mid='white',high='#4393C3',limits=c(-1,1),name='Spearman r')+facet_wrap(~Season,nrow=1)+coord_equal()+labs(x=NULL,y=NULL)+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position='right')
saveplot(p,28,9,4.5)
# Incubation trajectories, one observed profile at each endpoint.
z<-read.csv(file.path(B,'wenlin/室内实验补充证据_2026-10-27/data/DOM_metrics.csv'),check.names=FALSE);write.csv(z[,setdiff(names(z),'sheet')],file.path(D,'Table_S53_incubation_DOM_metrics.csv'),row.names=FALSE)
z<-z[z$filter=='as_provided',];long<-do.call(rbind,lapply(seq_along(c('n_formulas','shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')),function(i){nm<-c('n_formulas','shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')[i];data.frame(Treatment=z$group,Day=z$day,Value=z[[nm]],Metric=lab[i])}))
long$Class<-ifelse(long$Treatment %in%c('A','B','C'),'Recalcitrant','Labile');long$Metric<-factor(long$Metric,lab);long$Class<-factor(long$Class,c('Recalcitrant','Labile'))
p<-ggplot(long,aes(Day,Value,group=Treatment,colour=Class,shape=Class))+geom_line(linewidth=.6,alpha=.75)+geom_point(size=2)+ggrepel::geom_text_repel(data=long[long$Day==28,],aes(label=Treatment),nudge_x=2,direction='y',hjust=0,size=3,seed=17,box.padding=.22,min.segment.length=0,segment.size=.2,max.overlaps=Inf,show.legend=FALSE)+facet_wrap(~Metric,scales='free_y',ncol=3)+scale_colour_manual(values=cols)+scale_shape_manual(values=c(Recalcitrant=16,Labile=17))+scale_x_continuous(breaks=c(0,28),limits=c(-1,34))+labs(x='Incubation time (d)',y='Observed DOM diversity')
saveplot(p,30,9,5.5)
# Analytical window sensitivity for the same twelve profiles; no duplicated inferential sample size.
zs<-read.csv(file.path(B,'wenlin/室内实验补充证据_2026-10-27/data/DOM_metrics.csv'));print(unique(zs$filter))
if(length(unique(zs$filter))>1){a<-zs[zs$filter=='as_provided',];bb<-zs[zs$filter!='as_provided',];mm<-merge(a,bb,by=c('group','day'),suffixes=c('_all','_window'));ll<-do.call(rbind,lapply(1:6,function(i){nm<-c('n_formulas','shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')[i];data.frame(Treatment=mm$group,Day=mm$day,Metric=lab[i],As_provided=mm[[paste0(nm,'_all')]],Window_filtered=mm[[paste0(nm,'_window')]])}));ll$Class<-ifelse(ll$Treatment %in%c('A','B','C'),'Recalcitrant','Labile');ll$Metric<-factor(ll$Metric,lab);ll$Class<-factor(ll$Class,c('Recalcitrant','Labile'));write.csv(ll,file.path(D,'Table_S54_DOM_window_sensitivity.csv'),row.names=FALSE)
p<-ggplot(ll,aes(As_provided,Window_filtered,colour=Class,shape=factor(Day)))+geom_abline(slope=1,intercept=0,linetype=2,colour='grey50')+geom_point(size=2)+facet_wrap(~Metric,scales='free',ncol=3)+scale_colour_manual(values=cols)+labs(x='As-provided profile',y='Profile after documented quality screens',shape='Day')+theme(legend.position='top');saveplot(p,31,9,5.5)}
