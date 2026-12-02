# Fig. 5 and Figs. S17–S19. Draw the field figures from the source analysis objects.
# Run with Rscript Fig_5_Fig_S17_S18_S19_plot.R [output_directory].
suppressPackageStartupMessages({library(data.table); library(grid); library(ggplot2)})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
here <- dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE))); package_dir <- dirname(here)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) > 1) stop("Supply a single output directory")
out <- if (length(args)) args[1] else file.path(package_dir,"results","figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
open_pdf <- function(stem,width,height) {
    dest <- file.path(out, paste0(stem, ".pdf"))
    if (Sys.info()[["sysname"]] == "Darwin" && capabilities("aqua")) {
        grDevices::quartz(type="pdf", file=dest, width=width, height=height, family="Arial")
    } else {
        grDevices::cairo_pdf(dest, width=width, height=height, family="Arial")
    }
}
q <- readRDS(file.path(package_dir, "inputs", "field_association_plot.rds"))
qa <- readRDS(file.path(package_dir, "inputs", "field_gene_profile_plot.rds"))
stopifnot(nrow(q$input)==132, nrow(q$all)==168, nrow(q$edges)==73,
          all(q$edges$P_raw<.10), identical(q$modules$Module, qa$modules$Module))
A <- new.env(parent=globalenv())
sys.source(file.path(here, "components/Fig_5a_profile_graphics.R"), envir=A)
A$sm<-copy(qa$samples);A$md<-copy(qa$modules);A$z<-qa$z_score;A$zd<-qa$z_display
A$seasonal<-sapply(c('Spring','Autumn'),function(s)rowMeans(qa$z_score[,qa$samples$season==s,drop=FALSE]))
A$SEASON_COL<-c(Spring='#E69F00',Autumn='#009E73')
family_col<-c('Sugar carbon'='#8DD3C7','Aromatic carbon'='#80B1D3',
 'N-containing carbon'='#FDB462','Lipid carbon'='#BEBADA')
A$family_col<-family_col;A$font_scale<-.72
A$fam_cn<-c('糖类碳','芳香族碳','含氮有机碳','脂类碳')
body(A$draw_profile)<-A$walk(body(A$draw_profile),'a')
bio<-copy(q$bio);md<-copy(q$modules);dom<-copy(q$dom)
positions<-function(g,top=.820,bottom=.180,gap=.65){
 n<-length(g);gr<-cumsum(c(0,as.integer(g[-1]!=g[-n])))
 z<-seq_len(n)-1+gap*gr;top-z/max(z)*(top-bottom)
}
bio[,y:=positions(Taxon)];md[,y:=positions(Family)]
dom[,y:=c(.780,.690,.550,.440,.330,.220)]
le<-merge(q$bio_results[Displayed==TRUE],bio[,.(Predictor,y0=y)],by='Predictor',sort=FALSE)
le<-merge(le,dom[,.(Response,y1=y)],by='Response',sort=FALSE)
re<-merge(q$gene_results[Displayed==TRUE],md[,.(Predictor=Module,y1=y)],by='Predictor',sort=FALSE)
re<-merge(re,dom[,.(Response,y0=y)],by='Response',sort=FALSE)
pos<-'#018A67';neg<-'#F3A332'
taxon_col<-c(Archaea='#8DD3C7',Bacteria='#80B1D3',Fungi='#FDB462',Algae='#B3DE69',Protozoa='#BEBADA',Invertebrates='#FB8072')
family_cn<-c('Sugar carbon'='糖类碳','Aromatic carbon'='芳香族碳','N-containing carbon'='含氮有机碳','Lipid carbon'='脂类碳')
dom_col<-c('Molecular diversity'='#D9D9D9','Molecular trait diversity'='#8DD3C7')
maxrho<-max(abs(c(le$Rho,re$Rho)))

draw_b<-function(lang='en',font='Arial',panel_letter=TRUE){
 cn<-lang=='cn';pushViewport(viewport(gp=gpar(fontfamily=font,col='black')))
 tx<-function(s,x,y,size=7.2,just='centre',rot=0,bold=FALSE,col='black')
  grid.text(s,x,y,just=just,rot=rot,gp=gpar(fontfamily=font,fontsize=size,fontface=if(bold)'bold' else 'plain',col=col))
 ln<-function(x0,y0,x1,y1,col='#888888',lwd=.45)grid.segments(x0,y0,x1,y1,gp=gpar(col=col,lwd=lwd))
 node<-function(x,y,fill,col='#555555')grid.points(x,y,pch=21,size=unit(1.7,'mm'),gp=gpar(fill=fill,col=col,lwd=.45))
 if(panel_letter)tx('(b)',.012,.966,11,just='left',bold=TRUE)
 tx(if(cn)'生物类群与碳加工基因的DOM关联' else 'DOM associations with biological diversity and carbon-processing genes',
  .060,.966,8.5,just='left',bold=TRUE)
 tx(if(cn)'生物α多样性' else 'Biological diversity',.124,.910,8,bold=TRUE)
 tx(if(cn)'DOM化学多样性' else 'DOM chemical diversity',.449,.910,8,bold=TRUE)
 tx(if(cn)'碳加工相关基因' else 'Carbon-processing genes',.826,.910,8,bold=TRUE)
 tx(if(cn)'两季合并Spearman相关；原始p < 0.10；132份水样' else 'Pooled Spearman correlations; unadjusted p < 0.10; n = 132',.50,.867,7,col='#444444')
 xl<-.175;xdl<-.360;xdr<-.539;xg<-.720
 edge<-function(x0,y0,x1,y1,r){d<-(x1-x0)*.43;grid.bezier(x=c(x0,x0+d,x1-d,x1),y=c(y0,y0,y1,y1),
  gp=gpar(col=adjustcolor(if(r>0)pos else neg,alpha.f=.52),lwd=.30+1.50*abs(r)/maxrho,lty='solid'))}
 for(i in order(abs(le$Rho)))edge(xl,le$y0[i],xdl,le$y1[i],le$Rho[i])
 for(i in order(abs(re$Rho)))edge(xdr,re$y0[i],xg,re$y1[i],re$Rho[i])
 for(t in unique(bio$Taxon)){
  z<-bio[Taxon==t];yt<-max(z$y)+.030;yb<-min(z$y)-.030
  grid.rect(.070,(yt+yb)/2,.024,yt-yb,gp=gpar(fill=taxon_col[t],col=NA))
  tx(if(cn)z$Taxon_CN[1] else t,.070,(yt+yb)/2,if(t=='Invertebrates')5.8 else 6.3,rot=90)
 }
 for(i in seq_len(nrow(bio))){z<-bio[i];linked<-z$Predictor%in%le$Predictor
  tx(if(cn)z$Metric_CN else z$Metric,.095,z$y,6.9,just='left',col=if(linked)'#191919' else '#8A8A8A')
  node(xl,z$y,if(linked)taxon_col[z$Taxon] else 'white',if(linked)'#555555' else '#AAAAAA')}
 # Compact DOM box: its right edge is reduced from .560 to .529.
 # Label width is measured and asserted at the final 180 mm figure width.
 for(i in seq_len(nrow(dom))){z<-dom[i];bl<-z$Response%in%le$Response;gr<-z$Response%in%re$Response
  grid.rect(.4495,z$y,.159,.047,gp=gpar(fill='white',col='#D5D5D5',lwd=.45))
  ln(xdl,z$y,.370,z$y);ln(.529,z$y,xdr,z$y)
  node(xdl,z$y,if(bl)dom_col[z$Group] else 'white',if(bl)'#555555' else '#AAAAAA')
  node(xdr,z$y,if(gr)dom_col[z$Group] else 'white',if(gr)'#555555' else '#AAAAAA')
  tx(if(cn)z$Label_CN else z$Label,.402,z$y,7.0,just='left')}
 for(g in unique(dom$Group)){
  z<-dom[Group==g];yt<-max(z$y)+.026;yb<-min(z$y)-.026
  grid.rect(.380,(yt+yb)/2,.020,yt-yb,gp=gpar(fill=dom_col[g],col=NA))
  ll<-if(cn){if(g=='Molecular diversity')'分子多样性' else '性状多样性'} else
   if(g=='Molecular diversity')'Molecular diversity' else 'Trait diversity'
  tx(ll,.380,(yt+yb)/2,6.0,rot=90)}
 for(g in unique(md$Family)){
  z<-md[Family==g];yt<-max(z$y)+.022;yb<-min(z$y)-.022
  grid.rect(.742,(yt+yb)/2,.018,yt-yb,gp=gpar(fill=family_col[g],col=NA))
  tx(if(cn)family_cn[g] else g,.742,(yt+yb)/2,6.2,rot=90)}
 for(i in seq_len(nrow(md))){z<-md[i];linked<-z$Module%in%re$Predictor
  node(xg,z$y,if(linked)family_col[z$Family] else 'white',if(linked)'#555555' else '#AAAAAA')
  tx(if(cn)z$Label_CN else z$Label,.763,z$y,7.0,just='left',col=if(linked)'#191919' else '#8A8A8A')}
 ln(.10,.097,.135,.097,pos,1.4);tx(if(cn)'正相关' else 'Positive',.144,.097,7,just='left')
 ln(.28,.097,.315,.097,neg,1.4);tx(if(cn)'负相关' else 'Negative',.324,.097,7,just='left')
 tx(if(cn)'线宽：|ρ|' else 'Line width: |rho|',.51,.097,7,just='left')
 tx(if(cn)'40条生物关联；33条基因关联' else '40 biological links; 33 gene links',.82,.097,6.8)
 tx(if(cn)'探索性总体共变；不作BH、季节或环境调整；空心节点表示无展示关联' else
  'Exploratory covariation; no BH, seasonal or environmental adjustment; open nodes have no displayed links.',
  .50,.047,6.4,col='#555555')
 popViewport()
}

W<-7.1;HA<-3.90;HB<-5.25;GAP<-.04;H<-HA+HB+GAP
draw_main<-function(lang='en'){
 grid.newpage();grid.rect(gp=gpar(fill='white',col=NA));font<-if(lang=='cn')'final_cn' else 'Arial'
 pushViewport(viewport(x=0,y=1,width=1,height=HA/H,just=c('left','top'),clip='off'))
 A$draw_profile(lang,font);popViewport()
 pushViewport(viewport(x=0,y=HB/H,width=1,height=HB/H,just=c('left','top'),clip='off'))
 draw_b(lang,font);popViewport()
}
open_pdf("Fig_5", W, H)
draw_main("en")
dev.off()
adjusted <- fread(file.path(package_dir, "inputs", "field_covariate_models.csv"))
theme_pub<-theme_bw(base_size=8,base_family='Arial')+
 theme(panel.grid=element_blank(),axis.text=element_text(colour='black'),
 strip.background=element_rect(fill='#F3F3F3',colour='#BBBBBB'),strip.text=element_text(face='bold'),
 plot.title=element_text(size=9,face='bold'),legend.title=element_text(size=8),plot.margin=margin(6,8,6,6))
saveplot <- function(p,stem,w,h) {
  open_pdf(stem,w,h)
  print(p)
  dev.off()
}
seasonplot<-function(side){
 s<-copy(q$seasonal[Side==side]);dict<-if(side=='Biology_DOM')bio[,.(Predictor,Label=paste(Taxon,Metric))] else md[,.(Predictor=Module,Label)]
 s<-merge(s,dict,by='Predictor');s<-merge(s,dom[,.(Response,DOM=Label)],by='Response')
 s[,Label:=factor(Label,levels=rev(dict$Label))];s[,DOM:=factor(DOM,levels=dom$Label)]
 s[,Season:=factor(Season,levels=c('Spring','Autumn'))];s[,Mark:=ifelse(P_raw<.10,'*','')]
 ggplot(s,aes(DOM,Label,fill=Rho))+geom_tile(colour='white',linewidth=.3)+
  geom_text(aes(label=Mark),size=3.1)+facet_wrap(~Season,nrow=1)+
  scale_fill_gradient2(low=neg,mid='white',high=pos,midpoint=0,limits=c(-.75,.75),oob=scales::squish,name='Spearman rho')+
  labs(x=NULL,y=NULL,title=if(side=='Biology_DOM')'(a) Biological diversity and DOM' else '(b) Carbon-processing genes and DOM')+
  theme_pub+theme(axis.text.x=element_text(angle=42,hjust=1,size=6.8),axis.text.y=element_text(size=7.0),legend.position='right')
}
# Figure S17: both matrices share a colour scale. Draw with grid so patchwork is optional.
open_pdf("Fig_S17",7.1,9.4)
grid.newpage()
pushViewport(viewport(layout=grid.layout(2,1,heights=unit(c(12,16),"null"))))
print(seasonplot("Biology_DOM"),vp=viewport(layout.pos.row=1,layout.pos.col=1))
print(seasonplot("Genes_DOM"),vp=viewport(layout.pos.row=2,layout.pos.col=1))
popViewport()
dev.off()

f<-copy(q$gene_results[Displayed==TRUE]);f[,Function_label:=factor(Function,levels=rev(md$Label))]
f[,DOM:=factor(DOM,levels=dom$Label)]
station_plot<-ggplot(f,aes(Rho,Function_label,colour=Direction))+
 geom_vline(xintercept=0,linetype='dashed',colour='#888888',linewidth=.3)+
 geom_errorbar(aes(xmin=Cluster_CI95_low,xmax=Cluster_CI95_high),orientation='y',width=.20,linewidth=.45)+
 geom_point(size=1.8)+facet_wrap(~DOM,ncol=2,scales='free_y')+
 scale_colour_manual(values=c(Positive=pos,Negative=neg))+
 scale_x_continuous(limits=c(-.5,.5),breaks=c(-.4,0,.4))+
 labs(x='Pooled Spearman rho and station-cluster bootstrap 95% interval',y=NULL,colour=NULL)+
 theme_pub+theme(legend.position='bottom',axis.text.y=element_text(size=6.7))
saveplot(station_plot,'Fig_S18',7.1,8.2)

ad<-copy(adjusted);ad[,Direction:=ifelse(Beta>0,'Positive','Negative')]
ct<-ad[P_raw<.10,.(N=.N),by=.(Stage,Response,Direction)]
ct<-merge(CJ(Stage=unique(ad$Stage),Response=dom$Response,Direction=c('Positive','Negative')),ct,all.x=TRUE)
ct[is.na(N),N:=0L];ct<-merge(ct,dom[,.(Response,DOM=Label)],by='Response')
ct[,DOM:=factor(DOM,levels=rev(dom$Label))]
ct[,Stage:=factor(Stage,levels=c('Season_station','Season_river_station','Full_environment_station'),
 labels=c('Season + station','Season + river size + station','Season + river size + water quality + station'))]
adjustment_plot<-ggplot(ct,aes(N,DOM,fill=Direction))+geom_col(width=.62)+
 facet_wrap(~Stage,ncol=1)+scale_fill_manual(values=c(Positive=pos,Negative=neg))+
 scale_x_continuous(breaks=0:12)+labs(x='Number of gene associations at unadjusted p < 0.10',y=NULL,fill=NULL)+
 theme_pub+theme(legend.position='bottom')
saveplot(adjustment_plot,'Fig_S19',7.1,7.2)
