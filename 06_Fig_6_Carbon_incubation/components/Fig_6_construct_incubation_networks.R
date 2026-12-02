# Fig 6 | Derive taxon diversity, composition and sample networks.
args<-commandArgs(FALSE); OUT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'..'))
suppressPackageStartupMessages({library(data.table);library(vegan);library(igraph)})
D<-file.path(OUT,'data'); wr<-function(x,n)fwrite(x,file.path(D,n),na='NA')
rdmat<-function(n){z<-fread(file.path(D,n));rn<-z[[1]];m<-as.matrix(z[,-1]);rownames(m)<-rn;m}
guilds<-c('Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates'); groups<-LETTERS[1:6]
raw<-rdmat('Species_abundance_all.csv'); counts<-rdmat('Species_gene_counts.csv'); support<-rdmat('Species_detected_gene_support.csv')
meta<-fread(file.path(D,'Species_classification_audit.csv')); meta<-meta[match(rownames(raw),Species)]
sm<-fread(file.path(D,'Sample_manifest.csv')); ss<-sm$sample; ep<-which(sm$treatment!='Origin'); og<-which(sm$treatment=='Origin')
stopifnot(identical(colnames(raw),ss),length(ep)==17)
allmasks<-list(as_annotated=matrix(TRUE,nrow(raw),ncol(raw)),gene_support_3=support>=3)
clean<-list(); alpha<-list(); profiles<-list(); ords<-list(); ord_diag<-list()
for(policy in names(allmasks)){
 z<-raw*allmasks[[policy]];keep<-meta$Guild%in%guilds;z[!keep,]<-0
 for(guild in guilds){
  ii<-which(meta$Guild==guild);x<-z[ii,,drop=FALSE];p<-sweep(x,2,colSums(x),'/');p[!is.finite(p)]<-0
  x[p<0.0005]<-0;z[ii,]<-x
  for(j in seq_along(ss)){
   v<-x[,j];n<-sum(v>0);h<-if(sum(v)>0)vegan::diversity(v,index='shannon')else NA_real_
   alpha[[length(alpha)+1]]<-data.table(policy,sample=ss[j],treatment=sm$treatment[j],guild,Richness=n,Shannon=h,total_annotation_abundance=sum(v))
  }
  if(nrow(x)>0 && all(colSums(x)>0)){
   p<-sweep(x,2,colSums(x),'/'); profiles[[paste(policy,guild,sep='|')]]<-p
   dis<-vegdist(t(p),method='bray'); pc<-cmdscale(dis,k=2,eig=TRUE)
   ords[[length(ords)+1]]<-data.table(policy,guild,sample=ss,treatment=sm$treatment,PCoA1=pc$points[,1],PCoA2=pc$points[,2])
   ord_diag[[length(ord_diag)+1]]<-data.table(policy,guild,PCoA1_percent=100*pc$eig[1]/sum(pc$eig[pc$eig>0]),PCoA2_percent=100*pc$eig[2]/sum(pc$eig[pc$eig>0]),negative_eigen_fraction=sum(abs(pc$eig[pc$eig<0]))/sum(abs(pc$eig)))
  }
 }
 clean[[policy]]<-z
}
alpha<-rbindlist(alpha); wr(alpha,'Alpha_sample_metrics.csv');wr(rbindlist(ords),'Guild_PCoA.csv');wr(rbindlist(ord_diag),'Guild_PCoA_diagnostics.csv')
wr(alpha[,.(Richness_mean=mean(Richness),Richness_SD=sd(Richness),Shannon_mean=mean(Shannon),Shannon_SD=sd(Shannon),n=.N),by=.(policy,treatment,guild)],'Alpha_treatment_summary.csv')
wr(data.table(Species=rownames(raw),Guild=meta$Guild,clean$as_annotated),'Species_abundance_filtered.csv')

message('Building pooled endpoint mother networks')
makecor<-function(x,partial=FALSE,gr=NULL){
 ranks<-apply(t(x),2,rank,ties.method='average');df<-nrow(ranks)-2
 if(partial){ranks<-qr.resid(qr(model.matrix(~factor(gr))),ranks);df<-nrow(ranks)-length(unique(gr))-1}
 r<-cor(ranks);diag(r)<-0;r[!is.finite(r)]<-0
 pp<-2*pt(-abs(r)*sqrt(df/pmax(1e-15,1-r^2)),df=df);diag(pp)<-1
 ij<-which(upper.tri(r),arr.ind=TRUE); q<-matrix(1,nrow(r),ncol(r));q[ij]<-p.adjust(pp[ij],'BH');q<-pmin(q,t(q));list(r=r,p=pp,q=q,df=df)
}
variants<-list();audit<-list();edge_tables<-list();nstat<-list()
for(policy in names(clean)){
 z<-clean[[policy]];rel<-sweep(z,2,colSums(raw),'/')
 eligible<-rowSums(counts[,ep,drop=FALSE]*(z[,ep,drop=FALSE]>0))>=1000 & rowSums(z[,ep,drop=FALSE]>0)>=5 & apply(rel[,ep,drop=FALSE],1,sd)>0 & meta$Guild%in%guilds
 ni<-which(eligible);x<-rel[ni,ep,drop=FALSE];message(policy,': ',length(ni),' candidate nodes')
 stopifnot(length(ni)>2)
 ordinary<-makecor(x);adjusted<-makecor(x,TRUE,sm$treatment[ep])
 specs<-list(paper_threshold=list(co=ordinary,mask=abs(ordinary$r)>=.6 & ordinary$p<=.05),BH_threshold=list(co=ordinary,mask=abs(ordinary$r)>=.6 & ordinary$q<=.05),treatment_adjusted_BH=list(co=adjusted,mask=abs(adjusted$r)>=.6 & adjusted$q<=.05))
 for(vn in names(specs)){
  vv<-specs[[vn]];m<-vv$mask;diag(m)<-FALSE;ind<-which(upper.tri(m)&m,arr.ind=TRUE)
  nd<-data.table(name=rownames(x),guild=meta$Guild[ni]);ed<-data.table(from=rownames(x)[ind[,1]],to=rownames(x)[ind[,2]],rho=vv$co$r[ind],p=vv$co$p[ind],q=vv$co$q[ind])
  g<-graph_from_data_frame(ed,directed=FALSE,vertices=nd);g<-delete_vertices(g,which(degree(g)==0))
  variants[[paste(policy,vn,sep='|')]]<-g
  ed[,`:=`(guild_from=nd$guild[match(from,nd$name)],guild_to=nd$guild[match(to,nd$name)])]
  ed[,same_six_group:=guild_from==guild_to]
  edge_tables[[paste(policy,vn,sep='|')]]<-ed
  wr(ed,paste0('Network_edges_',policy,'_',vn,'.csv.gz'))
  audit[[length(audit)+1]]<-data.table(policy,variant=vn,n_samples=17,n_candidates=length(ni),n_nodes=vcount(g),n_edges=ecount(g),cross_six=sum(!ed$same_six_group),within_six=sum(ed$same_six_group),n_guilds=length(unique(V(g)$guild)))
  for(j in seq_along(ss)){
   present<-rownames(z)[z[,j]>0];sg<-induced_subgraph(g,vids=which(V(g)$name%in%present));nn<-vcount(sg);ee<-ecount(sg)
   bt<-if(nn>=3)centr_betw(sg,directed=FALSE,normalized=TRUE)$centralization else NA_real_
   dg<-if(nn>=3)centr_degree(sg,mode='all',normalized=TRUE)$centralization else NA_real_
   mod<-if(ee>0)modularity(cluster_fast_greedy(sg,weights=NA))else NA_real_
   ends<-as_edgelist(sg,names=TRUE);sgg<-setNames(V(sg)$guild,V(sg)$name)
   a<-sgg[ends[,1]];b<-sgg[ends[,2]];w<-a==b
   pos<-E(sg)$rho>0;cross_potential<-(nn^2-sum(table(V(sg)$guild)^2))/2
   nstat[[length(nstat)+1]]<-data.table(policy,variant=vn,sample=ss[j],treatment=sm$treatment[j],Node_num=nn,Edge_num=ee,AvgK=if(nn>0)2*ee/nn else NA_real_,AvgCC=if(nn>2)transitivity(sg,type='global')else NA_real_,Graph_density=if(nn>1)edge_density(sg,loops=FALSE)else NA_real_,betweenness_centralization=bt,degree_centralization=dg,Modularity=mod,Overall_WTAs=sum(w),Negative_WTAs=sum(w&!pos),Positive_WTAs=sum(w&pos),Overall_CTAs=sum(!w),Negative_CTAs=sum(!w&!pos),Positive_CTAs=sum(!w&pos),CTA_density=if(cross_potential>0)sum(!w)/cross_potential else NA_real_,average_path_length=if(ee>0)mean_distance(sg,directed=FALSE,unconnected=TRUE,weights=NA)else NA_real_,diameter=if(ee>0)diameter(sg,directed=FALSE,unconnected=TRUE,weights=NA)else NA_real_)
  }
 }
 # Leave-one-treatment-out graph checks on a fixed candidate universe.
 base<-specs$paper_threshold$mask; total<-0*base; tested<-0*base; signok<-0*base
 for(drop in groups){
  jj<-which(sm$treatment[ep]!=drop); cc<-makecor(x[,jj,drop=FALSE]); valid<-outer(apply(x[,jj,drop=FALSE],1,sd)>0,apply(x[,jj,drop=FALSE],1,sd)>0,'&')
  hit<-abs(cc$r)>=.6 & cc$p<=.05 & valid;total<-total+hit;tested<-tested+valid;signok<-signok+(hit & sign(cc$r)==sign(ordinary$r))
 }
 ind<-which(upper.tri(base)&base,arr.ind=TRUE)
 wr(data.table(from=rownames(x)[ind[,1]],to=rownames(x)[ind[,2]],n_LOTO_eligible=tested[ind],n_LOTO_retained=total[ind],n_LOTO_same_sign_retained=signok[ind]),paste0('Network_leave_one_treatment_out_',policy,'.csv.gz'))
}
nst<-rbindlist(nstat);wr(nst,'Network_sample_metrics.csv');wr(rbindlist(audit),'Network_audit.csv');saveRDS(variants,file.path(OUT,'reproducibility/networks.rds'))

# Exact enumeration of 6! treatment-label permutations. These are exploratory
# exchangeability tests; six different substrates cannot provide a controlled effect.
permute_all<-function(v){if(length(v)==1)return(matrix(v,nrow=1));do.call(rbind,lapply(seq_along(v),function(i)cbind(v[i],permute_all(v[-i]))))}
perms<-permute_all(1:6);stopifnot(nrow(perms)==720)
dom<-fread(file.path(OUT,'../室内实验补充证据_2026-10-27/data/DOM_changes.csv'));dom<-dom[filter=='as_provided'];responses<-c('n_formulas','shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')
ys<-lapply(c('delta','final'),function(mode)sapply(responses,function(r)dom[metric==r][match(groups,group)][[mode]]));names(ys)<-c('delta','endpoint')
rho_stats<-function(x,y){
 if(any(!is.finite(x))||any(!is.finite(y))||sd(x)==0||sd(y)==0)return(list(estimate=NA_real_,p=NA_real_,loo_min=NA_real_,loo_max=NA_real_))
 rx<-rank(x);ry<-rank(y);r<-cor(rx,ry);null<-apply(perms,1,function(ii)cor(rx,ry[ii]));loo<-sapply(1:6,function(i)if(sd(x[-i])>0&&sd(y[-i])>0)cor(x[-i],y[-i],method='spearman')else NA_real_)
 list(estimate=r,p=mean(abs(null)>=abs(r)-1e-10),loo_min=min(loo,na.rm=TRUE),loo_max=max(loo,na.rm=TRUE))
}
ars<-list();nrs<-list();crs<-list();distrows<-list()
for(policy in names(clean)){
 for(guild in guilds){
  pol0<-policy;gu0<-guild
  ax<-alpha[policy==pol0 & guild==gu0 & treatment!='Origin',.(Richness=mean(Richness),Shannon=mean(Shannon)),by=treatment][match(groups,treatment)]
  for(am in c('Richness','Shannon'))for(mode in names(ys))for(r in responses){
   st<-rho_stats(ax[[am]],ys[[mode]][,r]);ars[[length(ars)+1]]<-cbind(data.table(policy,guild,metric=am,response_mode=mode,response=r,n_treatments=6),as.data.table(st))
  }
  pp<-profiles[[paste(policy,guild,sep='|')]]
  if(!is.null(pp)){
   cent<-sapply(groups,function(g)rowMeans(pp[,sm$treatment==g,drop=FALSE]));di<-as.matrix(vegdist(t(cent),'bray'));mask<-upper.tri(di);v<-di[mask]
   distrows[[length(distrows)+1]]<-data.table(policy,guild,treatment_1=rownames(di)[row(di)[mask]],treatment_2=colnames(di)[col(di)[mask]],Bray_Curtis=v)
  }
  for(mode in names(ys))for(r in responses){
   rr<-pv<-NA_real_
   if(!is.null(pp)){
    yy<-as.matrix(dist(ys[[mode]][,r]));if(sd(v)>0&&sd(yy[mask])>0){rr<-cor(v,yy[mask]);nn<-apply(perms,1,function(ii)cor(v,yy[ii,ii][mask]));pv<-mean(abs(nn)>=abs(rr)-1e-10)}
   }
   crs[[length(crs)+1]]<-data.table(policy,guild,response_mode=mode,response=r,n_treatments=6,estimate=rr,p=pv)
  }
 }
}
network_metrics<-setdiff(names(nst),c('policy','variant','sample','treatment'))
for(pol in unique(nst$policy))for(vn in unique(nst$variant)){
 nm<-nst[policy==pol & variant==vn & treatment!='Origin',lapply(.SD,mean),by=treatment,.SDcols=network_metrics][match(groups,treatment)]
 for(m in network_metrics)for(mode in names(ys))for(r in responses){st<-rho_stats(nm[[m]],ys[[mode]][,r]);nrs[[length(nrs)+1]]<-cbind(data.table(policy=pol,variant=vn,metric=m,response_mode=mode,response=r,n_treatments=6),as.data.table(st))}
}
ar<-rbindlist(ars);ar[,q:=p.adjust(p,'BH',n=72),by=.(policy,response_mode)]
cr<-rbindlist(crs);cr[,q:=p.adjust(p,'BH',n=36),by=.(policy,response_mode)]
nr<-rbindlist(nrs);primary_net<-c('Node_num','Edge_num','AvgK','AvgCC','Graph_density','betweenness_centralization','degree_centralization','Modularity','Overall_WTAs','Negative_WTAs','Positive_WTAs','Overall_CTAs','Negative_CTAs','Positive_CTAs')
nr[,primary_family:=metric%in%primary_net];nr[,q:=p.adjust(p,'BH',n=if(primary_family[1])84 else .N),by=.(policy,variant,response_mode,primary_family)]
wr(ar,'Alpha_DOM_associations.csv');wr(cr,'Community_DOM_Mantel.csv');wr(nr,'Network_DOM_associations.csv');wr(rbindlist(distrows),'Community_treatment_distances.csv')
wr(nst[treatment!='Origin',lapply(.SD,mean),by=.(policy,variant,treatment),.SDcols=network_metrics],'Network_treatment_means.csv')
capture.output(sessionInfo(),file=file.path(OUT,'reproducibility/R_sessionInfo.txt'))
message('Analysis complete')
print(rbindlist(audit));print(ar[policy=='as_annotated' & response_mode=='delta',.(tests=.N,valid=sum(is.finite(p)),min_p=min(p,na.rm=TRUE),min_q=min(q,na.rm=TRUE))]);print(cr[policy=='as_annotated' & response_mode=='delta',.(tests=.N,valid=sum(is.finite(p)),min_p=min(p,na.rm=TRUE),min_q=min(q,na.rm=TRUE))]);print(nr[policy=='as_annotated' & response_mode=='delta' & primary_family==TRUE,.(tests=.N,min_p=min(p,na.rm=TRUE),min_q=min(q,na.rm=TRUE)),by=variant])
