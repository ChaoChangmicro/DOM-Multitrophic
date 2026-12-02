# Fig 5 | Derive carbon-processing functional profiles.
args<-commandArgs(trailingOnly=FALSE)
ROOT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'../..'))
source(file.path(ROOT,'00_共享预处理与功能定义/R代码/config.R'))
sink(file.path(SHARED,'02_metrics.log'),split=TRUE)
q<-readRDS(file.path(CACHE,'selected_gene_inputs.rds'))
sm<-q$samples; mat<-q$abundance; tax<-q$taxonomy; gm<-q$map
stopifnot(identical(tax$GeneID,rownames(mat)))
md<-q$modules; kos<-rd(file.path(TAB,'03_fixed_KO_universe.csv'))$KO
logmsg('Computing functional matrices and conservative within-guild logical blocks')
koarr<-array(0,c(length(kos),length(TAX_GROUPS),nrow(sm)),dimnames=list(KO=kos,Guild=TAX_GROUPS,Sample_ID=sm$Sample_ID))
cam<-gm[Type=='CAZy']; cam[,Class:=sub('[0-9].*','',Function)]
caarr<-array(0,c(4,length(TAX_GROUPS),nrow(sm)),dimnames=list(Class=c('GH','PL','CE','AA'),Guild=TAX_GROUPS,Sample_ID=sm$Sample_ID))
ka<-gm[Type=='KO'];ka<-unique(ka[,.(GeneID,Function)])
for(g in TAX_GROUPS) {
  gids<-tax[Guild==g,GeneID]; kg<-ka[GeneID %chin% gids]
  if(nrow(kg)) {
    ii<-match(kg$GeneID,rownames(mat));kk<-!is.na(ii);kg<-kg[kk];ii<-ii[kk]
    sums<-rowsum(mat[ii,,drop=FALSE],kg$Function,reorder=FALSE)
    koarr[match(rownames(sums),kos),g,]<-sums
  }
  cg<-unique(cam[GeneID %chin% gids,.(GeneID,Class)])
  if(nrow(cg)) {
    ii<-match(cg$GeneID,rownames(mat));kk<-!is.na(ii);cg<-cg[kk];ii<-ii[kk]
    sums<-rowsum(mat[ii,,drop=FALSE],cg$Class,reorder=FALSE)
    caarr[rownames(sums),g,]<-sums
  }
}
saveRDS(koarr,file.path(CACHE,'KO_guild_sample.rds'));saveRDS(caarr,file.path(CACHE,'CAZy_class_guild_sample.rds'))
klong<-as.data.table(as.table(koarr));setnames(klong,'N','Abundance')
csv(klong,file.path(TAB,'10_KO_guild_sample_abundance.csv.gz'))
csv(as.data.table(as.table(caarr)),file.path(TAB,'11_CAZy_class_guild_sample_abundance.csv.gz'))
modko<-rbindlist(lapply(seq_len(nrow(md$modules)),function(i) {
  x<-md$modules[i];ks<-unique(unlist(regmatches(x$Definition,gregexpr('K[0-9]{5}',x$Definition))))
  data.table(Module=x$Module,Family=x$Family,KO=ks)
}))
contrib<-merge(klong,modko,by='KO',allow.cartesian=TRUE)[,.(Abundance=sum(Abundance)),by=.(Module,Family,Guild,Sample_ID)]
contrib[,Contribution:=if(sum(Abundance)>0)Abundance/sum(Abundance) else NA_real_,by=.(Module,Sample_ID)]
contrib[,season:=sm$season[match(Sample_ID,sm$Sample_ID)]]
csv(contrib,file.path(TAB,'12_module_guild_sample_contribution.csv.gz'))
blockout<-list(); modout<-list(); count<-0L
for(s in seq_len(nrow(sm))) {
  for(m in seq_len(nrow(md$modules))) {
    bs<-md$blocks[Module==md$modules$Module[m]]
    presence<-koarr[,GUILDS,s]>0
    b<-vapply(bs$Expression,function(x)eval_logic(parse_logic(x),presence),logical(length(GUILDS)))
    if(is.null(dim(b)))b<-matrix(b,nrow=length(GUILDS))
    rownames(b)<-GUILDS;colnames(b)<-as.character(seq_len(ncol(b)))
    # Each logical block must be supported WITHIN a guild; complexes are never assembled across guilds.
    coverage<-rowMeans(b); joint<-mean(colSums(b)>0); best<-max(coverage)
    gain<-joint-best;stopifnot(gain>=-1e-12,gain<=1)
    count<-count+1L
    modout[[count]]<-data.table(Sample_ID=sm$Sample_ID[s],Module=md$modules$Module[m],Family=md$modules$Family[m],
      n_blocks=ncol(b),Union_coverage=joint,Best_single_guild_coverage=best,Gain=if(ncol(b)>1)gain else NA_real_,
      Best_guild=paste(GUILDS[abs(coverage-best)<1e-10],collapse=';'))
    a<-as.data.table(as.table(b));setnames(a,c('Guild','Block','Detected'));a[,Block:=as.integer(Block)]
    a[,`:=`(Sample_ID=sm$Sample_ID[s],Module=md$modules$Module[m])];blockout[[count]]<-a
  }
}
modout<-rbindlist(modout);blockout<-rbindlist(blockout)
csv(blockout,file.path(TAB,'13_sample_guild_logical_block_presence.csv.gz'))
csv(modout,file.path(TAB,'14_sample_module_complementarity.csv'))
fam<-modout[!is.na(Gain),.(Gain=mean(Gain),Union_coverage=mean(Union_coverage),Best_coverage=mean(Best_single_guild_coverage)),by=.(Sample_ID,Family)]
csv(fam,file.path(TAB,'15_sample_family_complementarity.csv'))
overall<-fam[,.(Complementarity_gain=mean(Gain),Mean_union_coverage=mean(Union_coverage)),by=Sample_ID]
sat<-modout[,.(n_samples=.N,n_distinct_gain=uniqueN(Gain[!is.na(Gain)]),n_positive_gain=sum(Gain>1e-12,na.rm=TRUE),
  mean_gain=if(all(is.na(Gain)))NA_real_ else mean(Gain,na.rm=TRUE),max_gain=if(all(is.na(Gain)))NA_real_ else max(Gain,na.rm=TRUE)),by=.(Module,Family)]
csv(sat,file.path(TAB,'16_gain_saturation_diagnostics.csv'))
logmsg('Overall distinct gain values:',uniqueN(overall$Complementarity_gain),'positive samples:',sum(overall$Complementarity_gain>0))
# Function counts are kept separate from complementarity; shared KOs count once for richness.
allko<-rd(file.path(INPUT,'1_宏基因组功能/01_样本对齐功能丰度/KO_132.csv.gz'))
sample_cols<-sm$Sample_ID
kamat<-as.matrix(allko[,..sample_cols]);rownames(kamat)<-allko$Entry
stopifnot(is.numeric(kamat),identical(colnames(kamat),sm$Sample_ID))
fids<-unique(ka$GeneID);ii<-match(fids,rownames(mat));ii<-ii[!is.na(ii)]
size<-data.table(Sample_ID=sm$Sample_ID,Carbon_KO_richness=colSums(kamat[rownames(kamat)%chin%kos,,drop=FALSE]>0),
  Total_KO_richness=colSums(kamat>0),Carbon_gene_richness=colSums(mat[ii,,drop=FALSE]>0),
  Carbon_gene_abundance=colSums(mat[ii,,drop=FALSE]))
csv(size,file.path(TAB,'17_function_size_controls.csv'))
rm(mat,ka,cam,kamat,allko,klong);gc()
# Reconstruct present network nodes and cross-trophic eligible pairs under the original operational grouping.
bio<-file.path(INPUT,'2_生物群落与网络')
# Original node_list excluded zero-degree nodes; original sample subgraphs used the full adjacency vertex set.
# This cached header is extracted from the original network.csv, with the source path documented alongside it.
nd<-rd(file.path(SHARED,'官方定义/原全局邻接矩阵_完整节点.csv'))$label
edges<-rd(file.path(bio,'原始来源/全局_network.edge_list.txt.gz'))
present<-matrix(FALSE,length(nd),nrow(sm),dimnames=list(nd,sm$Sample_ID));ng<-setNames(rep(NA_character_,length(nd)),nd)
for(g in GUILDS) {
  prefix<-if(g=='Protists')'Protists' else g
  mp<-rd(file.path(bio,'06_ASV分类注释',paste0(prefix,'_分类及网络节点对应.csv.gz')))
  ct<-rd(file.path(bio,'05_群落计数',paste0(prefix,'_ASV丰度_132.csv.gz')))
  mp<-mp[Network_node_ID %chin% nd]
  idx<-match(mp$Feature_ID,ct$Feature_ID);stopifnot(!anyNA(idx))
  sample_cols<-sm$Sample_ID
  present[mp$Network_node_ID,]<-as.matrix(ct[idx,..sample_cols])>0
  ng[mp$Network_node_ID]<-g
  rm(ct,mp);gc(FALSE)
}
stopifnot(!anyNA(ng))
tro<-setNames(c(1L,1L,1L,2L,3L,4L),GUILDS);groups<-tro[ng]
ei<-match(edges$source,nd);ej<-match(edges$target,nd);stopifnot(!anyNA(ei),!anyNA(ej))
is_cross<-groups[ei]!=groups[ej];positive<-edges$correlation>0
net<-rbindlist(lapply(seq_len(nrow(sm)),function(s) {
  n<-tabulate(groups[present[,s]],nbins=4L);denom<-(sum(n)^2-sum(n^2))/2
  ep<-present[ei,s]&present[ej,s]
  data.table(Sample_ID=sm$Sample_ID[s],Rebuilt_nodes=sum(present[,s]),Rebuilt_edges=sum(ep),
    Cross_possible_pairs=denom,Rebuilt_positive_CTAs=sum(ep&is_cross&positive),
    Rebuilt_negative_CTAs=sum(ep&is_cross&!positive),
    Positive_CTA_density=if(denom>0)sum(ep&is_cross&positive)/denom else NA_real_)
}))
master<-rd(file.path(INPUT,'00_联合分析主表_132.csv'))
chk<-merge(net,master[,.(Sample_ID,nodes_num,edges_num,cross_pos_num_end,cross_neg_num_end)],by='Sample_ID')
chk[,`:=`(delta_nodes=Rebuilt_nodes-nodes_num,delta_edges=Rebuilt_edges-edges_num,
  delta_positive=Rebuilt_positive_CTAs-cross_pos_num_end,delta_negative=Rebuilt_negative_CTAs-cross_neg_num_end)]
csv(chk,file.path(TAB,'18_network_reconstruction_check.csv'))
if(any(chk$delta_nodes!=0)||any(chk$delta_positive!=0)||any(chk$delta_negative!=0))stop('Network reconstruction differs from original metrics; inspect before inference.')
csv(net,file.path(TAB,'19_network_density.csv'))
csv(data.table(Node=nd,Guild=unname(ng),Operational_trophic_group=unname(groups)),file.path(TAB,'20_network_node_trophic_groups.csv'))
full<-Reduce(function(a,b)merge(a,b,by='Sample_ID',all.x=TRUE),list(master,overall,size,net))
full<-full[match(sm$Sample_ID,Sample_ID)];full[,season:=factor(season,levels=c('Spring','Autumn'))]
full[,ln_CDDU:=log1p(Network)]
# Keep nominal repeated-site identifiers and exact-coordinate groups separately; audit disagreements without editing inputs.
full[,Station_ID:=sub('-2$','',Sample_ID)]
full[,Coord_ID:=paste(Lon,Lat,sep='_')]
sitecheck<-full[,.(n=.N,n_coordinates=uniqueN(paste(Lon,Lat))),by=Station_ID]
csv(sitecheck,file.path(TAB,'21_station_coordinate_check.csv'))
csv(full[Station_ID %chin% sitecheck[n_coordinates>1,Station_ID],.(Sample_ID,Station_ID,season,Lon,Lat)],file.path(TAB,'21b_station_coordinate_disagreements.csv'))
saveRDS(list(data=full,modules=md,contribution=contrib,module_gain=modout,family_gain=fam,block_presence=blockout,
  ca_array=caarr,saturation=sat),file.path(CACHE,'analysis_ready.rds'))
csv(full,file.path(TAB,'22_analysis_master_132.csv'))
logmsg('Metrics completed. Stations:',uniqueN(full$Station_ID));sink()
