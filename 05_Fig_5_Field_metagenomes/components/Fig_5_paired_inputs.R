# Fig 5 | Match observations and derive the analytical field master.
args<-commandArgs(trailingOnly=FALSE)
ROOT<-normalizePath(file.path(dirname(sub('^--file=','',args[grepl('^--file=',args)][1])),'../..'))
source(file.path(ROOT,'00_共享预处理与功能定义/R代码/config.R'))
sink(file.path(SHARED,'01_prepare.log'),split=TRUE)
logmsg('Preparing fixed functional definitions and matched genes')
md<-read_modules(); csv(md$modules,file.path(TAB,'01_fixed_modules.csv')); csv(md$blocks,file.path(TAB,'02_KEGG_logical_blocks.csv'))
kos<-unique(unlist(regmatches(md$blocks$Expression,gregexpr('K[0-9]{5}',md$blocks$Expression))))
csv(data.table(KO=sort(kos)),file.path(TAB,'03_fixed_KO_universe.csv'))
# Parser checks cover alternatives, AND complexes, and nested alternative routes.
testmat<-matrix(c(TRUE,FALSE,FALSE, TRUE,FALSE,TRUE),nrow=3,dimnames=list(c('K00001','K00002','K00003'),NULL))
stopifnot(identical(as.logical(eval_logic(parse_logic('(K00001,K00002)'),testmat)),c(TRUE,TRUE)),
          identical(as.logical(eval_logic(parse_logic('K00001+K00003'),testmat)),c(FALSE,TRUE)))
annpath<-file.path(INPUT,'1_宏基因组功能/02_基因注释')
logmsg('Reading KO gene annotation')
ka<-rd(file.path(annpath,'GeneID_KO通路注释.tsv.gz'),select=c('GeneID','KO_ID'))
ka<-ka[KO_ID %chin% kos]; setnames(ka,'KO_ID','Function'); ka[,Type:='KO']; ka<-unique(ka)
logmsg('Candidate KO rows:',nrow(ka))
ca<-rd(file.path(annpath,'GeneID_CAZy注释.tsv.gz'),select=c('GeneID','DBid','CazyClass'))
ca<-unique(ca[CazyClass %chin% c('GH','PL','CE','AA'),.(GeneID,Function=DBid,Type='CAZy')])
gene_map<-unique(rbind(ka,ca)); ids<-unique(gene_map$GeneID)
saveRDS(gene_map,file.path(CACHE,'gene_function_map.rds'))
rm(ka,ca);gc()
# Read only selected GeneIDs from NR in bounded chunks. Taxonomy inventory uses all NR rows.
logmsg('Streaming NR classification; selected genes:',length(ids))
con<-gzfile(file.path(annpath,'GeneID_NR分类注释.tsv.gz'),'rt'); header<-readLines(con,n=1)
nr<-list(); inventory<-list(); n<-0L
repeat {
  ll<-readLines(con,n=75000L,warn=FALSE); if(!length(ll))break
  sep<-regexpr('\t',ll,fixed=TRUE); gi<-substring(ll,1L,sep-1L)
  tx<-sub('^.*\t','',ll)
  dom<-sub(';.*$','',tx)
  inventory[[length(inventory)+1L]]<-as.data.table(table(dom))
  ok<-gi %chin% ids
  if(any(ok))nr[[length(nr)+1L]]<-data.table(GeneID=gi[ok],Tax=tx[ok])
  n<-n+length(ll);if(n%%750000L==0L)logmsg('NR rows read:',n)
}
close(con); nr<-unique(rbindlist(nr)); inv<-rbindlist(inventory)[,.(N=sum(N)),by=dom]
csv(inv,file.path(TAB,'04_NR_domain_annotation_inventory.csv'))
classify <- function(tx) {
  z<-rep('Unassigned',length(tx)); valid<-!is.na(tx); x<-tolower(ifelse(valid,tx,''))
  z[grepl('(^|;)[dk]__bacteria(;|$)',x)]<-'Bacteria'
  z[grepl('(^|;)[dk]__archaea(;|$)',x)]<-'Archaea'
  z[grepl('(^|;)[dk]__(viruses|virus)(;|$)',x)]<-'Viruses'
  eu<-grepl('eukaryota|eukaryotes',x);z[eu]<-'Other_Eukaryota'
  fun<-grepl('(^|;)[kp]__(fungi|ascomycota|basidiomycota|chytridiomycota|rozellomycota|mucoromycota|blastocladiomycota|cryptomycota|microsporidia|zoopagomycota|glomeromycota|neocallimastigomycota)(;|$)',x)
  alg<-grepl('(^|;)[pco]__(chlorophyta|rhodophyta|bacillariophyta|chrysophyta|cryptophyta|haptophyta|glaucophyta|chrysophyceae|bacillariophyceae|phaeophyceae|eustigmatophyceae|pelagophyceae|chlorophyceae|prasinophyceae|trebouxiophyceae|ulvophyceae)(;|$)',x)
  pro<-grepl('(^|;)[pco]__(ciliophora|cercozoa|amoebozoa|apicomplexa|foraminifera|radiolaria|choanoflagellata|choanoflagellatea|oomycota|labyrinthulomycetes)(;|$)',x)
  inv<-grepl('(^|;)[p]__(arthropoda|rotifera|annelida|mollusca|nematoda|platyhelminthes|cnidaria|porifera|gastrotricha|tardigrada|bryozoa|acanthocephala|nemertea|echinodermata)(;|$)',x)
  z[fun]<-'Fungi';z[alg]<-'Algae';z[pro]<-'Protists';z[inv]<-'Invertebrates';z
}
nr[,Guild:=classify(Tax)]
dup<-nr[,.(n_tax=uniqueN(Tax),n_guild=uniqueN(Guild)),by=GeneID][n_tax>1]
csv(dup,file.path(TAB,'05_duplicate_NR_assignments.csv'))
if(nrow(dup))stop('Multiple NR assignments require resolution before continuing.')
genes<-merge(data.table(GeneID=ids),nr,by='GeneID',all.x=TRUE);genes[is.na(Guild),Guild:='Unassigned']
csv(genes[,.(n_genes=.N),by=Guild],file.path(TAB,'06_selected_gene_taxonomy_counts.csv'))
csv(genes[,.(n_genes=.N),by=.(Guild,Tax)][order(-n_genes)],file.path(TAB,'07_selected_taxonomy_rules_audit.csv.gz'))
saveRDS(genes,file.path(CACHE,'selected_gene_taxonomy.rds'))
logmsg('Streaming 132-sample abundance; only selected gene lines are parsed')
sourcefile<-file.path(INPUT,'1_宏基因组功能/04_逐基因丰度/GeneID_丰度_132.tsv.gz')
sm<-rd(file.path(INPUT,'00_样本主表_132.csv'))
con<-gzfile(sourcefile,'rt'); h<-readLines(con,n=1); hn<-strsplit(h,'\t')[[1]];stopifnot(identical(hn[-1],sm$Sample_ID))
chunks<-list(); n<-0L; selected<-0L
repeat {
  ll<-readLines(con,n=6000L,warn=FALSE);if(!length(ll))break
  gi<-substring(ll,1L,regexpr('\t',ll,fixed=TRUE)-1L);ok<-gi %chin% ids
  if(any(ok)) {
    a<-fread(text=paste(c(h,ll[ok]),collapse='\n'),sep='\t',check.names=FALSE)
    chunks[[length(chunks)+1L]]<-a;selected<-selected+nrow(a)
  }
  n<-n+length(ll);if(n%%600000L==0L)logmsg('Abundance rows:',n,'selected:',selected)
}
close(con)
ab<-rbindlist(chunks);rm(chunks);gc();stopifnot(!anyDuplicated(ab$GeneID))
csv(data.table(n_input_genes=n,n_candidate_genes=length(ids),n_matched_genes=nrow(ab),n_missing=length(setdiff(ids,ab$GeneID))),file.path(TAB,'08_gene_matching_counts.csv'))
csv(data.table(GeneID=setdiff(ids,ab$GeneID)),file.path(TAB,'09_unmatched_candidate_genes.csv'))
mat<-as.matrix(ab[,-1]);rownames(mat)<-ab$GeneID;stopifnot(all(is.finite(mat)),all(mat>=0))
saveRDS(list(abundance=mat,taxonomy=genes[match(rownames(mat),GeneID)],map=gene_map,samples=sm,modules=md),file.path(CACHE,'selected_gene_inputs.rds'),compress=FALSE)
logmsg('Candidate abundance matrix:',nrow(mat),'x',ncol(mat));logmsg('Preparation finished')
capture.output(sessionInfo(),file=file.path(SHARED,'sessionInfo_prepare.txt'));sink()
