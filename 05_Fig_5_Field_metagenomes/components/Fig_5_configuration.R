# Fig 5 | Define source paths, field covariates and source settings.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
options(stringsAsFactors=FALSE, warn=1)
set.seed(20261027)
data.table::setDTthreads(4)
INPUT <- file.path(dirname(ROOT), '分析数据_2026-10-27')
SHARED <- file.path(ROOT, '00_共享预处理与功能定义')
TAB <- file.path(SHARED, '分析表格')
CACHE <- file.path(SHARED, '中间数据')
GUILDS <- c('Archaea','Bacteria','Fungi','Algae','Protists','Invertebrates')
TAX_GROUPS <- c(GUILDS, 'Other_Eukaryota','Viruses','Unassigned')
DOM <- c('Mol_Richness','Mol_Shannon','RaoQ_HC','RaoQ_NC','RaoQ_AImod','RaoQ_NOSC')
DOM_LABEL <- c('Molecular richness','Molecular Shannon','RaoQ(H/C)','RaoQ(N/C)','RaoQ(AImod)','RaoQ(NOSC)')
names(DOM_LABEL) <- DOM
FAMILIES <- c('Sugar carbon','Aromatic carbon','N-containing carbon','Lipid carbon')
MODS <- data.table(Module=c('M00632','M00631','M00061','M00552','M00568','M00569','M00638','M00545','M00036','M00045','M00032','M00035','M00087','M00861','M00098','M00100'),
  Family=rep(FAMILIES,each=4),
  Short=c('Galactose','Galacturonate','Glucuronate','Galactonate','Catechol ortho','Catechol meta','Salicylate','Cinnamate','Leucine','Histidine','Lysine','Methionine','Beta-oxidation','VLCFA oxidation','Acylglycerol','Sphingosine'))
csv <- function(x,path) fwrite(as.data.table(x),path,bom=TRUE,na='NA')
logmsg <- function(...) {cat(format(Sys.time(),'%H:%M:%S'), ..., '\n'); flush.console()}
rd <- function(path,...) fread(path, check.names=FALSE, ...)
getfield <- function(lines,tag) {
  j<-grep(paste0('^',tag,' +'),lines); if(!length(j)) return('')
  k<-j[1]+1L; s<-substring(lines[j[1]],13)
  while(k<=length(lines) && grepl('^ {12}[^ ]',lines[k])) {s<-paste(s,substring(lines[k],13));k<-k+1L}
  trimws(s)
}
split_top <- function(s,sep=' ') {
  z<-strsplit(trimws(s),'',fixed=TRUE)[[1]]; depth<-0L; start<-1L; out<-character()
  for(i in seq_along(z)) {
    if(z[i]=='(')depth<-depth+1L
    if(z[i]==')')depth<-depth-1L
    if(depth==0L && z[i]==sep){ if(i>start)out<-c(out,paste0(z[start:(i-1L)],collapse='')); start<-i+1L }
  }
  if(start<=length(z))out<-c(out,paste0(z[start:length(z)],collapse=''))
  trimws(out[nzchar(trimws(out))])
}
strip_outer <- function(s) {
  s<-trimws(s)
  repeat {
    if(!startsWith(s,'(')||!endsWith(s,')'))break
    x<-strsplit(s,'',fixed=TRUE)[[1]]; d<-cumsum((x=='(')-(x==')'))
    if(any(d[-length(d)]==0))break
    s<-trimws(substr(s,2,nchar(s)-1))
  };s
}
parse_logic <- function(s) {
  s<-strip_outer(s)
  for(sep in c(',',' ','+')) {
    x<-split_top(s,sep)
    if(length(x)>1)return(list(op=if(sep==',')'OR' else 'AND',children=lapply(x,parse_logic)))
  }
  if(!grepl('^K[0-9]{5}$',s))stop('Unsupported KEGG expression: ',s)
  list(op='KO',ko=s)
}
eval_logic <- function(ast,presence) {
  if(ast$op=='KO') {if(ast$ko %in% rownames(presence))return(presence[ast$ko,]);return(rep(FALSE,ncol(presence)))}
  v<-lapply(ast$children,eval_logic,presence=presence)
  Reduce(if(ast$op=='OR') `|` else `&`, v)
}
read_modules <- function() {
  d<-copy(MODS); d[,Name:='']; d[,Definition:='']; d[,n_blocks:=0L]
  blocks<-list()
  for(i in seq_len(nrow(d))) {
    l<-readLines(file.path(SHARED,'官方定义',paste0(d$Module[i],'.txt')),warn=FALSE)
    d$Name[i]<-getfield(l,'NAME'); d$Definition[i]<-getfield(l,'DEFINITION')
    b<-split_top(d$Definition[i],' '); d$n_blocks[i]<-length(b)
    for(j in seq_along(b))blocks[[length(blocks)+1L]]<-data.table(Module=d$Module[i],Family=d$Family[i],Block=j,Expression=b[j])
  }
  d[,Gain_eligible:=n_blocks>=2L]
  list(modules=d,blocks=rbindlist(blocks))
}
theme_paper <- function(size=9) theme_bw(base_size=size,base_family='Helvetica')+
  theme(panel.grid=element_blank(),strip.background=element_rect(fill='#F2F4F4',colour=NA),
        strip.text=element_text(face='bold'),legend.position='bottom',
        plot.title=element_text(face='bold',size=size+1),plot.subtitle=element_text(size=size-1),
        axis.title=element_text(size=size),axis.text=element_text(colour='#333333'),
        plot.margin=margin(7,8,7,7))
SEASON_COL <- c(Spring='#E69F00',Autumn='#009E73')
saveplot <- function(p,dir,name,w,h) {
  ggsave(file.path(dir,paste0(name,'.pdf')),p,width=w,height=h,device=grDevices::pdf,useDingbats=FALSE,limitsize=FALSE)
  ggsave(file.path(dir,paste0(name,'.png')),p,width=w,height=h,dpi=320,device=ragg::agg_png,limitsize=FALSE)
  saveRDS(p,file.path(dir,paste0(name,'.rds')))
}
