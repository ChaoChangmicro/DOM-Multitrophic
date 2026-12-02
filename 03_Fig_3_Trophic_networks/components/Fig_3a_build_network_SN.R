# Fig 3a | Build the SN network.
archaea<-read.csv("archaea_filter.csv",row.names = 1,check.names=F)
row.names(archaea) <- gsub("ASV", "archaea", row.names(archaea))

bacteria<-read.csv("bacteria_filter.csv",row.names = 1,check.names=F)
row.names(bacteria) <- gsub("ASV", "bacteria", row.names(bacteria))

fungi<-read.csv("fungi.csv",row.names = 1,check.names=F)
row.names(fungi) <- gsub("ASV", "fungi", row.names(fungi))

algae<-read.csv("algae.csv",row.names = 1,check.names=F)
row.names(algae) <- gsub("ASV", "algae", row.names(algae))

protozoa<-read.csv("protozoa.csv",row.names = 1,check.names=F)
row.names(protozoa) <- gsub("ASV", "protozoa", row.names(protozoa))

invertebrate<-read.csv("invertebrate_filter.csv",row.names = 1,check.names=F)
row.names(invertebrate) <- gsub("ASV", "inver", row.names(invertebrate))

head(archaea)
head(bacteria)
head(fungi)
head(algae)
head(protozoa)
head(invertebrate)


common <- Reduce(intersect, list(colnames(archaea),colnames(bacteria),
                                      colnames(fungi),colnames(algae),
                                      colnames(protozoa),colnames(invertebrate)))[-188:-193]

archaea_union <- archaea[,common]
bacteria_union <- bacteria[,common]
fungi_union <- fungi[,common]
algae_union <- algae[,common]
protozoa_union <- protozoa[,common]
invertebrate_union <- invertebrate[,common]
df<- rbind(archaea_union,bacteria_union,fungi_union,algae_union,protozoa_union,invertebrate_union)
head(df)
#write.csv(df,file = "union.csv")

group <- read.csv("group_SN.csv",row.names = 1)

df_SN=df[,row.names(group)]

##计算微生物丰度间的相关系数
library(Hmisc)
#以属水平丰度为例，“genus_table.txt” 是一个属水平的微生物丰度表
genus <- df_SN
# genus_t<-t(genus)
# rel <- genus_t/rowSums(genus_t)
# rowSums(rel)
# genus <- t(rel)
#可选事先过滤一些低丰度或低频的类群
genus <- genus[which(rowSums(genus) >= 1000), ]    #例如只保留相对丰度总和高于 0.005 的属
min(rowSums(genus))
genus <- as.data.frame(genus)
genus1 <- genus
genus1[genus1>0] <- 1
genus <- genus[which(rowSums(genus1) >= 5), ]    #例如只保留在 5 个及以上样本中出现的属

#计算两属之间是否存在丰度变化的相关性，以 spearman 相关系数为例
cor <- rcorr(t(genus), type = 'spearman')

# 提取R、P值
r = cor$r
p = cor$P # 注意，这里P大写
# 使用BH法校正p值
#p <- p.adjust(p, method = 'BH')
# 确定物种间存在相互作用关系的阈值，将相关性cor矩阵内不符合的数据转换为0
r[p>0.05|abs(r)<0.6] = 0
p=data.frame(r, check.names = FALSE)
diag(p) <- 0 
z <- as.matrix(p)
write.csv(p,file="network_SN.csv")

library(igraph)
# 
# #将邻接矩阵转化为 igraph 网络的邻接列表
# #构建含权的无向网络，权重代表了微生物属间丰度的 spearman 相关系数
g <- graph.adjacency(z, weighted = TRUE, mode = 'undirected')
# g
# 
# #自相关也可以通过该式去除
g <- simplify(g)
g <- delete.vertices(g, names(degree(g)[degree(g) == 0]))

#该模式下，边权重代表了相关系数
#由于权重通常为正值，因此最好取个绝对值，相关系数重新复制一列
E(g)$correlation <- E(g)$weight
E(g)$weight <- abs(E(g)$weight)

##节点特征
#节点数量
length(V(g)$name)
#或
vcount(g)

#节点度（Degree）
#由于本示例是个无向网络，故无出度和入度之分
V(g)$degree <- degree(g)
V(g)$degree

#查看度分布
#可观察到微生物相关网络通常服从幂律分布，这个下节再讲怎样通过计算验证
degree_dist <- degree.distribution(g)[-1]
degree_num <- 1:max(V(g)$degree)

par(mfrow = c(1, 2))
hist(V(g)$degree, xlab = 'Degree', ylab = 'Frequency',
     main = 'Degree distribution')
plot(degree_num, degree_dist, log = 'xy', xlab = 'Log-degree',
     ylab = 'Log-intensity', main = 'Log-log degree distribution')

#查看节点度与其“邻居”的平均度的关系
#微生物网络中高度值的节点更倾向连接在一起，是普遍现象吗？
neighbor_degree <- graph.knn(g, V(g))$knn
plot(V(g)$degree, neighbor_degree, log = 'xy',
     xlab = 'Log degree', ylab = 'Log average neighbor degree')

#加权度（Weighted degree）
V(g)$weight_degree <- strength(g)
V(g)$weight_degree

#接近中心性（Closeness centrality）
V(g)$closeness_centrality <- closeness(g)
V(g)$closeness_centrality

#介数中心性（Betweenness centrality）
V(g)$betweenness_centrality <- betweenness(g)
V(g)$betweenness_centrality

#特征向量中心性（Eigenvector centrality）
V(g)$eigenvector_centrality <- evcent(g)$vector
V(g)$eigenvector_centrality

#探索三种描述节点中心性的特征的关系
library(car)

scatter3d(V(g)$closeness_centrality, V(g)$betweenness_centrality, V(g)$eigenvector_centrality,
          xlab =  'Closeness centrality', ylab = 'Betweenness centrality', zlab = 'Eigenvector centrality',
          surface = FALSE)

#探索节点度和节点中心性的关系，如与特征向量中心性的关系
plot(V(g)$degree, V(g)$eigenvector_centrality,
     xlab = 'Degree', ylab = 'Eigenvector centrality')

#输出列表
node_list <- data.frame(
  node_id = V(g)$name,
  degree = V(g)$degree,
  weight_degree = V(g)$weight_degree,
  closeness_centrality = V(g)$closeness_centrality,
  betweenness_centrality = V(g)$betweenness_centrality,
  eigenvector_centrality = V(g)$eigenvector_centrality)

head(node_list)
write.table(node_list, 'SN_node_topo.txt', sep = '\t', row.names = FALSE, quote = FALSE)

#边列表
edge <- data.frame(as_edgelist(g))    #igraph 的邻接列表转为边列表
edge_list <- data.frame(
  source = edge[[1]],
  target = edge[[2]],
  weight = E(g)$weight,
  correlation = E(g)$correlation
)
head(edge_list)
write.table(edge_list, 'SN_network.edge_list.txt', sep = '\t', row.names = FALSE, quote = FALSE)

#节点属性列表
node_list <- data.frame(
  label = names(V(g))
)
head(node_list)
write.table(node_list, 'SN_network.node_list.txt', sep = '\t', row.names = FALSE, quote = FALSE)



#######网络图的拓扑结构特征
##子图与普查
#所有尺寸的团的普查可以提供一个快照，将显示各尺寸的团的数量
census <- table(sapply(cliques(g), length))
census
plot(census)

#k 核
#cores <- graph.coreness(g)
#cores
#sna::gplot.target(z, cores, usearrows = FALSE, vertex.col = cores)

#二元组（dyad）和三元组（triad）
#dyad.census(simplify(g))
#triad.census(simplify(g))

#节点数量（number of nodes）和边数量（number of edges）
nodes_num <- length(V(g))
nodes_num

edges_num <- length(E(g))
edges_num

#平均度（average degree）
average_degree <- mean(degree(g))
#或者，2x边数量/节点数量
average_degree <- 2*edges_num/nodes_num
average_degree

#平均加权度（average weighted degree），仅适用于含权网络
#average_weight_degree <- mean(strength(g))


#平均路径长度（average path length）
average_path_length <- average.path.length(g, directed = FALSE)
average_path_length

#网络直径（diameter）
graph_diameter <- diameter(g, directed = FALSE)
graph_diameter

#图密度（density）
graph_density <- graph.density(g)
graph_density

#聚类系数（clustering coefficient）
clustering_coefficient <- transitivity(g)
clustering_coefficient

#介数中心性（betweenness centralization)
betweenness_centralization <- centralization.betweenness(g)$centralization
betweenness_centralization

#度中心性（degree centralization）
degree_centralization <- centralization.degree(g)$centralization
degree_centralization

#模块性（modularity），详见 ?cluster_fast_greedy，?modularity，有多种模型
fc <- cluster_fast_greedy(g)
modularity <- modularity(g, membership(fc))
modularity

#互惠性（reciprocity），仅适用于有向网络
#reciprocity(igraph, mode = 'default')
#reciprocity(igraph, mode = 'ratio') 

#选择部分做个汇总输出
igraph_character <- data.frame(
  nodes_num,    #节点数量（number of nodes）
  edges_num,    #边数量（number of edges）
  average_degree,    #平均度（average degree)
  average_path_length,    #平均路径长度（average path length）
  graph_diameter,    #网络直径（diameter）
  graph_density,    #图密度（density）
  clustering_coefficient,    #聚类系数（clustering coefficient）
  betweenness_centralization,    #介数中心性（betweenness centralization)
  degree_centralization,    #度中心性
  modularity    #模块性（modularity）
)
igraph_character

write.table(igraph_character, 'SN_igraph_character.txt', sep = '\t', row.names = FALSE, quote = FALSE)




######子网络分析
#读取每个样品的代表 OTU
#otu <- read.csv('每个样品的代表OTU.csv', row.names = 1, check.names = FALSE)
otu <- df_SN
otu[otu>0] <- 1
otu=otu[row.names(genus),]
net=z
net[net!=0] <- 1
#邻接矩阵 -> igraph 的邻接列表，获得非含权的无向网络
g <- graph_from_adjacency_matrix(as.matrix(net), mode = 'undirected', weighted = NULL, diag = FALSE)
g   #igraph 的邻接列表数据格式
#根据样本代表节点，从网络中划分与各样本有关的“子网络”，详情 ?subgraph
#并将所有子网络存储到一个列表（list）里面
sub_graph <- list()
for (i in names(otu)) {
  sample_i <- otu[i]
  select_node <- rownames(sample_i)[which(sample_i != 0)]
  sub_graph[[i]] <- subgraph(g, select_node)
}
sub_graph

##简单画图展示全局网络或各子网络的结构，具体的可视化细节如有需要请自行摸索
library(phyloseq)

plot_network(g)  #全局网络
plot_network(sub_graph$`10HJ-W`)  #以“sample1”的代表节点划分的“子网络”
plot_network(sub_graph$`14QYH-X-W`)  #以“sample2”的代表节点划分的“子网络”
plot_network(sub_graph$`DJK2-W`)  #以“sample18”的代表节点划分的“子网络”

##计算各个子网络的拓扑指数，随便选了 4 个指数为例
sample_name <- c()
nodes_num <- c()
edges_num <- c()
degree <- c()
average_path_length <- c()
graph_diameter<- c()
graph_density<- c()
clustering_coefficient<- c()
betweenness_centralization <- c()
degree_centralization<- c()
modularity_d<- c()
within_all_num_end<- c()
within_neg_num_end<- c()
within_pos_num_end<- c()
cross_all_num_end<- c()
cross_neg_num_end<- c()
cross_pos_num_end<- c()

for(i in 1:length(sub_graph)){
  sample_name <- c(sample_name, names(sub_graph[i]))
  nodes_num <- c(nodes_num, length(V(sub_graph[[i]])))  #节点数量
  edges_num<- c(edges_num, length(E(sub_graph[[i]]))) #边数量
  degree <- c(degree, mean(degree(sub_graph[[i]])))  #平均度
  average_path_length <- c(average_path_length, average.path.length(sub_graph[[i]], directed = FALSE))  #平均路径长度
  graph_diameter <- c(graph_diameter,diameter(sub_graph[[i]], directed = FALSE))
  graph_density <- c(graph_density,graph.density(sub_graph[[i]]))
  clustering_coefficient <- c(clustering_coefficient,transitivity(sub_graph[[i]]))
  betweenness_centralization <- c(betweenness_centralization, centralization.betweenness(sub_graph[[i]])$centralization)  #介数中心性
  degree_centralization <- c(degree_centralization,centralization.degree(sub_graph[[i]])$centralization)
  fc <- cluster_fast_greedy(sub_graph[[i]])
  modularity_d <- c(modularity_d,modularity(sub_graph[[i]], membership(fc))) #模块数
  edge <- data.frame(as_edgelist(sub_graph[[i]]))  
  colnames(edge) <- c("source","target")
  combo <- merge(edge_list, edge, by.x = c("source", "target"), by.y = c("source", "target"))
  ###within trophic####
  bacteria_bacteria <- combo[grepl("bacteria", combo$source) & grepl("bacteria", combo$target), ]
  
  bacteria_archaea1 <- combo[grepl("bacteria", combo$source) & grepl("archaea", combo$target), ]
  bacteria_archaea2 <-combo[grepl("archaea", combo$source) & grepl("bacteria", combo$target), ]
  
  bacteria_fungi1 <- combo[grepl("bacteria", combo$source) & grepl("fungi", combo$target), ]
  bacteria_fungi2 <-combo[grepl("fungi", combo$source) & grepl("bacteria", combo$target), ]
  
  archaea_archaea <- combo[grepl("archaea", combo$source) & grepl("archaea", combo$target), ]
  
  archaea_fungi1 <- combo[grepl("archaea", combo$source) & grepl("fungi", combo$target), ]
  archaea_fungi2 <-combo[grepl("fungi", combo$source) & grepl("archaea", combo$target), ]
  
  fungi_fungi <- combo[grepl("fungi", combo$source) & grepl("fungi", combo$target), ]
  algae_algae <- combo[grepl("algae", combo$source) & grepl("algae", combo$target), ]
  protozoa_protozoa <- combo[grepl("protozoa", combo$source) & grepl("protozoa", combo$target), ]
  inver_inver <- combo[grepl("inver", combo$source) & grepl("inver", combo$target), ]
  
  within_all <- rbind(bacteria_bacteria, bacteria_archaea1,bacteria_archaea2,bacteria_fungi1,bacteria_fungi2,
                      archaea_archaea,archaea_fungi1,archaea_fungi2,fungi_fungi,algae_algae,protozoa_protozoa,inver_inver)
  ###所有
  within_all_num <- nrow(within_all)
  ###negative###
  within_neg <- within_all[grepl("-", within_all$correlation),]
  within_neg_num <- nrow(within_neg)
  ###Positive###
  within_pos_num<- within_all_num-within_neg_num
  
  within_all_num_end<- c(within_all_num_end,within_all_num)
  within_neg_num_end<- c(within_neg_num_end,within_neg_num)
  within_pos_num_end<- c(within_pos_num_end,within_pos_num)
  
  
  
  ###cross trophic####
  archaea_algae1 <- combo[grepl("archaea", combo$source) & grepl("algae", combo$target), ]
  archaea_algae2 <-combo[grepl("algae", combo$source) & grepl("archaea", combo$target), ]
  archaea_protozoa1 <- combo[grepl("archaea", combo$source) & grepl("protozoa", combo$target), ]
  archaea_protozoa2 <-combo[grepl("protozoa", combo$source) & grepl("archaea", combo$target), ]
  archaea_invertebrate1 <- combo[grepl("archaea", combo$source) & grepl("inver", combo$target), ]
  archaea_invertebrate2 <-combo[grepl("inver", combo$source) & grepl("archaea", combo$target), ]
  
  bacteria_algae1 <- combo[grepl("bacteria", combo$source) & grepl("algae", combo$target), ]
  bacteria_algae2 <-combo[grepl("algae", combo$source) & grepl("bacteria", combo$target), ]
  bacteria_protozoa1 <- combo[grepl("bacteria", combo$source) & grepl("protozoa", combo$target), ]
  bacteria_protozoa2 <-combo[grepl("protozoa", combo$source) & grepl("bacteria", combo$target), ]
  bacteria_invertebrate1 <- combo[grepl("bacteria", combo$source) & grepl("inver", combo$target), ]
  bacteria_invertebrate2 <-combo[grepl("inver", combo$source) & grepl("bacteria", combo$target), ]
  
  fungi_algae1 <- combo[grepl("fungi", combo$source) & grepl("algae", combo$target), ]
  fungi_algae2 <-combo[grepl("algae", combo$source) & grepl("fungi", combo$target), ]
  fungi_protozoa1 <- combo[grepl("fungi", combo$source) & grepl("protozoa", combo$target), ]
  fungi_protozoa2 <-combo[grepl("protozoa", combo$source) & grepl("fungi", combo$target), ]
  fungi_invertebrate1 <- combo[grepl("fungi", combo$source) & grepl("inver", combo$target), ]
  fungi_invertebrate2 <-combo[grepl("inver", combo$source) & grepl("fungi", combo$target), ]
  
  algae_protozoa1 <- combo[grepl("algae", combo$source) & grepl("protozoa", combo$target), ]
  algae_protozoa2 <-combo[grepl("protozoa", combo$source) & grepl("algae", combo$target), ]
  algae_invertebrate1 <- combo[grepl("algae", combo$source) & grepl("inver", combo$target), ]
  algae_invertebrate2 <-combo[grepl("inver", combo$source) & grepl("algae", combo$target), ]
  
  protozoa_invertebrate1 <- combo[grepl("protozoa", combo$source) & grepl("inver", combo$target), ]
  protozoa_invertebrate2 <-combo[grepl("inver", combo$source) & grepl("protozoa", combo$target), ]
  
  cross_all <- rbind(archaea_algae1,archaea_algae2,archaea_protozoa1,archaea_protozoa2,archaea_invertebrate1,archaea_invertebrate2,
                     bacteria_algae1,bacteria_algae2,bacteria_protozoa1,bacteria_protozoa2,bacteria_invertebrate1,bacteria_invertebrate2,
                     fungi_algae1,fungi_algae2,fungi_protozoa1,fungi_protozoa2,fungi_invertebrate1,fungi_invertebrate2,
                     algae_protozoa1,algae_protozoa2,algae_invertebrate1,algae_invertebrate2,
                     protozoa_invertebrate1,protozoa_invertebrate2)
  ###所有
  cross_all_num <- nrow(cross_all)
  ###negative###
  cross_neg <- cross_all[grepl("-", cross_all$correlation),]
  cross_neg_num <- nrow(cross_neg)
  ###Positive###
  cross_pos_num<- cross_all_num-cross_neg_num
  
  cross_all_num_end<- c(cross_all_num_end,cross_all_num)
  cross_neg_num_end<- c(cross_neg_num_end,cross_neg_num)
  cross_pos_num_end<- c(cross_pos_num_end,cross_pos_num)
  }

sub_graph_stat <- data.frame(nodes_num,edges_num,degree, average_path_length,graph_diameter,graph_density,
                             clustering_coefficient,betweenness_centralization,degree_centralization,modularity_d,
                             within_all_num_end,within_neg_num_end,within_pos_num_end,
                             cross_all_num_end,cross_neg_num_end,cross_pos_num_end)
rownames(sub_graph_stat) <- sample_name
head(sub_graph_stat)  #与各样本有关的“子网络”的拓扑指数，本示例以节点数量、平均度、平均路径长度、介数中心性为例

#输出统计表
write.csv(sub_graph_stat, 'SN_subnet-拓扑属性.csv', quote = FALSE)


edge_list
all_num <- nrow(edge_list)
neg <- edge_list[grepl("-", edge_list$correlation) , ]
neg_num <- nrow(neg)
neg_num_prop=neg_num/all_num

combo=edge_list
bacteria_bacteria <- combo[grepl("bacteria", combo$source) & grepl("bacteria", combo$target), ]

bacteria_archaea1 <- combo[grepl("bacteria", combo$source) & grepl("archaea", combo$target), ]
bacteria_archaea2 <-combo[grepl("archaea", combo$source) & grepl("bacteria", combo$target), ]

bacteria_fungi1 <- combo[grepl("bacteria", combo$source) & grepl("fungi", combo$target), ]
bacteria_fungi2 <-combo[grepl("fungi", combo$source) & grepl("bacteria", combo$target), ]

archaea_archaea <- combo[grepl("archaea", combo$source) & grepl("archaea", combo$target), ]

archaea_fungi1 <- combo[grepl("archaea", combo$source) & grepl("fungi", combo$target), ]
archaea_fungi2 <-combo[grepl("fungi", combo$source) & grepl("archaea", combo$target), ]

fungi_fungi <- combo[grepl("fungi", combo$source) & grepl("fungi", combo$target), ]
algae_algae <- combo[grepl("algae", combo$source) & grepl("algae", combo$target), ]
protozoa_protozoa <- combo[grepl("protozoa", combo$source) & grepl("protozoa", combo$target), ]
inver_inver <- combo[grepl("inver", combo$source) & grepl("inver", combo$target), ]

within_all <- rbind(bacteria_bacteria, bacteria_archaea1,bacteria_archaea2,bacteria_fungi1,bacteria_fungi2,
                    archaea_archaea,archaea_fungi1,archaea_fungi2,fungi_fungi,algae_algae,protozoa_protozoa,inver_inver)
###所有
within_all_num <- nrow(within_all)
###negative###
within_neg <- within_all[grepl("-", within_all$correlation),]
within_neg_num <- nrow(within_neg)
###Positive###
within_pos_num<- within_all_num-within_neg_num
