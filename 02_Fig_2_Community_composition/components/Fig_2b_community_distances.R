# Fig 2b | Community distances and DOM comparisons.
archaea<-read.csv("archaea-combo.csv",row.names = 1,check.names=F)
bacteria<-read.csv("bacteria-combo.csv",row.names = 1,check.names=F)
fungi<-read.csv("fungi-combo.csv",row.names = 1,check.names=F)
algae<-read.csv("algae-combo.csv",row.names = 1,check.names=F)
protozoa<-read.csv("protozoa-combo.csv",row.names = 1,check.names=F)
invertebrate<-read.csv("invertebrate-combo.csv",row.names = 1,check.names=F)
chemo <-read.csv("chemo1.csv",row.names = 1,check.names=F)

head(archaea)
head(bacteria)
head(fungi)
head(algae)
head(protozoa)
head(invertebrate)


common <- Reduce(intersect, list(colnames(archaea),colnames(bacteria),
                                 colnames(fungi),colnames(algae),
                                 colnames(protozoa),colnames(invertebrate),colnames(chemo)))
archaea_union <- archaea[,common]
bacteria_union <- bacteria[,common]
fungi_union <- fungi[,common]
algae_union <- algae[,common]
protozoa_union <- protozoa[,common]
invertebrate_union <- invertebrate[,common]
chemo_union <- chemo[,common]
df<- rbind(archaea_union,bacteria_union,fungi_union,algae_union,protozoa_union,invertebrate_union)
head(df)
#write.csv(df,file = "tax_union.csv")


library(linkET)
library(ggplot2)
library(dplyr)

###################第一步，读取数据#################
# 从包中导入数据
varespec=t(df)
varechem=t(chemo_union)
#################第二步，根据自己的需求计算微生物与理化数据之间的mantel test的r值和p值###############
mantel <- mantel_test(varespec, varechem, 
                      spec_select = list(
                        Archaea = 1:51,
                        Bacteria = 52:2005,
                        Fungi = 2006:3459,
                        Algae = 3460:4729,
                        Protozoa = 4730:7108,
                        Invertebrate = 7109:9776
                      )) 
mantel$r_abs<-abs(mantel$r)

mantel <- mantel %>% mutate(rd = cut(r_abs, breaks = c(-Inf, 0.05, 0.1, Inf),
                  labels = c("< 0.05", "0.05-0.1", ">= 0.1")),
         pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                  labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")),
         linetype=cut(r,breaks=c(-Inf,0,Inf),labels = c("< 0",">0")))
write.csv(mantel, "mantel_result.csv")

mantel$rd <- factor(mantel$rd , levels = c("< 0.05", "0.05-0.1", ">= 0.1"))#改一下顺序

#绘制相关图
p=qcorrplot(correlate(varechem, method = 'spearman'), type = 'upper', diag = TRUE) +  # 绘制理化数据热图
  ggcor::geom_square() +  # 定义成方块状 # 可选：geom_circle2()/geom_ellipse2()/geom_number2()/geom_shade()/geom_color()/geom_pie2()
  geom_mark(sep = '\n', size = 2.5, sig_level = c(0.05, 0.01, 0.001), mark = c("*", "**", "***"), fontface = 1) +  # 显示相关系数与显著性
  geom_couple(aes(color = pd, size = rd, linetype = linetype),
              data = mantel,
              curvature = nice_curvature(),
              label.size = 4,
              label.fontface = 1) +        # 环境-微生物 Mantel 相关
  scale_linetype_manual(values = c(2, 1)) +
  scale_fill_gradientn(colors = c('#64DDCE', 'white', '#EA6A47'), limits = c(-1, 1)) +  # Spearman 热图配色
  scale_size_manual(values = c(0.8, 1.3, 2)) +  # Mantel 线条粗细
  scale_color_manual(values = c('#79C377','#F7931F','#CFCECC')) +  # Mantel p 值颜色
  guides(
    color = guide_legend(title = "Mantel's p", order = 1),
    size  = guide_legend(title = "Mantel's r", order = 2),
    fill  = guide_colorbar(title = "Spearman's r", order = 4),
    linetype = guide_legend(title = "Linetype", order = 3)
  ) +
  theme(
    axis.text.x.top = element_text(size = 10, angle = 45, hjust = 0, vjust = 0, face = 1),
    axis.text.y     = element_text(size = 10, angle = 0, face = 1),
    text            = element_text(size = 10, face = 1),
    title           = element_text(size = 12, face = 1)
  )

p

ggsave("Fig_2b_community_distances.pdf",p,width = 9,height = 6.5)#Arial
