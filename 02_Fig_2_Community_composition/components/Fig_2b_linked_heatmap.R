# Fig 2b | Companion Mantel analysis and graphics.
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

# 数据预处理
# 使用scale函数进行标准化，也可以不标准化
####注意，这个函数只对列进行标准化
# varechem1 <- scale(varechem)
# varespec1 <- scale(varespec)

## 环境因子之间的相关性分析，也就是热图部分的数据准备
## 相关性方法可选 spearman、pearson等
mdata <- correlate (varechem1, method = "spearman")

#查看环境因子间相关性
r<- mdata$r
p<- mdata$p

## mantel_test
## 把varespec拆分为几个类别的矩阵，分别与varechem的每列进行mantel_test
## 按照物种或OTU丰度、基因或KO、代谢物将数据集分为不同类别的矩阵
## 基于物种或OTU丰度、基因或KO、代谢物等数据集在合集中的位置/列
mantel <- mantel_test(varespec, varechem,  
                      spec_select = list(Archaea = 1:51,
                                         Bacteria = 52:2005,
                                         Fungi = 2006:3459,
                                         Algae = 3460:4729,
                                         Protozoa = 4730:7108,
                                         Invertebrate = 7109:9776))
## spec01=1：421 物种数据集，具体从多少列到多少列，取决于物种或otu种类
## spec02=422：4856 KO数据集，具体从多少列到多少列，取决于基因或otu种类
## Spec03 = 4857:5471 代谢物数据集，具体从多少列到多少列，取决于代谢物种类
## sepc_select参数就是将矩阵1（varespec1）按列分为不同的集合，具体由你的分析决定

#对数据框中的相关性r取绝对值,并添加至原数据框
###这里取绝对值是为了区分mantel结果的正负准备，之前很多代码没有区分
##根据数据需求是否区分
mantel$r_abs<-abs(mantel$r)

## 把连续型变量划分为区间，转换为因子型变量
mantel <- mantel %>% mutate(rd = cut(r_abs, breaks = c(-Inf, 0.2, 0.4, Inf),
                                     labels = c("< 0.2", "0.2-0.4", ">= 0.4")),
                            pd = cut(p, breaks = c(-Inf, 0.01, 0.05, Inf),
                                     labels = c("< 0.01", "0.01 - 0.05", ">= 0.05")),
                            rf=cut(r,breaks=c(-Inf,0,Inf),labels = c("< 0",">0")))  ###这里定义了正负


## 数据可视化及美化，基于mantel数据框（线图）和mdata数据框（热图）
g<-qcorrplot(mdata,
             type = "lower", # 热图展示下半部分
             diag = FALSE) + # 不展示对角线
  geom_square() +  #热图展示类型
  scale_fill_gradient2(low = "#519CBA", 
                       mid = "white", 
                       high = "#E05B5B", 
                       midpoint = 0, 
                       limits = c(-1, 1))+ ##自定义热图颜色
  geom_mark(
    only_mark= T,
    sep="\n", 
    size = 2,
    sig_level = c(0.05, 0.01, 0.001), # 显著性水平设置
    sig_thres = 0.05 # 显著性阈值，p值大于0.05的相关性系数不绘制。
  ) +
  geom_couple(aes(colour = pd, # 网络线的颜色映射mantel_test结果的相关性绝对值
                  size = rd, # 网络线的粗细映射mantel_test结果的显著性
                  linetype= rf), ##网格线的线型映射mantel_test结果相关性正负
              data = mantel, ##mantel结果
              curvature = nice_curvature(),
              offset_x = list(Spec01=1,Spec02 = 2, Spec03 = 0.1),
              offset_y = list(Spec01 = 1, Spec02 = 3,Spec03=2)) + # 基于起点或终点绘制最合适的曲线 
  scale_size_manual(values = c(0.4,0.8,1.6)) + # 设置网络线粗细范围
  scale_colour_manual(values =c('#79C377','#F7931F','#CFCECC')) +# 设置网络线颜色
  scale_linetype_manual(values = c("dashed","solid")) +# 设置网络线线型
  guides(size = guide_legend(title = "Mantel's |r|",  # 调整图例次序、标题、样式
                             override.aes = list(colour = "grey35"), 
                             order = 2),
         colour = guide_legend(title = "Mantel's p", 
                               override.aes = list(size = 3), 
                               order = 1),
         fill = guide_colorbar(title = "Spearman's r", order = 4),
         linetype=guide_legend(title = "Mantel's r",override.aes = list(colour = "grey35"),order =3 ))
g
ggsave("Fig_2b.pdf", g, width = 8, height = 6, units = "in",family="serif") #导出pdf
