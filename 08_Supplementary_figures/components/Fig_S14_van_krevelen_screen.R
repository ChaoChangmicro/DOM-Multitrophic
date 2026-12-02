# Fig S14 | Plot the molecule-level Pearson screen on van Krevelen axes.
library(ggplot2)
library(psych)
library(dplyr)
library(RColorBrewer)
display.brewer.all() 
brewer.pal.info
HCOC<- read.csv("HCOC.csv",header = T,row.names = 1,sep = ",")
FI <- read.csv("多样性复杂度.csv",header = T,row.names = 1,sep = ",")
MOLE <- read.csv("分子.csv",header = T,row.names = 1,sep = ",",check.names = F)
MOLE <- t(MOLE)


###古菌
diversity <- FI %>% select(Archaea_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"archaea_rp.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df1 <-data[data$p<0.05,] 
###n为4022
df1$type <- "Archaea_Shannon"


###细菌
diversity <- FI %>% select(Bacteria_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"bacteia_rp.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df2 <-data[data$p<0.05,] 
###n为2921
df2$type <- "Bacteria_Shannon"


###真菌
diversity <- FI %>% select(Fungi_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"fungi.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df3 <-data[data$p<0.05,] 
###n为1695
df3$type <- "Fungi_Shannon"

###藻类
diversity <- FI %>% select(Algae_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"algae.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df4 <-data[data$p<0.05,] 
###n为2003
df4$type <- "Algae_Shannon"


###原生生物
diversity <- FI %>% select(Protozoa_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"Protozoa.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df5 <-data[data$p<0.05,] 
###n为3365
df5$type <- "Protozoa_Shannon"


###无脊椎动物
diversity <- FI %>% select(Inver_Shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"Inver.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df6 <-data[data$p<0.05,] 
###n为1300
df6$type <- "Inver_Shannon"


###总
diversity <- FI %>% select(Total_shannon)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"total_shannon.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df7 <-data[data$p<0.05,] 
###n为4418
df7$type <- "Total_shannon"


###archaea_pc
diversity <- FI %>% select(PC1_archaea)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_archaea.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df8 <-data[data$p<0.05,] 
###n为2937
df8$type <- "PC1_archaea"


###bacteria_pc
diversity <- FI %>% select(PC1_bacteria)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_bacteria.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df9 <-data[data$p<0.05,] 
###n为1607
df9$type <- "PC1_bacteria"


###fungi_pc
diversity <- FI %>% select(PC1_fungi)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_fungi.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df10 <-data[data$p<0.05,] 
###n为2121
df10$type <- "PC1_fungi"


###algae_pc
diversity <- FI %>% select(PC1_algae)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_algae.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df11 <-data[data$p<0.05,] 
###n为969
df11$type <- "PC1_algae"


###protozoa_pc
diversity <- FI %>% select(PC1_protozoa)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_protozoa.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df12 <-data[data$p<0.05,] 
###n为1399
df12$type <- "PC1_protozoa"


###inver_pc
diversity <- FI %>% select(PC1_inver)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_inver.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df13<-data[data$p<0.05,] 
###n为970
df13$type <- "PC1_inver"


###all_pc
diversity <- FI %>% select(PC1_all)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"PC1_all.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df14<-data[data$p<0.05,] 
###n为4054
df14$type <- "PC1_all"


###nodes_num
diversity <- FI %>% select(nodes_num)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"nodes_num.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df15<-data[data$p<0.05,] 
###n为4001
df15$type <- "nodes_num"


###edges_num
diversity <- FI %>% select(edges_num)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"edges_num.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df16<-data[data$p<0.05,] 
###n为3707
df16$type <- "edges_num"


###average_degree
diversity <- FI %>% select(average_degree)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"average_degree.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df17<-data[data$p<0.05,] 
###n为3708
df17$type <- "average_degree"


###average_path_length
diversity <- FI %>% select(average_path_length)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"average_path_length.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df18<-data[data$p<0.05,] 
###n为3893
df18$type <- "average_path_length"


###graph_density
diversity <- FI %>% select(graph_density)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"graph_density.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df19<-data[data$p<0.05,] 
###n为3633
df19$type <- "graph_density"


###clustering_coefficient
diversity <- FI %>% select(clustering_coefficient)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"clustering_coefficient.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df20<-data[data$p<0.05,] 
###n为5064
df20$type <- "clustering_coefficient"


###modularity_d
diversity <- FI %>% select(modularity_d)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"modularity_d.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df21<-data[data$p<0.05,] 
###n为4520
df21$type <- "modularity_d"


###within_all_num_end
diversity <- FI %>% select(within_all_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"within_all_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df22<-data[data$p<0.05,] 
###n为3598
df22$type <- "within_all_num_end"


###within_neg_num_end
diversity <- FI %>% select(within_neg_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"within_neg_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df23<-data[data$p<0.05,] 
###n为3652
df23$type <- "within_neg_num_end"


###within_pos_num_end
diversity <- FI %>% select(within_pos_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"within_pos_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df24<-data[data$p<0.05,] 
###n为3565
df24$type <- "within_pos_num_end"


###cross_all_num_end
diversity <- FI %>% select(cross_all_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"cross_all_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df25<-data[data$p<0.05,] 
###n为3788
df25$type <- "cross_all_num_end"


###cross_neg_num_end
diversity <- FI %>% select(cross_neg_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"cross_neg_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df26<-data[data$p<0.05,] 
###n为3650
df26$type <- "cross_neg_num_end"


###cross_pos_num_end
diversity <- FI %>% select(cross_pos_num_end)
df <- corr.test(diversity,MOLE)
r <- data.frame(df$r, check.names = FALSE) 
p <- data.frame(df$p, check.names = FALSE)
z <- cbind(t(r),t(p))
colnames(z) <- c("r","p")
write.csv(z,"cross_pos_num_end.csv")
z <- z[row.names(HCOC),]
data <- cbind(HCOC,z)
data<- na.omit(data)
df27<-data[data$p<0.05,] 
###n为3751
df27$type <- "cross_pos_num_end"


df<-rbind(df1,df2,df3,df4,df5,df6,df7,df8,df9,df10,df11,df12,df13,df14,df15,df16,
          df17,df18,df19,df20,df21,df22,df23,df24,df25,df26,df27)
write.csv(df,file = "范氏图绘图数据.csv")
df <- read.csv("范氏图绘图数据.csv",row.names = 1)
df_new <- df %>%
  filter(type %in% c("Archaea_Shannon", "Bacteria_Shannon", "Fungi_Shannon",
                     "Algae_Shannon", "Protozoa_Shannon", "Inver_Shannon",
                     "within_all_num_end", "within_pos_num_end", "within_neg_num_end",
                     "cross_all_num_end", "cross_pos_num_end", "cross_neg_num_end" ))
df_new$type <- factor(df_new$type,levels = c("Archaea_Shannon", "Bacteria_Shannon", "Fungi_Shannon",
                                             "Algae_Shannon", "Protozoa_Shannon", "Inver_Shannon",
                                             "within_all_num_end", "within_pos_num_end", "within_neg_num_end",
                                             "cross_all_num_end", "cross_pos_num_end", "cross_neg_num_end" ))
mm <- ggplot(df_new, aes(y =HC, x = OC)) + 
  geom_point(size =2.5, shape = 21, aes(fill =r), stroke =0.15) + 
  labs(x = "O/C", y = "H/C", fill = "r") + 
  theme( axis.text.x = element_text(colour = "black", size = 9), 
         axis.text.y = element_text( size = 9, colour = "black"), 
         axis.title= element_text( size = 12, colour = "black"), 
         panel.background = element_blank(), 
         panel.border = element_rect(fill = NA, colour = "black", size = 0.4),
         legend.text = element_text(size = 6),
         legend.title = element_text(size = 5),
         axis.ticks.length.x.bottom = unit(0.1, "cm"),
         axis.ticks.length.y.left = unit(0.1, "cm"),
         axis.ticks.length.x.top = unit(-0.1,"cm"),
         axis.ticks.length.y.right = unit(-0.1,"cm"),
        # aspect.ratio = 1,
         strip.text = element_text(size = 4),
        strip.text.x = element_blank()) +
  scale_x_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, by = 0.2)) +
  scale_y_continuous(limits = c(0, 2.5), breaks = seq(0, 2.5, by = 0.5)) +
  scale_fill_stepsn(n.breaks = 9, limits = c(-1, 1),
                     colors = brewer.pal(10, "RdBu"))+
  geom_rect(aes(xmin = 0, xmax = 0.3, ymin = 1.5, ymax = 2.0), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # lipid
  geom_rect(aes(xmin = 0.3, xmax = 0.55, ymin = 1.5, ymax = 2.2), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # protein
  geom_rect(aes(xmin = 0.55, xmax = 0.67, ymin = 1.5, ymax = 2.2), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # amino sugars
  geom_rect(aes(xmin = 0.67, xmax = 1.2, ymin = 1.5, ymax = 2), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # carbohydrates
  geom_rect(aes(xmin = 0, xmax = 0.1, ymin = 0.7, ymax = 1.5), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # unsaturated hydrocarbons
  geom_rect(aes(xmin = 0.1, xmax = 0.67, ymin = 0.7, ymax = 1.5), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # lignin-like
  geom_rect(aes(xmin = 0.67, xmax = 1.2, ymin = 0.5, ymax = 1.5), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed") + # tannin
  geom_rect(aes(xmin = 0, xmax = 0.67, ymin = 0.2, ymax = 0.7), 
            color = "black", fill = NA, size = 0.4, linetype = "dashed")+ # condensed aromatics
  facet_wrap(~type,ncol=3)

mm
ggsave("Fig_S14.pdf",plot =mm,width =8 ,height =8,units = "in")
