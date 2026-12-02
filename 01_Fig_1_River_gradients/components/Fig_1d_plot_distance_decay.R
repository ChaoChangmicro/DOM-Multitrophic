# Fig 1d | Plot Bray–Curtis similarity against the three distance measures.
#Distance decay relationship (DDR)

library(vegan)
library(geosphere) 
library(ggplot2)
library(RColorBrewer)
library(tidyverse)
library(ggfun)
library(ggpmisc)
library(broom)
library(ggpubr)
col<-brewer.pal(8,"Set1")


fa<-read.csv("env.csv",row.names=1)
fa$Network <-log1p(fa$Network) 
se_Spr<-subset(fa,season=="Spring")
se_Aut<-subset(fa,season=="Autumn")


#archaea
otu_ba<-read.csv("archaea_filter.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df1<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df1$p<-"all_geo"
df1$season<-"spring"
df1$type<-"Archaea"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df2<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df2$p<-"all_geo"
df2$season<-"autumn"
df2$type<-"Archaea"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df3<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df3$p<-"all_net"
df3$season<-"spring"
df3$type<-"Archaea"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df4<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df4$p<-"all_net"
df4$season<-"autumn"
df4$type<-"Archaea"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df5<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df5$p<-"all_water"
df5$season<-"spring"
df5$type<-"Archaea"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df6<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df6$p<-"all_water"
df6$season<-"autumn"
df6$type<-"Archaea"


#bcteria
otu_ba<-read.csv("bacteria_filter.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df7<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df7$p<-"all_geo"
df7$season<-"spring"
df7$type<-"Bacteria"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df8<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df8$p<-"all_geo"
df8$season<-"autumn"
df8$type<-"Bacteria"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df9<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df9$p<-"all_net"
df9$season<-"spring"
df9$type<-"Bacteria"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df10<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df10$p<-"all_net"
df10$season<-"autumn"
df10$type<-"Bacteria"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df11<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df11$p<-"all_water"
df11$season<-"spring"
df11$type<-"Bacteria"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df12<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df12$p<-"all_water"
df12$season<-"autumn"
df12$type<-"Bacteria"


#fungi
otu_ba<-read.csv("fungi.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df13<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df13$p<-"all_geo"
df13$season<-"spring"
df13$type<-"Fungi"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df14<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df14$p<-"all_geo"
df14$season<-"autumn"
df14$type<-"Fungi"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df15<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df15$p<-"all_net"
df15$season<-"spring"
df15$type<-"Fungi"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df16<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df16$p<-"all_net"
df16$season<-"autumn"
df16$type<-"Fungi"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df17<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df17$p<-"all_water"
df17$season<-"spring"
df17$type<-"Fungi"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df18<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df18$p<-"all_water"
df18$season<-"autumn"
df18$type<-"Fungi"



#algae
otu_ba<-read.csv("algae.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df19<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df19$p<-"all_geo"
df19$season<-"spring"
df19$type<-"Algae"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df20<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df20$p<-"all_geo"
df20$season<-"autumn"
df20$type<-"Algae"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df21<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df21$p<-"all_net"
df21$season<-"spring"
df21$type<-"Algae"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df22<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df22$p<-"all_net"
df22$season<-"autumn"
df22$type<-"Algae"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df23<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df23$p<-"all_water"
df23$season<-"spring"
df23$type<-"Algae"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df24<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df24$p<-"all_water"
df24$season<-"autumn"
df24$type<-"Algae"


#protozoa
otu_ba<-read.csv("protozoa.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df25<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df25$p<-"all_geo"
df25$season<-"spring"
df25$type<-"Protozoa"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df26<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df26$p<-"all_geo"
df26$season<-"autumn"
df26$type<-"Protozoa"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df27<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df27$p<-"all_net"
df27$season<-"spring"
df27$type<-"Protozoa"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df28<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df28$p<-"all_net"
df28$season<-"autumn"
df28$type<-"Protozoa"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df29<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df29$p<-"all_water"
df29$season<-"spring"
df29$type<-"Protozoa"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df30<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df30$p<-"all_water"
df30$season<-"autumn"
df30$type<-"Protozoa"



#invertebrate
otu_ba<-read.csv("invertebrate_filter.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df31<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df31$p<-"all_geo"
df31$season<-"spring"
df31$type<-"Invertebrate"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df32<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df32$p<-"all_geo"
df32$season<-"autumn"
df32$type<-"Invertebrate"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df33<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df33$p<-"all_net"
df33$season<-"spring"
df33$type<-"Invertebrate"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df34<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df34$p<-"all_net"
df34$season<-"autumn"
df34$type<-"Invertebrate"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df35<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df35$p<-"all_water"
df35$season<-"spring"
df35$type<-"Invertebrate"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df36<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df36$p<-"all_water"
df36$season<-"autumn"
df36$type<-"Invertebrate"


#DOM
otu_ba<-read.csv("分子.csv",row.names=1,check.names = F)
beta_ba<-as.matrix(vegdist(t(otu_ba)))
#地理
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-as.dist(distm(fa[rownames(se_Spr),3:4]))/1000
df37<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df37$p<-"all_geo"
df37$season<-"spring"
df37$type<-"DOM"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-as.dist(distm(fa[rownames(se_Aut),3:4]))/1000
df38<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df38$p<-"all_geo"
df38$season<-"autumn"
df38$type<-"DOM"
#河网
#春
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(fa[rownames(se_Spr),6], method = 'euclidean')
df39<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df39$p<-"all_net"
df39$season<-"spring"
df39$type<-"DOM"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(fa[rownames(se_Aut),6], method = 'euclidean')
df40<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df40$p<-"all_net"
df40$season<-"autumn"
df40$type<-"DOM"
#水质
#春
env <- fa[ ,7:18]
scale.env <- scale(env, center = TRUE, scale = TRUE)
beta<-as.dist(beta_ba[rownames(se_Spr),rownames(se_Spr)])
geo.dist<-dist(scale.env[rownames(se_Spr),], method = 'euclidean')
df41<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df41$p<-"all_water"
df41$season<-"spring"
df41$type<-"DOM"
#秋
beta<-as.dist(beta_ba[rownames(se_Aut),rownames(se_Aut)])
geo.dist<-dist(scale.env[rownames(se_Aut),], method = 'euclidean')
df42<-as.data.frame(cbind(bray=beta,dist=geo.dist))
df42$p<-"all_water"
df42$season<-"autumn"
df42$type<-"DOM"

#df<-rbind(df1,df2,df3,df4,df5,df6,df7,df8)
df<-rbind(df1,df2,df3,df4,df5,df6,df7,df8,df9,df10,df11,df12,df13,df14,df15,df16,
          df17,df18,df19,df20,df21,df22,df23,df24,df25,df26,df27,df28,df29,df30,
          df31,df32,df33,df34,df35,df36,df37,df38,df39,df40,df41,df42)
df$p<-factor(df$p,levels=c("all_geo","all_net","all_water"))
df$season<-factor(df$season,levels=c("spring","autumn"))

df$type<-factor(df$type,levels=c("Archaea","Bacteria","Fungi","Algae","Protozoa","Invertebrate","DOM"))

plot_correlation_linearfitting <- ggplot(data = df, aes(x = dist, y = 100-bray*100, group = type, color = type)) + 
 # geom_point(shape=21,size=1,alpha=0.1,aes(fill=season))+ 
  geom_smooth(method = "lm",aes(color=type,fill=type), 
              formula = y ~ poly(x, 1, raw = TRUE),
              linetype=1,alpha=0.5, size = 1) +
  # stat_cor(method = "pearson",aes(color=season),parse = TRUE,size=4) + 
  stat_poly_eq(use_label(c("R2", "P")),formula = y ~ poly(x,1, raw = TRUE), size = 5) +
  #stat_poly_eq(use_label(c("R2", "p.value.label")), formula = y ~ x,  parse = TRUE,  size = 5)+
  #stat_poly_eq(use_label(c("adj.R2","P")),formula=y ~ x,size=4)+
  # ggtitle(label = "Correlation and linear fitting ",
  #         subtitle = "Correlation and linear fitting") + 
  scale_fill_manual(values = col)+
  scale_color_manual(values = col)+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        legend.background = element_rect(fill = "white", color = "white"),  # 设置图例背景色为白色
        legend.position = "bottom",  # 设置图例位置为"none"
        axis.text = element_text(size = 10, color = "#000000"),
        axis.title = element_text(size = 15),  # 调整坐标标题字体大小
        plot.title = element_text(hjust = 0.5, size = 20),
        legend.title = element_blank(),  # 隐藏图例标题
        legend.text = element_text(size = 10),
        plot.subtitle = element_text( size = 15),  # 调整副标题字体大小
        strip.text = element_text(size = 12),
        axis.ticks.length.x = unit(0.15,'cm'), 
        axis.ticks.length.y = unit(0.15,'cm')) + # 调整分面标题字体大小 
  facet_wrap(~p+season, scales = "free",ncol=6)+
  labs(x ="Dissimilarity", y = "Community or DOM similarity")
plot_correlation_linearfitting
ggsave("Fig_1d.pdf",plot = plot_correlation_linearfitting,width = 14.9,height =6,units = "in")
write.csv(df,file="ddr_dom.csv")
