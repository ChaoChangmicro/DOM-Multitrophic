# Fig 1abc | Plot river-network diversity gradients.
####----load R Package----####
library(tidyverse)
library(ggfun)
library(ggpmisc)
library(broom)
library(ggpubr)

df <- read.csv("diversity.csv",row.names = 1,check.names = F)
df$Network <-log1p(df$Network) 

data <- gather(df, key = "type", value = "Value", -c("season","Network"))

####----Plot----####
#col<-c("#2c91E0", "#F0A73A")
#col<-c("#3abf99", "#F0A73A")
#col<-c("#de582b", "#1868b2")
col<-c("#018a67", "#f3a332")
# linear fitting
# set formula

factor(data$type)
unique(data$type)

data$type=factor(data$type,levels = c("S(Archaea)","S(Bacteria)","S(Fungi)","S(Algae)","S(Protozoa)","S(Invertebrate)",
                                      "H(Archaea)","H(Bacteria)","H(Fungi)","H(Algae)","H(Protozoa)","H(Invertebrate)",
                                      "S(Mol)","H(Mol)","FD(H/C)","FD(N/C)","DF(AImod)","DF(NOSC)"))




# correlation  linear fitting
plot_correlation_linearfitting <- ggplot(data = data, aes(x = Network, y = Value, group = season, color = season)) + 
  geom_point(shape=21,size=1.2,alpha=1,aes(fill=season,color=season),stroke=0.2)+ 
  geom_smooth(method = "lm",aes(color=season,fill=season), 
              formula = y ~ poly(x, 1, raw = TRUE),
              linetype=1,alpha=0.5, size = 1) +
  stat_poly_eq(use_label(c("R2", "P")),formula = y ~ poly(x,1, raw = TRUE), size = 5) +
  scale_fill_manual(values = col)+
 scale_color_manual(values = col)+
  theme_bw() + 
  theme(panel.grid = element_blank(),
        legend.background = element_rect(fill = "white", color = "white"),  # 设置图例背景色为白色
        legend.position = "bottom",  # 设置图例位置为"none"
        axis.text = element_text(size =13, color = "#000000"),
        axis.title = element_text(size = 15),  # 调整坐标标题字体大小
        plot.title = element_text(hjust = 0.5, size = 20),
        legend.title = element_blank(),  # 隐藏图例标题
        legend.text = element_text(size = 10),
        plot.subtitle = element_text( size = 15),  # 调整副标题字体大小
        strip.text = element_text(size = 14),
        axis.ticks.length.x = unit(0.15,'cm'), 
        axis.ticks.length.y = unit(0.15,'cm')) + # 调整分面标题字体大小 
  facet_wrap(~type, scales = "free_y",ncol=6)+
  labs(x ="ln (dendritic distance + 1) (km)", y = "Biodiversity or chemodiversiy")+
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))

plot_correlation_linearfitting
p=plot_correlation_linearfitting

ggsave("Fig_1abc.pdf",plot = p,width = 14.9,height =12,units = "in")
