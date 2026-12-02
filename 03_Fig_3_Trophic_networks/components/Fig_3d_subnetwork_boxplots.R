# Fig 3d | Compare group-specific subnetwork metrics.
##########分面小提琴图+添加显著性标签
# 加载必要的包
library(ggplot2)
library(dplyr)
library(rstatix)
library(ggsignif)
library(tidyverse)
df=read.csv("Subnet-拓扑属性.csv",row.names = 1,header = T)
df <- df[,1:17]
data <- pivot_longer(df, 
                          cols = -(group), 
                          names_to = "TimePoint", 
                          values_to = "Value")




#data<-as.matrix(data)
# 执行统计检验（使用Wilcoxon秩和检验）
stat.test <- data %>%
  group_by(TimePoint) %>%
  pairwise_wilcox_test(Value ~ group, p.adjust.method = "BH") %>%
  add_significance()
# 生成标注数据
annotation_df <- stat.test %>%
  left_join(data %>% group_by(TimePoint) %>% summarise(ymax = max(Value)), 
            by = "TimePoint") %>%
  mutate(
    xmin = as.numeric(factor(group1, levels = unique(data$group))),
    xmax = as.numeric(factor(group2, levels = unique(data$group))),
    y.position = ymax * 1.05 + 0.2*(row_number() %% 3)
  )
# 绘图代码
ggplot(data, aes(x = group, y = Value, fill = group)) +
  geom_violin(trim = FALSE, width = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 1) +
  facet_wrap(~ TimePoint, ncol = 4,scales="free") +
  ggsignif::geom_signif(
    data = annotation_df,
    aes(xmin = xmin, xmax = xmax,
        annotations = ifelse(p.adj < 0.05, 
                             paste0("p = ", signif(p.adj, 2)), 
                             "ns"),
        y_position = y.position),
    manual = TRUE,
    inherit.aes = FALSE,  # 关键参数
    tip_length = 0.01,
    textsize = 3,
    vjust = -0.2
  ) +
  theme_test(base_size = 12) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))
################将显著性数值改为****——————————————————————————
# 自定义函数将p值转换为星号
convert_p_to_stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ "ns"
  )
}
# 每个 TimePoint 的范围与最大值
rng_df <- data %>%
  group_by(TimePoint) %>%
  summarise(
    ymin = min(Value, na.rm = TRUE),
    ymax = max(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(yrng = pmax(ymax - ymin, if_else(is.finite(ymax), abs(ymax)*0.5, 1), 1))  # 避免零范围

annotation_df <- stat.test %>%
  left_join(rng_df, by = "TimePoint") %>%
  mutate(
    xmin = as.integer(factor(group1, levels = levels(data$group))),
    xmax = as.integer(factor(group2, levels = levels(data$group))),
    significance = convert_p_to_stars(p.adj)
  ) %>%
  group_by(TimePoint) %>%
  arrange(xmin, xmax, p.adj, .by_group = TRUE) %>%  # 排序后逐条上移
  mutate(
    y.position = ymax - (row_number() - 1) * 0.2 * yrng  # 0.08 可调大/小
  ) %>%
  ungroup()


data$TimePoint <- factor(data$TimePoint,levels = c("Node_num","Edge_num","AvgK","AvgCC","Average_path_length","Graph_diameter",
                                                 "Graph_density","betweenness_centralization","degree_centralization","Modularity","Overall_WTAs","Negative_WTAs",
                                                 "Positive_WTAs","Overall_CTAs","Negative_CTAs","Positive_CTAs"))
annotation_df$TimePoint<- factor(annotation_df$TimePoint,levels = c("Node_num","Edge_num","AvgK","AvgCC","Average_path_length","Graph_diameter",
                                                 "Graph_density","betweenness_centralization","degree_centralization","Modularity","Overall_WTAs","Negative_WTAs",
                                                 "Positive_WTAs","Overall_CTAs","Negative_CTAs","Positive_CTAs"))
data$group<- factor(data$group,levels = c("SN","MN","LN"))

p=ggplot(data, aes(x = group, y = Value, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.7, width = 0.8) +
  geom_boxplot(width = 0.15, fill = "white", outlier.size = 1) +
  facet_wrap(~ TimePoint, ncol =4,scales="free") +
  
  scale_fill_manual(values = c("#5CB85C", "#337AB7", "#F0AD4E", "#D9534F")) +
  labs(x = NULL,
       y = NULL) +
  theme_test(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    strip.background = element_rect(fill = "grey90")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))
p
ggsave("Fig_3d.pdf",plot = p,width = 9.81,height = 9.81,units = "in")
write.csv(annotation_df,file = "annotation.csv")
