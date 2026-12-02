# Fig 4a | Hierarchical partitioning for Mol_Richness.
# ------------------ 加载必要的 R 包 ------------------ #
library(lmerTest)       # 构建混合效应模型
library(vegan)          # 数据处理
library(ade4)           # 数据分析工具
library(ggplot2)        # 绘图工具
library(glmm.hp)        # 分解混合效应模型的 R 方
library(lme4)           # 构建混合效应模型
library(dplyr)          # 数据处理
library(cowplot)        # 图表组合工具
library(patchwork)      # 图表拼接工具
library(PerformanceAnalytics)
library(car)
library(dplyr)
# ------------------ 数据标准化 ------------------ #
# 读取混合效应模型数据
data <- read.csv("env_bio_dom_new.csv", header = TRUE)  # 从文件中读取数据
lmedata <- data 
#lmedata <- data %>% filter(Ecosystem == "SN")
#lmedata <- data %>% filter(Ecosystem == "LN")
# 定义标准化函数
standardize_variables <- function(data, vars_to_standardize = NULL, exclude_vars = NULL) {
  if (is.null(vars_to_standardize)) {
    vars_to_standardize <- names(data)[sapply(data, is.numeric)]  # 自动选择数值型变量
  }
  if (!is.null(exclude_vars)) {
    vars_to_standardize <- setdiff(vars_to_standardize, exclude_vars)  # 排除不需要标准化的变量
  }
  data[vars_to_standardize] <- lapply(data[vars_to_standardize], function(x) {
    (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))  # 归一化处理
  })
  return(data)
}

# 定义不需要标准化的变量
exclude_vars <- c("site","season", "Ecosystem")

# 对数据进行标准化
lmedata_standardized <- standardize_variables(lmedata, exclude_vars = exclude_vars)


chart.Correlation(lmedata_standardized[,c("TN","TP","NO3..N","NH4.N","TOC","Temp","Conductivity",
                                          "DO","ORP","pH","Turbidity","Chla")],method= "pearson")
chart.Correlation(lmedata_standardized[,c("Archaea_Shannon","Bacteria_Shannon","Fungi_Shannon",
                                          "Inver_Shannon","Total_shannon",
                                          "PC1_fungi","PC1_algae","PC1_protozoa","PC1_inver","PC1_all"
                                          )],method= "pearson")
chart.Correlation(lmedata_standardized[,c("nodes_num", "graph_diameter")],method= "pearson")
chart.Correlation(lmedata_standardized[,c("within_pos_num_end",
                                          "cross_neg_num_end")],method= "pearson")

# 构建模型
# lme <- lmer(Mol_Richness~Lon+Lat+Alt+MAT+MAP+
#               Velocity+Width+Area+perimeter+Distance+Network+Slope+
#               Crop+Forest+Grass+Water+Urban+Bare+
#               TN+TP+NO3..N+NH4.N+TOC+Temp+Conductivity+DO+ORP+pH+Turbidity+Chla+
#   Archaea_Shannon+Bacteria_Shannon+Fungi_Shannon+Inver_Shannon+Total_shannon+PC1_fungi+PC1_algae+PC1_protozoa+PC1_inver+PC1_all+
#     nodes_num+edges_num+average_path_length+graph_diameter+graph_density+clustering_coefficient+betweenness_centralization+degree_centralization+modularity_d+
#     within_all_num_end+within_neg_num_end+within_pos_num_end+cross_all_num_end+cross_neg_num_end+cross_pos_num_end+
#               (1|season), 
#             data = lmedata_standardized)
# 									
# 
# vif(lme)

lme <- lmer(Mol_Richness ~Lon+Alt+MAP+         #地理气候
              Velocity+Width+Network+Slope+      #水文地貌
              Crop+Forest+Water+Urban+Bare+       #水文地貌
              TN+TP+NH4.N+TOC+Temp+Conductivity+DO+ORP+pH+Turbidity+Chla+  #水质
              Archaea_Shannon+Bacteria_Shannon+Fungi_Shannon+Inver_Shannon+Total_shannon+PC1_fungi+PC1_algae+PC1_protozoa+PC1_inver+PC1_all+ #群落组成
              nodes_num+graph_diameter+clustering_coefficient+betweenness_centralization+modularity_d+ #网络复杂度
             within_neg_num_end+within_pos_num_end+cross_neg_num_end+ #物种互作
              (1|season), 
            data = lmedata_standardized)

vif(lme)
P <- summary(lme)  # 保存模型摘要结果
P

iv <- list(
  Geo = c('Lon','Alt','MAP'), 
  Hydro = c('Velocity', 'Width', 'Network', 'Slope'), 
  LandU = c('Crop', 'Forest', 'Water', 'Urban', 'Bare'), 
  WaterQ = c('TN', 'TP','NH4.N','TOC','Temp','Conductivity', 'DO','ORP','pH','Turbidity','Chla' ), 
  Composition=c('Archaea_Shannon','Bacteria_Shannon','Fungi_Shannon','Inver_Shannon','Total_shannon','PC1_fungi','PC1_algae','PC1_protozoa','PC1_inver','PC1_all'),
  Complexity =c('nodes_num','graph_diameter','clustering_coefficient','betweenness_centralization','modularity_d'),
  Interaction =c('within_neg_num_end','within_pos_num_end','cross_neg_num_end')
)


# 分解模型的 R 方
fg <- glmm.hp(lme, iv)
fg
# 提取 R 方结果
r_squared <- fg$r.squaredGLMM  # 提取 Marginal 和 Conditional R²
dynamic_title <- sprintf("Marginal R²: %.3f\nConditional R²: %.3f", 
                         r_squared[1, "R2m"], r_squared[1, "R2c"])  # 动态生成标题



# ------------------ 数据处理 ------------------ #
# 提取固定效应结果
fixed_effects <- as.data.frame(P$coefficients) %>%
  mutate(Variable = rownames(.),  # 提取变量名
         Lower = Estimate - 1.96 * `Std. Error`,  # 计算置信区间下限
         Upper = Estimate + 1.96 * `Std. Error`,  # 计算置信区间上限
         Significance = case_when(  # 添加显著性标记
           `Pr(>|t|)` < 0.001 ~ "***",
           `Pr(>|t|)` < 0.01 ~ "**",
           `Pr(>|t|)` < 0.05 ~ "*",
           `Pr(>|t|)` < 0.1 ~ ".",
           TRUE ~ " "
         )) %>%
  filter(Variable != "(Intercept)")  # 去掉拦截项

# 动态生成森林图变量显示顺序
forest_order <- rownames(P$coefficients)  # 从模型结果中提取变量名称
forest_order <- forest_order[forest_order != "(Intercept)"]  # 去掉拦截项
fixed_effects <- fixed_effects %>%
  mutate(Variable = factor(Variable, levels = forest_order))  # 应用动态生成的顺序


# 修正分组信息，确保分组与变量一致
fixed_effects <- fixed_effects %>%
  mutate(Group = case_when(
    Variable %in% c('Lon','Alt','MAP') ~ "Geo",
    Variable %in% c('Velocity', 'Width', 'Network', 'Slope') ~ "Hydro",
    Variable %in% c('Crop', 'Forest', 'Water', 'Urban', 'Bare') ~ "LandU",
    Variable %in% c('TN', 'TP','NH4.N','TOC','Temp','Conductivity','DO','ORP','pH','Turbidity','Chla') ~ "WaterQ",
    Variable %in% c('Archaea_Shannon','Bacteria_Shannon','Fungi_Shannon','Inver_Shannon','Total_shannon','PC1_fungi','PC1_algae','PC1_protozoa','PC1_inver','PC1_all' ) ~ "Composition",
    Variable %in% c('nodes_num','graph_diameter','clustering_coefficient','betweenness_centralization','modularity_d') ~ "Complexity",
    Variable %in% c('within_neg_num_end','within_pos_num_end','cross_neg_num_end') ~ "Interaction"
  ))


# 提取分解数据
partition_data <- as.data.frame(fg$hierarchical.partitioning) %>%
  mutate(Group = rownames(.), 
         I_perc = `I.perc(%)`) %>%
  select(Group, I_perc)

# 自定义堆积柱形图的变量顺序
stack_order <- c("Geo", "Hydro", "LandU", "WaterQ", "Composition", "Complexity", "Interaction")
partition_data <- partition_data %>%
  mutate(Group = factor(Group, levels = stack_order))  # 应用自定义顺序
# ------------------ 绘制森林图 ------------------ #
# 自定义分组颜色
group_colors <- c("Geo" = "#8DD3C7", "Hydro" = "#BEBADA", "LandU" = "#FB8072",
                  "WaterQ" = "#80B1D3", "Composition" = "#FDB462", "Complexity" = "#B3DE69", "Interaction" =  "#8491B4FF")

levels(fixed_effects$Variable)
fixed_effects$Variable <- factor(fixed_effects$Variable,levels = rev(levels(fixed_effects$Variable)))

combined_plot <- ggplot(partition_data, aes(x = Group, y = I_perc, fill = Group)) +  
  geom_bar(stat = "identity") +  
  geom_text(aes(label = round(I_perc, 2)), vjust = -0.5, size = 3.5) +  # 在柱形上方标记数据  
  coord_polar(start = 1.5) +  # 转换为极坐标，并设置起始角度 
  ylim(-5, 40) +  # 设置 y 轴范围，确保图形中心有空隙  
  theme_minimal() +  
  labs(y = "Relative effect of estimates (%)", x = "") +  # 添加图例标题  
  annotate("text", x= 6 , y= 10, label= dynamic_title)+
  scale_fill_manual(values = group_colors) +  # 自定义颜色
  theme(    axis.text.x = element_text(size = 10, hjust = 1,colour = "black"),  # x 轴标签旋转   
            panel.background = element_rect(fill = "white"),
            legend.position = "none")
combined_plot

ggsave("Fig_4a.pdf",plot = combined_plot,width = 110,height = 110,units = "mm")
# ggsave("Fig_4a_SN.pdf",plot = combined_plot,width = 220,height = 200,units = "mm")
# ggsave("Fig_4a_LN.pdf",plot = combined_plot,width = 220,height = 200,units = "mm")
