# Fig S16a | Component models and SEM for richness.
#piecewiseSEM
library(nlme)
library(lme4)
library(piecewiseSEM)
library(dplyr)
#读取数据
Rt<-read.csv(file.choose(),header = T,row.names = 1)
Rt$Richness

#地理变量的组合
model1 <- lm(Richness ~ Lon + Lat+Alt+MAT + MAP, Rt)
coefs(model1, standardize = 'scale')
beta_Lon <-  summary(model1)$coefficients[2, 1]
beta_Lat <- summary(model1)$coefficients[3, 1]
beta_Alt <- summary(model1)$coefficients[4, 1]
beta_MAT <- summary(model1)$coefficients[5, 1]
beta_MAP <- summary(model1)$coefficients[6, 1]
geography <- beta_Lon * Rt$Lon + beta_Lat * Rt$Lat + beta_Alt * Rt$Alt+ beta_MAT * Rt$MAT+ beta_MAP * Rt$MAP
Rt$geography <- geography
summary(lm(Richness ~ geography, Rt))
coefs(lm(Richness ~ geography, Rt))


#水文地貌变量的组合
model2 <- lm(Richness ~ Velocity+Width+Area+perimeter+Distance+Network+Slope, Rt)
coefs(model2, standardize = 'scale')
beta_Velocity <- summary(model2)$coefficients[2, 1]
beta_Width <-  summary(model2)$coefficients[3, 1]
beta_Area <- summary(model2)$coefficients[4, 1]
beta_perimeter <- summary(model2)$coefficients[5, 1]
beta_Distance <- summary(model2)$coefficients[6, 1]
beta_Network <- summary(model2)$coefficients[7, 1]
beta_Slope <- summary(model2)$coefficients[8, 1]
hydro <- beta_Velocity * Rt$Velocity + beta_Width * Rt$Width +  beta_Area * Rt$Area+
  beta_perimeter * Rt$perimeter + beta_Distance * Rt$Distance + 
  beta_Network * Rt$Network+beta_Slope * Rt$Slope
Rt$hydro <- hydro
summary(lm(Richness ~ hydro, Rt))
coefs(lm(Richness ~ hydro, Rt))


#水质变量的组合
model3 <- lm(Richness ~ TN+TP+NO3+NH4+TOC+Temp+Conductivity+
               DO+ORP+pH+Turbidity+Chla, Rt)
coefs(model3, standardize = 'scale')
beta_TN <- summary(model3)$coefficients[2, 1]
beta_TP <-  summary(model3)$coefficients[3, 1]
beta_NO3 <- summary(model3)$coefficients[4, 1]
beta_NH4 <- summary(model3)$coefficients[5, 1]
beta_TOC <- summary(model3)$coefficients[6, 1]
beta_Temp <- summary(model3)$coefficients[7, 1]
beta_Conductivity <- summary(model3)$coefficients[8, 1]
beta_DO <- summary(model3)$coefficients[9, 1]
beta_ORP <- summary(model3)$coefficients[10, 1]
beta_pH <- summary(model3)$coefficients[11, 1]
beta_Turbidity <- summary(model3)$coefficients[12, 1]
beta_Chla <- summary(model3)$coefficients[13, 1]
waterQ <- beta_TN * Rt$TN + beta_TP * Rt$TP +  beta_NO3 * Rt$NO3+
  beta_NH4 * Rt$NH4 + beta_TOC * Rt$TOC + 
  beta_Temp * Rt$Temp+beta_Conductivity * Rt$Conductivity+beta_DO* Rt$DO+
  beta_ORP* Rt$ORP+beta_pH* Rt$pH+beta_Turbidity* Rt$Turbidity+beta_Chla* Rt$Chla
Rt$waterQ <- waterQ
summary(lm(Richness ~ waterQ, Rt))
coefs(lm(Richness ~ waterQ, Rt))



#土地利用变量的组合
model4 <- lm(Richness ~ Forest+Grass+Urban+Bare, Rt)
coefs(model4, standardize = 'scale')
#beta_Crop <- summary(model4)$coefficients[2, 1]
beta_Forest <-  summary(model4)$coefficients[2, 1]
beta_Grass <- summary(model4)$coefficients[3, 1]
#beta_Water <- summary(model4)$coefficients[5, 1]
beta_Urban <- summary(model4)$coefficients[4, 1]
landU <- beta_Forest * Rt$Forest +  beta_Grass * Rt$Grass+
   beta_Urban * Rt$Urban 
Rt$landU <- landU
summary(lm(Richness ~ landU, Rt))
coefs(lm(Richness ~ landU, Rt))


#群落结果变量的组合
model5 <- lm(Richness ~ Archaea_Shannon+Bacteria_Shannon+Fungi_Shannon+Algae_Shannon+Protozoa_Shannon+Inver_Shannon+
               PC1_archaea+PC1_bacteria+PC1_fungi+ PC1_algae+PC1_protozoa+PC1_inver, Rt)
coefs(model5, standardize = 'scale')

beta_Archaea <-  summary(model5)$coefficients[2, 1]
beta_Bacteria <- summary(model5)$coefficients[3, 1]
beta_Fungi <- summary(model5)$coefficients[4, 1]
beta_Algae <-  summary(model5)$coefficients[5, 1]
beta_Protozoa <- summary(model5)$coefficients[6, 1]
beta_Inver <- summary(model5)$coefficients[7, 1]
beta_PC_Archaea <-  summary(model5)$coefficients[8, 1]
beta_PC_Bacteria <- summary(model5)$coefficients[9, 1]
beta_PC_Fungi <- summary(model5)$coefficients[10, 1]
beta_PC_Algae <-  summary(model5)$coefficients[11, 1]
beta_PC_Protozoa <- summary(model5)$coefficients[12, 1]
beta_PC_Inver <- summary(model5)$coefficients[13, 1]

structure <- beta_Archaea * Rt$Archaea_Shannon +  beta_Bacteria * Rt$Bacteria_Shannon+beta_Fungi * Rt$Fungi_Shannon +
  beta_Algae * Rt$Algae_Shannon +  beta_Protozoa * Rt$Protozoa_Shannon+beta_Inver * Rt$Inver_Shannon +
  beta_PC_Archaea * Rt$PC1_archaea +  beta_PC_Bacteria * Rt$PC1_bacteria+beta_PC_Fungi * Rt$PC1_fungi +
  beta_PC_Algae * Rt$PC1_algae +  beta_PC_Protozoa * Rt$PC1_protozoa+beta_PC_Inver * Rt$PC1_inver 
Rt$structure <- structure
summary(lm(Richness ~ structure, Rt))
coefs(lm(Richness ~ structure, Rt))


#复杂度结果变量的组合
model6 <- lm(Richness ~ nodes_num+edges_num+average_degree+average_path_length+graph_diameter+graph_density+
               clustering_coefficient+betweenness_centralization+degree_centralization+ modularity_d , Rt)
coefs(model6, standardize = 'scale')

beta_nodes <-  summary(model6)$coefficients[2, 1]
beta_edges <- summary(model6)$coefficients[3, 1]
beta_average_degree <- summary(model6)$coefficients[4, 1]
beta_average_path_length <-  summary(model6)$coefficients[5, 1]
beta_graph_diameter <- summary(model6)$coefficients[6, 1]
beta_graph_density <- summary(model6)$coefficients[7, 1]
beta_clustering_coefficient <-  summary(model6)$coefficients[8, 1]
beta_betweenness_centralization <- summary(model6)$coefficients[9, 1]
beta_degree_centralization <- summary(model6)$coefficients[10, 1]
beta_modularity_d <-  summary(model6)$coefficients[11, 1]


complexity <- beta_nodes * Rt$nodes_num +  beta_edges * Rt$edges_num+beta_average_degree * Rt$average_degree +
  beta_average_path_length * Rt$average_path_length +  beta_graph_diameter * Rt$graph_diameter+beta_graph_density * Rt$graph_density +
  beta_clustering_coefficient * Rt$clustering_coefficient +  beta_betweenness_centralization * Rt$betweenness_centralization+beta_degree_centralization * Rt$degree_centralization +
  beta_modularity_d * Rt$modularity_d
Rt$complexity <- complexity
summary(lm(Richness ~ complexity, Rt))
coefs(lm(Richness ~ complexity, Rt))


#交互结果变量的组合
model7 <- lm(Richness ~ within_neg_num_end +within_pos_num_end +
               cross_neg_num_end+cross_pos_num_end, Rt)
coefs(model7, standardize = 'scale')

beta_within_neg <- summary(model7)$coefficients[2, 1]
beta_within_pos <- summary(model7)$coefficients[3, 1]
beta_cross_neg <- summary(model7)$coefficients[4, 1]
beta_cross_pos <- summary(model7)$coefficients[5, 1]

interact <-  beta_within_neg * Rt$within_neg_num_end+beta_within_pos * Rt$within_pos_num_end +
    beta_cross_neg * Rt$cross_neg_num_end+beta_cross_pos * Rt$cross_pos_num_end 
Rt$interact <- interact
summary(lm(Richness ~ interact, Rt))
coefs(lm(Richness ~ interact, Rt))



###第二个结构方程，混合效应模型  季节和地理位置为随机截距
microbe.list1 <- list(
  lme(hydro ~ geography,random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt),
  lme(landU ~  geography , random = list(season  = ~ 1, Ecosystem = ~ 1), na.action = na.omit,
      data = Rt),
  lme(waterQ ~  geography +hydro+landU, random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt),
  lme(structure ~ hydro+landU+waterQ, random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt),
  lme(complexity ~ geography+hydro+landU+waterQ+structure, random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt),
  lme(interact ~ geography+hydro+landU+waterQ+structure, random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt),
  lme( Richness ~ geography+hydro+landU+waterQ+complexity+interact+structure, random = list(season  = ~ 1, Ecosystem = ~ 1) , na.action = na.omit,
      data = Rt)
)
#SEM
microbe.psem <- as.psem(microbe.list1)
(new.summary <- summary(microbe.psem, .progressBar = F))
plot(microbe.psem)
plot(microbe.psem,return = FALSE,alpha = 0.05,show = "std")


########计算直接和间接效应
#提取计算数据
kk1 <- summary(microbe.psem, .progressBar = F)
kk2 <- kk1$coefficients[,-(3:6)]
kk3 <- as.data.frame(kk2)
kk4 <- kk3[!grepl("~~", kk3$Predictor), ]
kk4

# 结果整理为便于计算的数据框
result1 <- kk4 %>%
  dplyr::relocate(
    from   = Predictor,
    to     = Response,
    weight = Std.Estimate,
    p      = P.Value
  )
#查看整理后结果
result1  

#开始计算
#===========================直接效应============================
# 示例数据
data <-result1 

# 定义计算直接效应的函数
calculateDirectEffects <- function(data, factors) {
  # 初始化直接效应向量
  direct_effects <- numeric(nrow(data))
  
  # 遍历数据集中的每一行
  for (i in 1:nrow(data)) {
    # 检查路径是否在因子列表中，如果是则直接效应即为weight值，否则为0
    if (paste(data$from[i], data$to[i], sep = "_") %in% factors) {
      direct_effects[i] <- data$weight[i]
    } else {
      direct_effects[i] <- 0
    }
  }
  
  # 过滤 Direct_Effect 等于 0 的行
  non_zero_rows <- direct_effects != 0
  direct_effects <- direct_effects[non_zero_rows]
  from_to <- paste(data$from[non_zero_rows], "→", data$to[non_zero_rows])
  
  # 创建包含直接效应的数据框
  direct_effects_df <- data.frame(
    from_to = from_to,
    Direct_Effect = direct_effects
  )
  
  return(direct_effects_df)
}


# 定义因子列表
# 自动化生成直接效应的因子列表的函数
generateDirectEffectFactors <- function(data) {
  # 从数据集中获取唯一的 from 和 to 组合，符合直接效应的条件
  unique_direct_combinations <- unique(paste(data$from, data$to, sep = "_"))
  
  # 提取起点和终点
  from_factors <- unique(data$from)
  to_factors <- unique(data$to)
  
  # 拆分因子并转换为向量
  direct_factors <- paste(rep(from_factors, each = length(to_factors)), rep(to_factors, length(from_factors)), sep = "_")
  
  return(direct_factors)
}

# 调用函数生成直接效应的因子列表
direct_factors <- generateDirectEffectFactors(data)

# 调用函数计算直接效应
direct_effects_result <- calculateDirectEffects(data, direct_factors)

print(direct_effects_result)



#==========================================间接效应==========================================
# 示例数据
data <- result1  

# 从数据中生成路径列表
unique_from <- unique(data$from)
unique_to <- unique(data$to)
paths <- expand.grid(from = unique_from, to = unique_to)
paths <- split(paths, seq(nrow(paths)))
paths <- lapply(paths, function(x) c(as.character(x$from), as.character(x$to), "Richness"))

# 定义计算间接效应的函数
calculateIndirectEffects <- function(data, from_factor, through_factor, to_factor) {
  through_weight <- data$weight[data$from == from_factor & data$to == through_factor]
  to_weight <- data$weight[data$from == through_factor & data$to == to_factor]
  
  if (length(through_weight) == 0 | length(to_weight) == 0) {
    message(paste("Skipping invalid path:", from_factor, "→", through_factor, "→", to_factor))
    return(NULL)
  }
  
  indirect_effect <- through_weight * to_weight
  
  return(indirect_effect)
}

# 创建空的数据框来存储间接效应结果
indirect_effects_df <- data.frame(from_to = character(), Indirect_Effect = numeric())

# 循环计算间接效应并存储结果
for (path in paths) {
  from_factor <- path[1]
  through_factor <- path[2]
  to_factor <- path[3]
  
  indirect_effect <- calculateIndirectEffects(data, from_factor, through_factor, to_factor)
  if (!is.null(indirect_effect)) {
    from_to <- paste(from_factor, through_factor, to_factor, sep = " → ")
    indirect_effects_df <- rbind(indirect_effects_df, data.frame(from_to= from_to, Indirect_Effect = indirect_effect))
  }
}

# 打印结果
print(indirect_effects_df)

indirect_effects_df$from_to


#然后将间接效应的和求出来
# 创建示例数据框
indirect_effects_df <- indirect_effects_df

# 定义自动化函数
calculate_total_indirect_effect <- function(data) {
  # 提取开头和结尾相同的值，并对其"Indirect_Effect"列求和
  total_indirect_effect <- data %>%
    mutate(
      start_pattern = sub(" → .*", "", from_to),
      end_pattern = sub(".* → ", "", from_to)
    ) %>%
    group_by(start_pattern, end_pattern) %>%
    summarise(total_indirect_effect = sum(Indirect_Effect), .groups = "drop") %>%
    ungroup() %>%
    arrange(start_pattern, end_pattern) %>%
    mutate(from_to = paste0(start_pattern, " → ", end_pattern)) %>%
    select(from_to, total_indirect_effect)
  
  return(total_indirect_effect)
}

# 调用自动化函数并打印结果
result_total_indirect_effect <- calculate_total_indirect_effect(indirect_effects_df)
print(result_total_indirect_effect)



#提取三个主要结果
print(direct_effects_result)
print(indirect_effects_df)
print(result_total_indirect_effect)


#合并三个结果
# 直接效应数据框
direct_effects_result <- direct_effects_result

# 间接效应数据框
indirect_effects_df <- indirect_effects_df
# 总间接效应数据框
total_indirect_effect_df <- as.data.frame(result_total_indirect_effect)

# 合并直接效应和间接效应数据框
total_effects_df <- bind_rows(direct_effects_result, indirect_effects_df, total_indirect_effect_df)

# 打印结果
print(total_effects_df)

# 创建数据框
data <- total_effects_df

# 使用dplyr包中的group_by和summarise函数，将相同因子的数据转移到相同行并求和
data_processed <- data %>%
  group_by(from_to) %>%
  summarise(Direct_Effect = sum(Direct_Effect, na.rm = TRUE),
            Indirect_Effect = sum(Indirect_Effect, na.rm = TRUE),
            total_indirect_effect = sum(total_indirect_effect, na.rm = TRUE))

# 打印处理后的数据框
print(data_processed)


# 使用dplyr包中的mutate函数，将Direct_Effect和total_indirect_effect列求和
data_processed2 <- data_processed %>%
  mutate(Total_Effect = Direct_Effect + total_indirect_effect)

# 打印处理后的数据框
print(data_processed2)

# 过滤不需要的路径，我们的目标因子是TRAD，所以我们不需要那些中间路径的值
filtered_data1 <- data_processed2 %>%
  filter(grepl("Richness$", from_to))

# 输出结果
filtered_data1

#整理绘图数据
filtered_data2 <- filtered_data1[,-(3)]
filtered_data2


# 假设您的数据框名为data_frame，将其转换为数据框（如果不是数据框的话）
data_frame <- as.data.frame(filtered_data2)

# 使用正则表达式提取箭头前的字母部分，并创建新列from_to_clean
data_frame$from_to_clean <- sub(" .*", "", data_frame$from_to)

# 打印处理后的数据框，只包含箭头前的字母部分
kk4 <- print(data_frame[, c("from_to_clean", "Direct_Effect", "total_indirect_effect", "Total_Effect")])
kk4 


#开始绘图
# 导入所需的包
library(ggplot2)
library(tidyr)
# 假设您的数据框名为data_frame，将其转换为数据框（如果不是数据框的话）
data_frame <- as.data.frame(kk4 )

# 使用pivot_longer函数将数据框转换为长格式
data_long <- pivot_longer(data_frame, 
                          cols = c(Direct_Effect, total_indirect_effect, Total_Effect),
                          names_to = "Effect_Type", 
                          values_to = "Effect_Value")

# 使用ggplot2绘制柱形图
# 定义X轴的顺序
data_long$from_to_clean <- factor(data_long$from_to_clean,
                                  levels = c("geography","hydro","landU","waterQ","structure","complexity","interact"))
# 设置因子变量，并指定顺序
data_long$Effect_Type <- factor(data_long$Effect_Type,
                                levels = c("Direct_Effect", "total_indirect_effect", "Total_Effect"))

# # 绘图
# p <- ggplot(data_long, aes(x=from_to_clean, y=Effect_Value)) +
#   geom_bar(aes(fill = Effect_Type), stat = "identity", color = "black", size = 0.8,
#            position = position_dodge(0.9), width = 0.7) +
#   scale_y_continuous(limits = c(-0.4, 0.4)) + # y轴的范围
#   labs(y="Standardized Effect") +
#   # 柱形图的填充颜色
#   scale_fill_manual(values = c("#828d93", "#edb176", "#77c2df"),
#                     breaks = c("Direct_Effect", "total_indirect_effect", "Total_Effect")) +
#   theme_bw()+ # 主题的调整
#   geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 0.5) +
#   theme(panel.grid = element_blank(),
#         axis.text = element_text(size=12,colour = "black"),
#         axis.text.x = element_text(face = "bold"),
#         axis.title.y = element_text(size=14,colour = "black",face = "bold"),
#         axis.title.x = element_blank(),
#         legend.position = c(0.80, 0.2), # 图例的位置（相对于绘图区域）
#         legend.title = element_blank(), # 移除图例标题
#         legend.background = element_blank(), # 移除图例背景
#         legend.text = element_text(size = 8), # 设置图例文本大小
#         legend.key.size = unit(1, "lines"), # 设置图例符号大小
#         legend.spacing = unit(1, "lines"), # 设置图例项之间的间距
#         legend.margin = margin(t = 0, r = 0, b = 0, l = 0) )
# p
# 
# ggsave("Fig_S16a.pdf",plot = p,width = 150,height = 100,units = "mm")




library(ggplot2)

p <- ggplot(data_long, aes(x = from_to_clean, y = Effect_Value)) +
  # 柱状图
  geom_col(aes(fill = Effect_Type), color = "black", width = 0.65, size = 0.6) +
  
  # 中线
  geom_hline(yintercept = 0, color = "gray30", size = 0.4) +
  
  # y轴范围与标签
  scale_y_continuous(limits = c(-0.4, 0.4), 
                     breaks = seq(-0.4, 0.4, 0.1),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(y = "Standardized Effect", x = NULL) +
  
  # 自定义颜色方案（柔和又有层次）
  scale_fill_manual(
    values = c(
      "Direct_Effect" = "#5c91c0",        # 蓝灰色
      "total_indirect_effect" = "#f4b183",# 暖橙色
      "Total_Effect" = "#a5c47f"          # 柔绿
    ),
    labels = c("Direct effect", "Indirect effect", "Total effect")
  ) +
  
  # 主题美化
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", size = 0.6),
    axis.text.x = element_text(size = 12, color = "black", face = "bold", angle = 25, hjust = 1),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.title.y = element_text(size = 14, face = "bold", color = "black"),
    legend.position = c(0.82, 0.2),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.box.background = element_blank()
  )

# 显示图
print(p)

# 保存为高分辨率PDF
ggsave("Fig_S16a.pdf", p, width = 6, height = 4, units = "in", dpi = 600)
