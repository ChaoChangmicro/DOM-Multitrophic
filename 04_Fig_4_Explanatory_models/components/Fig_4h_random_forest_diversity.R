# Fig 4h | Random forest for diversity.

#清理环境
rm(list=ls())
#加载包
library(vegan)  # 加载生态统计分析包
library(ggplot2)  # 加载ggplot2用于绘图
library(RColorBrewer)  # 加载颜色调色板包
library(rfPermute)
library(A3)
#读取数据
data_pca <- read.csv("diversity.csv",sep = ",", header = T)  # 读取 DOM 响应及相应的预测变量
my_order=colnames(data_pca[,c(-1,-2)])
data_pca <- data_pca[,-1]
# 划分训练集和测试集
set.seed(123)  # 设置随机种子，确保结果可重复
sample_indices <- sample(1:nrow(data_pca), nrow(data_pca) * 0.3)  # 从所有样本中随机抽取30%作为测试集
test_data <- data_pca[sample_indices, ]  # 获取测试集
train_data <- data_pca[-sample_indices, ]  # 剩余70%作为训练集

# 使用当前 DOM 指标作为响应变量拟合随机森林
library(randomForest)  # 加载随机森林包
rf_model <- randomForest(H.Mol. ~ ., # ~前表示的是响应变量，而小数点.表示data中的响应变量之外的其他列，会归为预测变量
                         ntree = 500, # 树的棵数
                         data = train_data, # 输入的数据集
                         importance = TRUE, # 输出结果中是否包含重要性
                         nrep = 1000)  # 构建随机森林，500棵树，计算变量重要性
rf_model  # 输出模型结果

# 模型预测
predictions <- predict(rf_model, newdata = test_data)  # 用测试集进行预测

# 使用rfPermute函数进行置换检验，评估变量重要性p值
set.seed(123)  # 再次设置随机种子
factor_rfP <- rfPermute(H.Mol. ~ .,#LH.ARG 是响应变量，. 表示 data_pca 中除了 LH.ARG 以外的所有列作为预测变量。
                        data = data_pca,#数据集
                        importance = TRUE,#是否计算变量的重要性指标（如 %IncMSE、IncNodePurity），用于评估各个预测变量对模型的贡献。
                        ntree = 500,#数的数量
                        nrep = 1000,#置换测试的次数
                        num.cores = 6)  #计算所用的 CPU 核心数,加速计算
factor_rfP  # 输出结果
# 提取变量重要性得分（标准化）
importance_factor.scale <- data.frame(importance(factor_rfP, scale = TRUE), check.names = FALSE)  # 提取标准化后的变量重要性数据
importance_factor.scale  # 打印查看

# 提取变量重要性的p值矩阵（第二个指标，一般为%IncMSE）
importance_factor.scale.pval <- (factor_rfP$pval)[ , , 2]  # 提取%IncMSE对应的p值
importance_factor.scale.pval  # 打印查看
# 按照变量的重要性排序（以%IncMSE排序）
importance_factor.scale <- importance_factor.scale[rev(my_order), ]


# 作图展示变量的重要性（%IncMSE）
library(ggplot2)  # 再次调用ggplot2用于绘图
importance_factor.scale$OTU_name <- rownames(importance_factor.scale)  # 将变量名作为新列OTU_name
importance_factor.scale$OTU_name <- factor(importance_factor.scale$OTU_name, levels = rev(my_order)) # 设置OTU_name因子顺序

# 绘制条形图
p <- ggplot() +
  geom_col(data = importance_factor.scale, aes(x = OTU_name, y = `%IncMSE`, fill = `%IncMSE`),
           colour = 'black', width = 0.8) +
  coord_flip() +
  scale_fill_gradientn(colors = c(low = brewer.pal(5, "Blues")[2],
                                  mid = brewer.pal(5, "YlGnBu")[1],
                                  high = brewer.pal(6, "OrRd")[4]),
                       values = scales::rescale(c(0, 15, 50)),
                       guide = FALSE,
                       aesthetics = "fill") +
  labs(title = NULL, x = NULL, y = 'Increase in MSE (%)', fill = NULL) +
  theme_test() +
  theme(panel.grid = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = 'black')) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_y_continuous(expand = c(0, 0), limit = c(-2.5, 10))
p

# 根据 p 值打上显著性符号
for (OTU in rownames(importance_factor.scale)) {
  importance_factor.scale[OTU, '%IncMSE.pval'] <- importance_factor.scale.pval[OTU, '%IncMSE']  # 提取变量的 p 值
  if (importance_factor.scale[OTU, '%IncMSE.pval'] >= 0.05) importance_factor.scale[OTU, '%IncMSE.sig'] <- ''  # 不显著
  else if (importance_factor.scale[OTU, '%IncMSE.pval'] >= 0.01) importance_factor.scale[OTU, '%IncMSE.sig'] <- '*'  # 显著
  else if (importance_factor.scale[OTU, '%IncMSE.pval'] >= 0.001) importance_factor.scale[OTU, '%IncMSE.sig'] <- '**'  # 高度显著
  else importance_factor.scale[OTU, '%IncMSE.sig'] <- '***'  # 极显著
}
# 添加每个变量的重要性值 + 显著性星号
p <- p +
  annotate("text", 
           x = importance_factor.scale$OTU_name,  # x为变量名
           y = importance_factor.scale$`%IncMSE`,  # y为重要性值
           label = sprintf("%.2f%% %s", importance_factor.scale$`%IncMSE`, importance_factor.scale$`%IncMSE.sig`),  # 标签内容为数值+星号
           hjust = -0.2, size = 3)  # 调整位置和大小
p


# 使用 A3 包评估整体模型显著性
set.seed(123)
factor_forest.pval <- a3(H.Mol. ~ ., data = data_pca, model.fn = randomForest, 
                         p.acc = 0.001,  # 控制计算速度与精度之间的权衡
                         model.args = list(importance = TRUE, ntree = 500))  # 设置模型参数
model.out <- as.data.frame(factor_forest.pval$table)  # 提取结果表格
p.value <- as.numeric(gsub("<", "", model.out[1, "p value"]))  # 提取并格式化整体模型p值
# 添加模型解释率 R² 和整体 P 值到图中
p <- p +
  annotate('text', label = 'Bacterial ARGs', x = 3, y = 40, size = 3) +  # 添加主标题标签
  annotate('text', 
           label = sprintf('italic(R^2) == %.2f', mean(factor_rfP[["rf"]][["rsq"]])),  # 提取平均R²
           x = 2.5, y = 40, size = 3, parse = TRUE) +  # 添加 R² 标签
  annotate('text', 
           label = sprintf('italic(P) < %.3f', p.value),  # 添加整体模型 P 值
           x = 2, y = 40, size = 3, parse = TRUE)
p
# 保存图像为 PDF
ggsave(p, file = "Fig_4h_Fig_4h_diversity.pdf", width = 5, height = 7)  # 设置输出尺寸
