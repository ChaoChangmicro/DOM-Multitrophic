# Fig S7 S12 | Phylum-level grouping for the six assemblages.
#===============================================合并同门===========================================
# 加载所需的包
library(dplyr)

# 读取CSV文件
csv_data <- read.csv("archaea_phlum.csv",header = T,check.names = F)
csv_data <- read.csv("bacteria_phlum.csv",header = T,check.names = F)
csv_data <- read.csv("fungi_phylum.csv",header = T,check.names = F)
csv_data <- read.csv("algae_phylumn.csv",header = T,check.names = F)
csv_data <- read.csv("protozoa_phylumn_new.csv",header = T,check.names = F)
csv_data <- read.csv("invertebrate_phylumn.csv",header = T,check.names = F)
# 将没有名称的行标记为"others"
csv_data$phylum[is.na(csv_data$phylum)] <- "Unclassified"

# 使用group_by和summarise函数对重复行进行求和合并
merged_data <- csv_data %>%
  group_by(phylum) %>%
  summarise_all(.funs = sum, na.rm = TRUE)


# 查看合并后的数据
print(merged_data)
#保存数据
write.csv(merged_data,"protozoa_phylumn_new_combo.csv")
