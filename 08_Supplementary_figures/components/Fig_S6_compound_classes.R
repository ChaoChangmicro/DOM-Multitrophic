# Fig S6 | DOM compound class stacked display.
library(reshape2)
library(ggplot2)
library(RColorBrewer)

rare3 <- read.csv('化合物合并.csv', row.names = 1,sep = ',', stringsAsFactors = FALSE, check.names = FALSE)

norm = rare3
sample_sum = apply(rare3, 2, sum)
for(i in 1:nrow(rare3))
{
  for(j in 1:ncol(rare3))
  {
    norm[i, j] = rare3[i, j]/sample_sum[j]
  }
}
apply(norm, 2, sum)  # 检测

group_spring <- read.csv('group_spring.csv', sep = ',', row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
spring <- norm[,row.names(group_spring)]

spring$sum <- rowSums(spring)
spring <- spring[order(spring$sum, decreasing = TRUE), ]


#phylum_top10 <- phylum[1:10, -ncol(phylum)]
#phylum_top10['Others', ] <- 1 - colSums(phylum_top10)
write.csv(spring, '化合物_order_spring.csv', quote = FALSE)
 
spring$Taxonomy <- factor(rownames(spring), levels = rev(rownames(spring)))
spring <- melt(spring, id = 'Taxonomy')
names(spring)[2] <- 'sample'
group_spring$sample=row.names(group_spring)
phylum_top10 <- merge(spring, group_spring, by = 'sample', all.x = TRUE)

cols=brewer.pal(8,'Set1')
p <- ggplot(phylum_top10, aes(x = site, y = 100 * value, fill = Taxonomy)) +
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = rev(cols)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.title = element_text(size = 10, face = "bold"),  # 调整图例标题大小
        legend.text = element_text(size = 7),                  # 调整图例文本大小
        legend.key.size = unit(0.5, "cm") ) +
  labs(x = 'Site', y = 'Relative Abundance(%)', title = '', fill = 'Top10 Genus') +
  scale_x_continuous(breaks = 1:94, labels = as.character(1:94), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0))
p

ggsave('Fig_S6_compound_spring.pdf', p, width = 300, height = 100,units = "mm")



group_autumn <- read.csv('group_autumn.csv', sep = ',', row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
autumn <- norm[,row.names(group_autumn)]

autumn$sum <- rowSums(autumn)
autumn <- autumn[order(autumn$sum, decreasing = TRUE), ]


#phylum_top10 <- phylum[1:10, -ncol(phylum)]
#phylum_top10['Others', ] <- 1 - colSums(phylum_top10)
write.csv(autumn, '化合物_order_autumn.csv', quote = FALSE)

autumn$Taxonomy <- factor(rownames(autumn), levels = rev(rownames(autumn)))
autumn <- melt(autumn, id = 'Taxonomy')
names(autumn)[2] <- 'sample'
group_autumn$sample=row.names(group_autumn)
phylum_top10 <- merge(autumn, group_autumn, by = 'sample', all.x = TRUE)

cols=brewer.pal(8,'Set1')
p <- ggplot(phylum_top10, aes(x = site, y = 100 * value, fill = Taxonomy)) +
  geom_col(position = 'stack', width = 0.6) +
  scale_fill_manual(values = rev(cols)) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent'),
        legend.title = element_text(size = 10, face = "bold"),  # 调整图例标题大小
        legend.text = element_text(size = 7),                  # 调整图例文本大小
        legend.key.size = unit(0.5, "cm")) +
  labs(x = 'Site', y = 'Relative Abundance(%)', title = '', fill = 'Top10 Genus') +
  scale_x_continuous(breaks = 1:94, labels = as.character(1:94), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0))
p

ggsave('Fig_S6_compound_autumn.pdf', p, width = 300, height = 100,units = "mm")
