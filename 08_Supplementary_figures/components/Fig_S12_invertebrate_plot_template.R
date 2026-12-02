# Fig S12 | Stacked community profiles using the archived invertebrate input.
library(reshape2)
library(ggplot2)


rare3 <- read.csv('invertebrate_phylum_combo1.csv', row.names = 1, sep = ',', stringsAsFactors = FALSE, check.names = FALSE)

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

phylum=norm
write.csv(phylum, 'phylum_rela.csv', quote = FALSE)
group1 <- read.csv('group_spring.csv', sep = ',', row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)
phylum <- phylum[,row.names(group1)]

phylum$sum <- rowSums(phylum)
phylum <- phylum[order(phylum$sum, decreasing = TRUE), ]

phylum_top10 <- phylum[1:7, -ncol(phylum)]
#phylum_top10['Others', ] <- 1 - colSums(phylum_top10)

write.csv(phylum_top10, 'phylum_top7.csv', quote = FALSE)
phylum_top10$Taxonomy <- factor(rownames(phylum_top10), levels = rev(rownames(phylum_top10)))
phylum_top10 <- melt(phylum_top10, id = 'Taxonomy')
names(phylum_top10)[2] <- 'sample'

#?ϲ???????Ϣ
group <- read.csv('group_spring.csv', sep = ',',stringsAsFactors = FALSE, check.names = FALSE)

phylum_top10 <- merge(phylum_top10, group, by = 'sample', all.x = TRUE)

p <- ggplot(phylum_top10, aes(x = site, y = 100 * value, fill = Taxonomy)) +
  geom_area(color = 'black') +
  scale_fill_manual(values = c('gray', '#CCEBC5', '#BC80BD', '#FCCDE5', '#B3DE69', '#FDB462', '#80B1D3', '#FB8072', '#BEBADA', '#FFFFB3', '#8DD3C7')) +
  theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent')) +
  labs(x = 'Times', y = 'Relative Abundance(%)', title = '', fill = 'Top10 Phylum') +
  scale_x_continuous(breaks = 1:94, labels = as.character(1:94), expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0))
p
##ggplot2 ?ѵ?????ͼ
p <- ggplot(phylum_top10, aes(x = times, y = 100 * value, fill = Taxonomy)) +
geom_area() +
labs(x = 'Times', y = 'Relative Abundance(%)', title = '', fill = 'Top10 Phylum')
p

p <- p + 
scale_fill_manual(values = c('gray', 'skyblue', 'burlywood1', 'purple', 'cyan', 'hotpink', 'red', 'yellow', 'green', 'orange', 'blue')) +	
theme(panel.grid = element_blank(), panel.background = element_rect(color = 'black', fill = 'transparent')) +	
scale_x_continuous(breaks = 1:15, labels = as.character(1:15), expand = c(0, 0)) +	
scale_y_continuous(expand = c(0, 0))
p

#ggsave('Fig_S12_spring.pdf', p, width = 7.5, height = 4.5)
ggsave('Fig_S12_spring.png', p, width = 7.5, height = 4.5)
