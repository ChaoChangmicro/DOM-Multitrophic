# Fig 4g | Plot correlations with global subnetwork attributes.
#install.pakages("linkET")
library(linkET)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
display.brewer.all()
brewer.pal.info

RColorBrewer::brewer.pal(11,"PiYG")
rumen <- read.csv("network.csv",sep=",",row.name=1,stringsAsFactors = FALSE,check.names = FALSE)
genus <- read.csv("chemo.csv",sep=",",row.name=1,stringsAsFactors = FALSE,check.names = FALSE)
#如果报错row.names重复错误请检查数据格式是否为csv

matrix_data(list(rumen = rumen)) %>% 
  as_md_tbl()
correlate(rumen) %>% 
  as_matrix_data()
correlate(rumen) %>% 
  as_md_tbl()

correlate(rumen) %>% 
  as_md_tbl() %>% 
  qcorrplot() +
  geom_square()

#如果对“%>%”功能报错，装具有此功能的包即可，比如dplyr

library(vegan)
p=correlate(rumen, genus, method = "spearman") %>% 
  qcorrplot() +
  geom_square() +
  geom_mark(sep = '\n',size = 4, sig_level = c(0.05, 0.01, 0.001),
            sig_thres = 0.05, color = 'black') + #添加显著性和相关性值
  scale_fill_gradientn(colors = c('#f3a332', '#F7F7F7', '#018a67'), limits = c(-0.5, 0.5))
p
ggsave("Fig_4g.pdf",plot = p,width = 16,height = 9,units = "in")

#scale_fill_gradientn(colors = c('#e9a416', 'white', '#009e73'), limits = c(-0.5, 0.5))
