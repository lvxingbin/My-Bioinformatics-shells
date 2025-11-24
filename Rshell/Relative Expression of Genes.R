library(pheatmap)
library(grid)
library(ggplot2)

# 读取数据
normalized_fpkm <- read.csv("B:\\ResearchDatas\\cxlRNA\\Basic\\genes.fpkm_table", sep="\t",header=T,row.names =1)
normalized_fpkm[normalized_fpkm == 0] <- 1e-8
#annotation_colors <- list(
  #Var1 = c(TRUE = "red", FALSE = "blue") 
# 绘制热图
p1<-pheatmap(normalized_fpkm,
         color = colorRampPalette(c("#6A0DAD", "white" ,"#CC0032"))(999),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         #main = "Relative Expression of Genes", adj = 0.5,  # adj = 0.5 for center alignment
         xlab = "Samples",
         ylab = "Genes",
         cellwidth = 15, cellheight = 15,
         labels_row = rownames(normalized_fpkm),
         labels_col = colnames(normalized_fpkm)
         )
p2<-p1+theme(legend.position = "bottom")+ theme(text = element_text(family ='serif'))
ggsave('B:\\ResearchDatas\\cxlRNA\\HeatmapAndLine\\Fireplot.svg',plot=p2,width = 10,height = 10,units = 'cm',dpi = 300)
p2
#grid.text("Andrographolide synthesis genes differentially regulated compared to group D", x = 0.5, y = 0.85, gp = gpar(fontsize = 12, fontface = "bold"))  # Adjust y for position
