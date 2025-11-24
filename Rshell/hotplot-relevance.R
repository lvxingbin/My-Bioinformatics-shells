library(pheatmap)
library(ggcorrplot)
library(svglite)
#setwd("B:\\RS\\cxl\\datas\\pearson")


cxl <- read.table("B:\\ResearchDatas\\cxlRNA\\Basic\\genes.fpkm_table",sep="\t",header=T,row.names =1)

CXL <- cor(cxl)


plots<-pheatmap(CXL,display_numbers =F,
         number_format = "%.4f",cluster_rows = F,
         color = colorRampPalette(c("#81b5d5", "white" ,"#d7392f"))(100),
         cluster_cols = F,cellwidth = 20, cellheight = 20,fontsize = 10,
         number_color = "black", fontsize_number = 4,
         )
p2<-plots+theme(text = element_text(family ='serif'))
ggsave('B:\\ResearchDatas\\cxlRNA\\Basic\\plot_pcc.svg',plot=plots,dpi = 300,units='px',width = 2000,height=2000)
