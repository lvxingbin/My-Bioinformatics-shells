library(ggcorrplot)
library(RColorBrewer)
library(hrbrthemes)
library(ggtext)

setwd("B:\\RS\\cxl\\datas\\co-exp\\Hotplot")

cxl <- read.table("genes.fpkm_table",sep="\t",header=T,row.names =1)

CXL <- cor(cxl)

ggcorrplot(CXL,
           method = "circle",
           hc.order = TRUE,
           outline.color = "grey20") +
  scale_fill_gradientn(colors =  brewer.pal(11, "Spectral"),
                       name = NULL)+
  labs(x=NULL,y=NULL,
       title = "Example of <span style='color:#c1281a'>Correlation heat map</span>",
       subtitle = NULL) +
  hrbrthemes::theme_ipsum() +
  theme(  
    plot.title = element_markdown(color = "black", size=18,hjust = 0.5),
    plot.subtitle = element_markdown(hjust = 0,vjust = .5, size=14),
    legend.key.height = unit(1, "null"),
    legend.key.width = unit(0.5, "cm"),
    legend.frame = element_rect(color="black", linewidth = 0.25),
    plot.margin = margin(10, 10, 10, 10),
    plot.background = element_rect(fill = "white", color = "white"))

ggsave("correlation_plot.png", width = 10, height = 8, dpi = 300)
       