
library(ggplot2)
library(cowplot)
library(ggsci)
library(ggpubr) 
setwd("B:/RS/patent/Histone/expression")
a<-read.table("box.txt",
              sep="\t",header=T)

a1<-a$Fpkm[which(a$Histone=='H3K27ac')]
a2<-a$Fpkm[which(a$Histone=='H3K27me3')]
a3<-a$Fpkm[which(a$Histone=='H3K4me3')]
a4<-a$Fpkm[which(a$Histone=='ACR')]
sink("wilcox_results.txt")


print("Wilcoxon test results:")
print("H3K27ac vs H3K27me3:")
print(wilcox.test(a1, a2, alternative = "two.sided"))
#print("H3K27ac vs H3K4me3:")
#print(wilcox.test(a1, a3, alternative = "two.sided"))
print("H3K4me3 vs H3K27me3:")
print(wilcox.test(a3, a2, alternative = "two.sided"))
print("ACR vs H3K27me3:")
print(wilcox.test(a4, a2, alternative = "two.sided"))
#print("ACR vs H3K4me3:")
#print(wilcox.test(a4, a3, alternative = "two.sided"))
#print("ACR vs H3K27ac:")
#print(wilcox.test(a4, a1, alternative = "two.sided"))

sink()
a$Log2Fpkm <- log2(a$Fpkm+0.001)
a$Histone <- factor(a$Histone, levels = c('ACR','H3K27ac', 'H3K4me3', 'H3K27me3'))

p1 <- ggplot(a,aes(x=Histone,y=Log2Fpkm,fill=Histone))+
  geom_boxplot(width = 0.3, outlier.size = 0.25)+ 
  theme_set(theme_bw())+theme(panel.border =element_rect(colour = "black", size = 1),
                              panel.grid.minor = element_line(colour=NA),panel.grid.major = element_line(colour = NA))+
  theme(axis.text.y=element_text(size=10),axis.text.x=element_text(size=12))+labs(x='')+guides(fill=F)+scale_fill_nejm()
p2<-p1+ theme(text = element_text(family ='serif'))
p2
p3 <- p2 + stat_compare_means(
  comparisons = list(#c("ACR", "H3K27ac"), 
                     #c("ACR", "H3K4me3"), 
                     c("ACR", "H3K27me3"),
                     #c("H3K27ac", "H3K4me3"),
                     c("H3K27ac", "H3K27me3"),
                     c("H3K4me3", "H3K27me3")),
  method = "wilcox.test",
  symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "ns")),  # Customize symbols
  label = "p.signif" # Show significance levels
)


p3
ggsave('Histone_box_with_significancetest.svg', p3,width=5,height=5, dpi=300)