library(ggplot2)
library(cowplot)
library(ggsci)
setwd('B:\\ResearchDatas\\cxlRNA\\Deg\\txt')
FD <- read.table("cuffdiff.LvsD_cuffdiffget",sep="\t",header=T)
#dat[,1][is.infinite(dat[,1])] = NA
#FD[,10][is.infinite(FD[,10])] =NA

data<-subset(FD,log2.fold_change.!="NA") #删除log2FoldChange中的空值
data<-subset(data,q.value!=1) #删除pvalue中的空值
#data <- subset(data,log2.fold_change. != '-inf')
data<-subset(data,abs(log2.fold_change.) <=5)


#对log2foldchange进行上调下调的判断
Threshold <- as.factor(ifelse(data$q.value < 0.05 & abs(data$log2.fold_change.) >= 1 ,
                              ifelse(data$log2.fold_change.>= 1 ,'Up','Down'),'Ns'))

p1<-ggplot(data,aes(x=log2.fold_change.,y=-log10(q.value),colour=Threshold)) +
  
  xlab("log2(Fold Change)")+ylab("-log10(qvalue)") +
  xlab("")+ylab("") +
  geom_point(size = 1.2,alpha=1,shape=20) +
  
  ylim(0,4) + xlim(-5,5) +
  
  scale_color_manual(values=c("#9cbedb","grey", "#f08f92"))+
  #scale_color_manual(values=c("#6888f5","#bebab9", "#d77071"))+
  
  geom_vline(xintercept = c(-0.585, 0.585), lty = 2,colour="#a9d5a5")+ #增加虚线
  geom_hline(yintercept = c(1.31), lty = 2,colour="#a9d5a5")+
  theme_set(theme_bw())+theme(panel.border =element_rect(colour = "black", size = 1),panel.grid.minor = element_line(colour=NA),panel.grid.major = element_line(colour = NA))+
  theme(axis.text.y=element_text(size=12),axis.text.x=element_text(size=12))+guides(fill=F)
p2<-p1+theme(    legend.position = "bottom",
                 text = element_text(family = 'serif', color = "black"),
                 axis.text = element_text(color = "black"),
                 axis.title = element_text(color = "black"),
                 legend.text = element_text(color = "black"),
                 legend.title = element_text(color = "black"))+ theme(text = element_text(family ='serif'))

ggsave('B:\\ResearchDatas\\cxlRNA\\Deg\\txt\\xxlvsd.png',plot=p2,width = 10,height = 10,units = 'cm',dpi = 300)
p2
