'''
install.packages("BiocManager")
library("BiocManager")
BiocManager::install("Biostrings")
BiocManager::install("GO.db")
BiocManager::install("impute")BiocManager::install("WGCNA")'''
Sys.setenv(http_proxy = "http://127.0.0.1:7890")
Sys.setenv(http_proxy = "http://127.0.0.1:7890")
# provides the %>% operator
library(WGCNA)
library(flashClust)
enableWGCNAThreads()
options(stringsAsFactors = FALSE)
data <- read.table(r'(B:\ResearchDatas\cxlWGCNA\genes.fpkm_table)',sep='\t',row.names = 1,header=TRUE)
#dim(data)
#names(data)
datexpr0 = as.data.frame((t(data)))
#dim(datexpr0)
#names(datexpr0)
#rownames(datexpr0)
#colnames(datexpr0)
gsg = goodSamplesGenes(datexpr0,verbose=3)
gsg$allOK # 返回TRUE则继续
if (!gsg$allOK)
{
  # Optionally, print the gene and sample names that were removed:
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:", paste(names(datexpr0)[!gsg$goodGenes], collapse = ", ")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:", paste(rownames(datexpr0)[!gsg$goodSamples], collapse = ", ")));
  # Remove the offending genes and samples from the data:
  datexpr0 = datexpr0[gsg$goodSamples, gsg$goodGenes]
}
sampleTree = hclust(dist(datexpr0), method = "average")
sizeGrWindow(12,9) #视图
par(cex = 0.6);
par(mar = c(0,4,2,0))
plot(sampleTree, main = "Sample clustering to detect outliers", sub="", xlab="", cex.lab = 1.5,
     cex.axis = 1.5, cex.main = 2)
''' delete deviation
abline(h = ?, col = "red") #划定需要剪切的枝长
clust = cutreeStatic(sampleTree, cutHeight = 15, minSize = 10)
这时候会从高度为15这里横切，把离群样本分开
table(clust)   
keepSamples = (clust==1)  #保留非离群(clust==1)的样本
datExpr = datExpr0[keepSamples, ]  #去除离群值后的数据
nGenes = ncol(datExpr)
nSamples = nrow(datExpr)
'''
# 选择软阈值
powerVector = c(c(1:10), seq(from = 12, to=20, by=2)) # 常用测试范围
#powerVector = c(seq(1, 10, by = 1), seq(12, 20, by = 2)) # 也可以这样写

# 建议使用 "unsigned" 网络类型，如果你没有特别的理由使用 signed 或 signed hybrid
# Unsigned: 忽略基因表达是正相关还是负相关，只看相关性强弱
# Signed: 区分正相关和负相关 (通常只保留正相关性强的作为连接)
# Signed hybrid: 介于两者之间
# 对于大多数初学者， unsigned 是一个安全的起点。
networkType = "unsigned" # 或者 "signed"

sft = pickSoftThreshold(datexpr0, powerVector = powerVector, verbose = 5,
                        networkType = networkType)

# 绘制结果以帮助选择软阈值
sizeGrWindow(9, 5)
par(mfrow = c(1,2));
cex1 = 0.9;

# Scale-free topology fit index as a function of the soft-thresholding power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powerVector,cex=cex1,col="red");
# this line corresponds to using an R^2 cut-off of 0.85
abline(h=0.9,col="red") # 常见的R^2阈值，目标是找到第一个R^2 >= 0.85 的 power 值

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity",type="n",
     main = paste("Mean connectivity"));
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powerVector, cex=cex1,col="red");

# 根据图选择一个合适的 power (软阈值)
# 目标是： Scale independence (左图) 的 R^2 接近或高于 0.85 (对于 unsigned 网络) 或 0.90 (对于 signed 网络)
# 同时 Mean connectivity (右图) 不要太低 (网络会变得太稀疏)
# 通常选择满足 R^2 阈值的最小 power 值。

# 例如，假设根据图你决定 power = 6 是一个合适的软阈值
# softPower = 6; # 请根据你的图来确定这个值！

# 一旦你根据上面的图选择了一个 softPower 值
softPower = 4 # 替换为你选择的 power 值

# 构建网络 (一步完成：计算邻接矩阵 -> 计算TOM -> 聚类 -> 模块检测)
# 注意：这个步骤计算量较大，可能需要一些时间
net = blockwiseModules(datexpr0, power = softPower,
                       TOMType = networkType, minModuleSize = 30, # minModuleSize可以调整，通常30-100
                       reassignThreshold = 0, mergeCutHeight = 0.25, # mergeCutHeight 决定是否合并相似的模块
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs = TRUE, # 建议保存TOM矩阵
                       saveTOMFileBase = "cxlWGCNA_TOM", # TOM文件名前缀
                       verbose = 3)

# 查看检测到的模块
table(net$colors)

# 模块的颜色标签 (0 通常代表未分配到任何模块的基因)
# 这些颜色是数字标签，你后续可以将它们转换为实际的颜色字符串

# 将数字标签转换为颜色字符串
mergedColors = labels2colors(net$colors)
table(mergedColors) # 查看每个颜色模块的基因数量

# 绘制基因聚类树和模块颜色
# sizeGrWindow(12, 9) # 视图
# 绘制所有 block 的基因树与模块颜色
for (i in seq_along(net$dendrograms)) {
  sizeGrWindow(12, 9)
  plotDendroAndColors(
    net$dendrograms[[i]],
    moduleColors[net$blockGenes[[i]]],
    paste("Block", i, "module colors"),
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05
  )
}

# 导出基因-模块对应关系
geneModuleMapping <- data.frame(
  Gene = colnames(datexpr0)[unlist(net$blockGenes)],
  Module_Label = moduleLabels[unlist(net$blockGenes)],
  Module_Color = moduleColors[unlist(net$blockGenes)]
)
write.csv(
  geneModuleMapping,
  file = "B:/ResearchDatas/cxlWGCNA/gene_module_mapping.csv",
  row.names = FALSE
)

