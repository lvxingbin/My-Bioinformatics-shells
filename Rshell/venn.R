# 加载所需包
library(VennDiagram)
library(grid)
grid.newpage()
pushViewport(viewport(gp = gpar(fontfamily = "serif")))
# 定义函数读取文件，将每行去除首尾空白后存入一个集合
read_set_file <- function(file_path) {
  lines <- readLines(file_path, encoding = "UTF-8")
  # 去除空行并返回集合（向量）
  return(lines[nzchar(trimws(lines))])
}

# 读取4个集合文件（请替换为实际文件路径）
set1 <- read_set_file("B:\\ResearchDatas\\cxlRNA\\Deg\\LvsDtf.txt")
set2 <- read_set_file("B:\\ResearchDatas\\cxlRNA\\Deg\\BvsDtf.txt")
set3 <- read_set_file("B:\\ResearchDatas\\cxlRNA\\Deg\\RvsDtf.txt")
set4 <- read_set_file("B:\\ResearchDatas\\cxlRNA\\Deg\\FvsDtf.txt")

# 计算各集合的元素个数以及两两、三重、四重交集的数量
area1  <- length(set1)
area2  <- length(set2)
area3  <- length(set3)
area4  <- length(set4)

n12    <- length(intersect(set1, set2))
n13    <- length(intersect(set1, set3))
n14    <- length(intersect(set1, set4))
n23    <- length(intersect(set2, set3))
n24    <- length(intersect(set2, set4))
n34    <- length(intersect(set3, set4))

n123   <- length(Reduce(intersect, list(set1, set2, set3)))
n124   <- length(Reduce(intersect, list(set1, set2, set4)))
n134   <- length(Reduce(intersect, list(set1, set3, set4)))
n234   <- length(Reduce(intersect, list(set2, set3, set4)))
n1234  <- length(Reduce(intersect, list(set1, set2, set3, set4)))

# 自定义集合名称和各集合的填充颜色（可根据需求修改）
categories <- c(paste0("LvsD\nTF(", area1, ")"), paste0("BvsD\nTF(", area2, ")"), paste0("RvsD\nTF(", area3, ")"), paste0("FvsD\nTF(", area4, ")"))
fill_colors <- c("#85C1E9", "#7DCEA0", "#C39BD3", "#F9E79F")  # 可自定义颜色
#fill_colors <- c("#7fb2d3", "#8dd3c9", "#ffb55f", "#fc7f71")
# 绘制 4 集合 Venn 图
venn_plot <- draw.quad.venn(
  area1   = area1,
  area2   = area2,
  area3   = area3,
  area4   = area4,
  n12     = n12,
  n13     = n13,
  n14     = n14,
  n23     = n23,
  n24     = n24,
  n34     = n34,
  n123    = n123,
  n124    = n124,
  n134    = n134,
  n234    = n234,
  n1234   = n1234,
  category = categories,
  fill = fill_colors,
  cat.cex = 1,      # 集合名称文字大小
  cex = 1,          # 区域数字文字大小
  #fontface = "bold",  # 数字加粗
  #cat.col = rep("black", 4),
  fontfamily = "serif",      # 数字字体（例如： "serif", "sans", "mono" 或其它系统支持的字体）
  #cat.fontface = "regular",     # 集合名称字体风格
  cat.fontfamily = "serif",   # 集合名称字体
  #cat.col = rep("black", 4)   # 集合名称颜色# 集合名称颜色
)

# 保存图形为 PNG 文件，dpi 设为 300
# 例如：设定图像尺寸为 8x6 英寸，则宽=8*300=2400 像素，高=6*300=1800 像素
png("B:\\ResearchDatas\\cxlRNA\\Deg\\venn_diagramTF.png", width = 2400, height = 1800, res = 300)
grid.draw(venn_plot)
dev.off()

# 如果希望同时在R图形设备中显示，则可以调用：
grid.newpage()
grid.draw(venn_plot)
