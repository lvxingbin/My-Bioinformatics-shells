library(openxlsx)
library(pheatmap)
library(ggplot2)  # 加载 ggplot2，虽然这里主要用于兼容性

# 定义函数来处理可变碱基
replace_variable_bases <- function(seq) {
  # 定义可变碱基及其对应的可能值
  variable_bases <- list(
    "R" = c("A", "G"),
    "Y" = c("C", "T"),
    "M" = c("A", "C"),
    "K" = c("G", "T"),
    "S" = c("G", "C"),
    "W" = c("A", "T"),
    "H" = c("A", "T", "C"),
    "B" = c("G", "T", "C"),
    "V" = c("G", "A", "C"),
    "D" = c("G", "A", "T"),
    "N" = c("A", "G", "C", "T")
  )
  
  # 将序列拆分为字符向量
  seq_vec <- strsplit(seq, "")[[1]]
  
  # 遍历每个字符，进行替换
  for (i in seq_along(seq_vec)) {
    x <- seq_vec[i]
    if (x %in% names(variable_bases)) {
      seq_vec[i] <- sample(variable_bases[[x]], 1)  # 随机选择一个碱基
    }
  }
  
  # 将字符向量合并回字符串
  return(paste(seq_vec, collapse = ""))
}

# 读取数据
data <- read.xlsx("B:\\ResearchDatas\\Book\\33.xlsx", sep = "\t", sheet = 1)

# 数据预处理
sequences <- data[, -1]  # 获取ITS序列，假设第一列是序号
sample_names <- data[, 1]  # 获取序号

# 6
color_palette <- c("white", "#e38691", "#b7cad9", "#f1ede1", "#ffdba1")

# 指定保存位置 (可选)
output_dir <- "B:\\ResearchDatas\\Book\\ITS_heatmaps"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)  # 创建目录
'''
num_cols <- 20

# 循环生成每个样本的热图
for (i in 1:length(sample_names)) {
  
  # 获取单个样本的序列
  seq <- sequences[[i]]
  sample_name <- sample_names[i]
  seq <- toupper(seq)  # 转为大写
  
  # 去除所有空白字符（包括空格、换行、制表符等）
  seq <- gsub("\\s+", "", seq)  # 删除所有空白字符
  
  # 处理可变碱基
  seq <- replace_variable_bases(seq)
  
  # 将序列拆分为单个字符
  seq_vec <- unlist(strsplit(seq, ""))
  
  # 将碱基转换为数值
  seq_num <- sapply(seq_vec, function(x) {
    switch(x,
           "A" = 1,
           "T" = 2,
           "C" = 3,
           "G" = 4,
           0  # 如果还有非ATGC字符，映射为0
    )
  })
  
  # 填充序列，使其长度为 num_rows 的整数倍
  padding_length <- num_cols - (length(seq_num) %% num_cols)
  if (padding_length != num_cols) {
    seq_num <- c(seq_num, rep(0, padding_length))
  }
  
  # 将序列转换为矩阵，便于pheatmap处理
  seq_matrix <- matrix(seq_num, ncol = num_cols, byrow = TRUE)
  
'''
# 设置行数
num_rows <- 10

# 循环生成每个样本的热图
for (i in 1:length(sample_names)) {
  
  # 获取单个样本的序列
  seq <- sequences[[i]]
  sample_name <- sample_names[i]
  seq <- toupper(seq)  # 转为大写
  
  # 去除所有空白字符（包括空格、换行、制表符等）
  seq <- gsub("\\s+", "", seq)  # 删除所有空白字符
  
  # 处理可变碱基
  seq <- replace_variable_bases(seq)
  
  # 将序列拆分为单个字符
  seq_vec <- unlist(strsplit(seq, ""))
  
  # 将碱基转换为数值
  seq_num <- sapply(seq_vec, function(x) {
    switch(x,
           "A" = 1,
           "T" = 2,
           "C" = 3,
           "G" = 4,
           0  # 如果还有非ATGC字符，映射为0
    )
  })
  
  # 填充序列，使其长度为 num_rows 的整数倍
  padding_length <- num_rows - (length(seq_num) %% num_rows)
  if (padding_length != num_rows) {
    seq_num <- c(seq_num, rep(0, padding_length))
  }
  
  # 将序列转换为矩阵，便于pheatmap处理
  seq_matrix <- matrix(seq_num, nrow = num_rows, byrow = TRUE)
  
  # 绘制热图
  heatmap_plot <- pheatmap(seq_matrix,
                           cluster_rows = FALSE,  # 不进行行聚类
                           cluster_cols = FALSE,  # 不进行列聚类
                           color = color_palette,  # 使用定义好的颜色
                           show_colnames = FALSE,  # 不显示列名
                           show_rownames = FALSE,  # 不显示行名
                           fontsize_row = 6,  # 调整行标签字体大小
                           cellwidth = 23,    # 根据需要调整单元格宽度
                           cellheight = 10,   # 根据需要调整单元格高度
                           legend_breaks = c(0, 1, 2, 3, 4),
                           legend_labels = c("", "A", "T", "C", "G"),
                           breaks = c(-0.5, 0.5, 1.5, 2.5, 3.5, 4.5),
                           display_numbers = FALSE
  )
  
  # 保存热图
  if (!is.null(output_dir)) {
    filename <- file.path(output_dir, paste0(sample_name, "_ITS_heatmap.png"))
    # 设置最低宽高限制（单位：像素）
    min_width <- 950
    min_height <- 500
    # 计算实际宽高（单位：英寸）
    actual_width <- ncol(seq_matrix) * 0.35
    actual_height <- num_rows * 0.25
    # 应用最低限制（转换为英寸，dpi=300）
    final_width <- max(actual_width, min_width / 300)
    final_height <- max(actual_height, min_height / 300)
    
    # 使用png函数保存热图
    png(filename, width = final_width * 300, height = final_height * 300, res = 300)
    print(heatmap_plot)
    dev.off()
    cat("Heatmap for", sample_name, "saved to:", filename, "\n")
  }
}

 # 创建名为 "ITS_heatmaps" 的文件夹

# 在 pheatmap 函数中修改 filename 参数：

# 7. 可选：保存热图
# ggsave("ITS_heatmap.png", width = max_len/10, height = nrow(sequences_padded)/5, dpi = 300) # 根据序列长度和数量调整图片大小