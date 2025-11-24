library(ggplot2)
library(dplyr)
library(tidyr)

# 读取数据
df <- read.table("B:/RS/cxl/datas/cxl_contents.txt", header = TRUE, sep = "\t")

# 将数据转换为长格式
df_long <- df %>%
  pivot_longer(cols = everything(), names_to = "Group", values_to = "Content")

# 计算均值和标准差
stats <- df_long %>%
  group_by(Group) %>%
  summarize(
    Average = mean(Content),
    Std_dev = sd(Content)
  )

# 进行t检验，计算P值
p_values <- data.frame(Group = character(), p_value = numeric(),stringsAsFactors = FALSE)

for (i in c("White", "Blue", "Red", "Far.red")) {
  test_result <- t.test(
    df_long$Content[df_long$Group == "Dark"],
    df_long$Content[df_long$Group == i]
  )
  p_values <- rbind(p_values, data.frame(Group = i, p_value = test_result$p.value))
}
p_values <- rbind(data.frame(Group = "Dark", p_value = NA), p_values)

# 合并统计数据和P值
datas <- merge(stats, p_values, by = "Group")

# 定义颜色
colorss <- c("#778899", "#DCDCDC", "#afd3e6", "#d45f52", "#FFB6C1")
names(colorss) <- c("Dark", "White", "Blue", "Red", "Far.red")
datas$Group <- factor(datas$Group, levels = c("Dark", "White", "Blue", "Red", "Far.red"))

# 绘制柱状图
p <- ggplot(datas, aes(x = Group, y = Average, fill = Group)) +
  geom_bar(stat = "identity", width = 0.5) + 
  geom_errorbar(aes(ymin = Average - Std_dev, ymax = Average + Std_dev), width = 0.2, position = position_dodge(width = 0.9)) + 
  geom_text(
    data = filter(datas, !is.na(p_value)), 
    aes(y = Average + Std_dev + 0.05, 
        label = ifelse(p_value < 0.001, "***", ifelse(p_value < 0.01, "**", ifelse(p_value < 0.05, "*", "ns")))), 
    vjust = 0,
    size = 5,
    family = "serif",
    color = "black" #设置p值标签字体颜色为黑色
  ) +
  scale_fill_manual(values = colorss) +
  labs(
    x = "",
    y = "Average content of andrographolide (ug/mg)", face = "bold",
    #fill = "Groups"
  ) +
  theme_minimal() + # 简约主题
  theme(
    axis.title.x = element_text(size = 16, family="serif", color = "black"),
    axis.title.y = element_text(size = 16, family="serif", color = "black",face = "bold"),
    axis.text.x = element_text(size = 16, family="serif", color = "black"),
    axis.text.y = element_text(size = 16, family="serif", color = "black"),
    legend.text = element_text(size = 16, family="serif", color = "black"),
    legend.title = element_text(size = 16, family="serif", color = "black"),
    plot.title = element_text(size = 18, hjust = 0.5, color = "black",face = "bold"),
    plot.subtitle = element_text(size = 12, hjust = 0.5, color = "black"),
    panel.grid.major = element_blank(),

    panel.border = element_rect(color = "black", fill = NA, size = 0.8)  # 添加外边框
  ) +

  scale_y_continuous(expand = c(0,0),limits = c(0, max(datas$Average + datas$Std_dev) * 1.1))

# 保存图表
ggsave("B:/RS/cxl/datas/cxl_contents.svg", plot = p, device = "svg", width = 8, height = 8, units = "in", dpi=300)