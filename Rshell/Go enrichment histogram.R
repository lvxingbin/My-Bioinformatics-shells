library(ggplot2)
library(cowplot)
library(ggsci)
windowsFonts(TimesNewRoman = windowsFont(('Times New Roman')))
setwd('B:\\RS\\cxl\\datas\\Go\\up')
df <- read.csv('1.txt', sep = '\t', header = T)

# Assuming your data has a column named "GO_ID"
df$label <- paste(df$GO_Name, " (", df$GO_ID, ")", sep = "")

# Calculate the maximum x-value
max_x <- max(df$X.log2p)

p1 <- ggplot(df, aes(y = reorder(GO_Name, (X.log2p)), x = (X.log2p))) +
  geom_bar(stat = "identity", fill = "pink", width = 0.8) +
  geom_text(aes(label = label, x = 0), hjust = 0, vjust = 0.5, size = 4, family = "TimesNewRoman", color = "black", fontface = "bold") +  # Add text labels
  labs(title = "GO enrichment", x = "-log2p", y = "") +  # Remove y-axis title
  theme_minimal() +
  theme(
    text = element_text(family = "TimesNewRoman", size = 12, color = "black", face = "bold"),
    axis.text.y = element_blank(),  # Remove original y-axis labels
    axis.title.y = element_blank(),  # Remove y-axis title
    plot.title = element_text(hjust = 0.5)  # Center the plot title
  ) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, max_x)) 
p1
