# Draws figures/Kang_tsne.png (used in the workflow) from the data of
# Kang et al. (2018), GEO accession GSE96583, as provided by the Bioconductor
# package muscData, including the t-SNE coordinates stored with the data.
# Run from the folder that contains the R Markdown file:
#   Rscript scripts/plot_kang_tsne.R
library(muscData)
library(SingleCellExperiment)
library(ggplot2)

sce <- Kang18_8vs8()
tsne <- data.frame(reducedDim(sce, "TSNE"), condition = sce$stim)
colnames(tsne)[1:2] <- c("tSNE1", "tSNE2")
tsne$condition <- factor(tsne$condition, levels = c("ctrl", "stim"),
                         labels = c("Unstimulated", "Stimulated"))

p <- ggplot(tsne, aes(x = tSNE1, y = tSNE2, color = condition)) +
  geom_point(size = 0.3) +
  scale_color_manual(values = c(Unstimulated = "#1F78B4", Stimulated = "#E31A1C")) +
  labs(x = "t-SNE 1", y = "t-SNE 2", color = "Condition") +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme_classic(base_size = 14)
ggsave("figures/Kang_tsne.png", p, width = 6, height = 4.5, dpi = 300)
