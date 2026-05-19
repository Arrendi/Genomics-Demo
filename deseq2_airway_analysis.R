# Install missing packages only (skip on repeat runs)
install_if_missing <- function(pkgs, bioc = FALSE) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
  if (!length(missing)) return(invisible(NULL))
  if (bioc) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager")
    }
    BiocManager::install(missing, ask = FALSE, update = FALSE)
  } else {
    install.packages(missing)
  }
}

install_if_missing(
  c("airway", "DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi"),
  bioc = TRUE)
install_if_missing(c("tidyverse", "ggrepel"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(airway)
  library(DESeq2)
  library(apeglm)
  library(ggrepel)
  library(pheatmap)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

# Load data and run DESeq2
data(airway, package = "airway")

dds <- DESeqDataSet(airway, design = ~ cell + dex)
dds <- dds[rowSums(counts(dds)) >= 10, ]

contrast <- c("dex", "trt", "untrt")
dds <- DESeq(dds, quiet = TRUE)

# Shrunk results only (unshrunk res omitted when unused)
# Check available model coefficients
# Check actual coefficient names
resultsNames(dds)

# Find the dexamethasone coefficient automatically
coef_name <- resultsNames(dds)[grepl("^dex_", resultsNames(dds))]

coef_name

res_shrunk <- lfcShrink(dds,coef = coef_name,type = "apeglm",
  quiet = TRUE)

# Convert to dataframe
res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("ensembl_id") %>%
  mutate(log2FoldChange = -log2FoldChange) %>%
  arrange(padj)

# bitr is faster than row-wise mapIds for bulk Ensembl -> symbol mapping
ensembl_keys <- unique(sub("\\..*", "", rownames(res_shrunk)))

BiocManager::install("clusterProfiler", update = TRUE, ask = FALSE)

library(clusterProfiler)
library(org.Hs.eg.db)

sym_map <- bitr(
  ensembl_keys,
  fromType = "ENSEMBL",
  toType = "SYMBOL",
  OrgDb = org.Hs.eg.db)

res_df <- as.data.frame(res_shrunk) |>
  rownames_to_column("ensembl_id") |>
  mutate(ensembl_key = sub("\\..*", "", ensembl_id)) |>
  left_join(sym_map, by = c("ensembl_key" = "ENSEMBL")) |>
  rename(gene_symbol = SYMBOL) |>
  select(-ensembl_key) |>
  arrange(padj)

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
write_csv(res_df, "outputs/tables/deseq2_dexamethasone_results.csv")

# PCA
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "dex", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)

p_pca <- ggplot(pca_data, aes(PC1, PC2, colour = dex)) +
  geom_point(size = 4) +
  labs(
    title = "PCA of airway RNA-seq samples",
    x = paste0("PC1: ", percent_var[1], "% variance"),
    y = paste0("PC2: ", percent_var[2], "% variance"),
    colour = "Treatment") +
  theme_minimal()

ggsave("outputs/pca_dexamethasone.png", p_pca, width = 7, height = 5)

# Volcano: label top 20 significant genes by padj (not global row_number)
volcano_df <- res_df |>
  filter(!is.na(padj)) |>
  mutate(
    neg_log10_padj = -log10(pmax(padj, .Machine$double.xmin)),
    significant = padj < 0.05 & abs(log2FoldChange) >= 1)

top_labels <- volcano_df |>
  filter(significant) |>
  arrange(padj) |>
  slice_head(n = 20) |>
  pull(gene_symbol)

volcano_df <- volcano_df |>
  mutate(label = if_else(gene_symbol %in% top_labels, gene_symbol, NA_character_))

p_volcano <- ggplot(volcano_df, aes(log2FoldChange, neg_log10_padj, colour = significant)) +
  geom_point(alpha = 0.7) +
  geom_text_repel(aes(label = label), max.overlaps = 20, na.rm = TRUE) +
  labs(
    title = "Differential expression after dexamethasone treatment",
    x = "Log2 fold change",
    y = "-log10 adjusted p-value") +
  theme_minimal()

ggsave("outputs/volcano_dexamethasone.png", p_volcano, width = 8, height = 6)

top20 <- res_df |>
  filter(!is.na(padj)) |>
  arrange(padj) |>
  select(gene_symbol, ensembl_id, log2FoldChange, padj) |>
  slice_head(n = 20)

write_csv(top20, "outputs/tables/top20_differential_genes.csv")

top20
