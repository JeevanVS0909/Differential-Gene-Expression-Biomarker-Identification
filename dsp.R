# ============================================================
# 🧬 Ready-to-Run DESeq2 Pipeline for Tumor vs Normal
# ============================================================

# STEP 1: Install & Load Required Packages
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "readxl", "biomaRt", "EnhancedVolcano", "pheatmap", "org.Hs.eg.db", "clusterProfiler", "ReactomePA", "glmnet", "ggplot2", "Rtsne","STRINGdb"))
a
library(readxl)
library(DESeq2)
library(biomaRt)
library(pheatmap)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(glmnet)
library(ggplot2)
library(Rtsne)
library(STRINGdb)


# STEP 2: Load and Prepare Count Data
counts_tumor <- read.delim("D:/Diff Exp/featurecounts_output/tumor_counts.txt", comment.char="#")
counts_normal <- read.csv("D:/Diff Exp/featurecounts_output/normal_counts.csv")

# Fix column name if needed
if ("X" %in% colnames(counts_normal)) {
  colnames(counts_normal)[colnames(counts_normal) == "X"] <- "Geneid"
}

# Keep only Geneid and count column
counts_tumor <- counts_tumor[, c("Geneid", colnames(counts_tumor)[ncol(counts_tumor)])]
counts_normal <- counts_normal[, c("Geneid", colnames(counts_normal)[ncol(counts_normal)])]
colnames(counts_tumor)[2] <- "tumor"
colnames(counts_normal)[2] <- "normal"

# Merge and prepare final count matrix
counts_merged <- merge(counts_tumor, counts_normal, by = "Geneid")
rownames(counts_merged) <- counts_merged$Geneid
counts_df <- counts_merged[, -1]
counts_df <- counts_df[complete.cases(counts_df), ]
counts_df <- counts_df[rowSums(counts_df) > 10, ]

# STEP 3: Create colData and DESeq2 Dataset
coldata <- data.frame(
  row.names = colnames(counts_df),
  condition = factor(c("tumor", "normal"))
)

counts_d <- counts_df[rowSums(counts_df) > 0, ]

counts_df <- as.matrix(counts_df)
storage.mode(counts_df) <- "integer"

all(colnames(counts_d) == rownames(coldata))  # must be TRUE


# DESeq2 analysis (skips dispersion due to no replicates)
dds <- DESeqDataSetFromMatrix(countData = counts_d,
                              colData = coldata,
                              design = ~ condition)
dds <- estimateSizeFactors(dds)


# Skip DESeq() due to single replicate per condition
# Use simple log2 fold change
counts_norm <- counts(dds, normalized=TRUE)
log2fc <- log2(counts_norm[,1] + 1) - log2(counts_norm[,2] + 1)
res <- data.frame(row.names = rownames(counts_norm),
                  log2FoldChange = log2fc)

# STEP 4: Map to Gene Symbols
res$ensembl_gene_id <- gsub("\\..*", "", rownames(res))

# Load biomaRt package
library(biomaRt)

# 1: Try default Ensembl server using useMart()
cat("Trying default Ensembl server...\n")
try_default <- tryCatch({
  mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
  cat("✅ Connected to default Ensembl server.\n")
  TRUE
}, error = function(e) {
  cat("❌ Default server failed: ", conditionMessage(e), "\n")
  FALSE
})

# 2: If default fails, try mirror servers using useEnsembl()
if (!try_default) {
  mirrors <- c("us", "asia", "useast")
  for (m in mirrors) {
    cat("Trying mirror:", m, "\n")
    try_mirror <- tryCatch({
      mart <- useEnsembl(biomart = "ensembl", 
                         dataset = "hsapiens_gene_ensembl", 
                         mirror = m)
      cat("✅ Connected using mirror:", m, "\n")
      TRUE
    }, error = function(e) {
      cat("❌ Mirror", m, "failed:", conditionMessage(e), "\n")
      FALSE
    })
    if (try_mirror) break
  }
}

# 3: Final check
if (!exists("mart") || is.null(mart)) {
  stop("🚫 All Ensembl connections failed. Please check your internet connection or try again later.")
}


mapping <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                 filters = "ensembl_gene_id",
                 values = res$ensembl_gene_id,
                 mart = mart)
res_annotated <- merge(res, mapping, by = "ensembl_gene_id")
res_annotated <- res_annotated[!duplicated(res_annotated$ensembl_gene_id), ]

# Remove empty symbols
res_annotated <- res_annotated[res_annotated$hgnc_symbol != "", ]

# Make symbols unique
res_annotated$hgnc_symbol <- make.unique(res_annotated$hgnc_symbol)

# Set as rownames
rownames(res_annotated) <- res_annotated$hgnc_symbol

# STEP 5: Top Genes (filtered with |log2FC| > 1)
res_annotated$abs_lfc <- abs(res_annotated$log2FoldChange)
top_genes <- subset(res_annotated, abs_lfc > 1)

# Separate upregulated and downregulated
top_up   <- top_genes[top_genes$log2FoldChange > 0, ]
top_down <- top_genes[top_genes$log2FoldChange < 0, ]

# Sort them
top_up   <- top_up[order(-top_up$log2FoldChange), ]
top_down <- top_down[order(top_down$log2FoldChange), ]

# Combine with up first, down last
top_genes_sorted <- rbind(top_up, top_down)

# Output-1
write.csv(top_genes_sorted, "D:/Diff Exp/Outputs/differentially_expressed_genes.csv")

# Add direction column
top_genes_sorted$direction <- ifelse(top_genes_sorted$log2FoldChange > 1, "Up",
                                     ifelse(top_genes_sorted$log2FoldChange < -1, "Down", "None"))

# Dummy y-axis: use abs(log2FC) since no p-value
top_genes_sorted$y <- top_genes_sorted$abs_lfc

# Basic volcano plot
p <- ggplot(top_genes_sorted, aes(x = log2FoldChange, y = y)) +
  geom_point(aes(color = direction), alpha = 0.8) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "None" = "gray")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  labs(
    title = "Volcano Plot of Differential Expression (No p-values)",
    x = "log2(Fold Change)",
    y = "|log2(Fold Change)|"
  ) +
  theme_minimal()

# Show the plot
print(p)

# Save the volcanic-plot as PNG
ggsave("D:/Diff Exp/Outputs/volcano_plot_log2FC_only.png", plot = p, width = 8, height = 6, dpi = 600)

# STEP 4: Functional Enrichment
library(org.Hs.eg.db)
gene_entrez <- bitr(top_genes_sorted$hgnc_symbol,
                    fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
entrez_ids <- gene_entrez$ENTREZID

# GO
ego <- enrichGO(gene = entrez_ids,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                qvalueCutoff = 0.05,
                readable = TRUE)
write.csv(as.data.frame(ego), "D:/Diff Exp/Outputs/GO_enrichment_results.csv")

# Dotplot
q = dotplot(ego, showCategory = 2, split = "ONTOLOGY", title = "GO_enrichment") +
  facet_wrap(~ONTOLOGY) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  # tilt x-axis labels
    strip.text = element_text(size = 12)                            # facet labels
  )
q

# Save plot as high-resolution PNG
ggsave("D:/Diff Exp/Outputs/GO_enrichment_dotplot.jpeg", plot = q, width = 12, height = 6, dpi = 800)



# KEGG
ekegg <- enrichKEGG(gene = entrez_ids,
                    organism = 'hsa',
                    pAdjustMethod = "BH",
                    qvalueCutoff = 0.05)
write.csv(as.data.frame(ekegg), "D:/Diff Exp/Outputs/KEGG_enrichment_results.csv")
dotplot(ekegg, showCategory = 10, title = "KEGG Pathway Enrichment")
# Save as PNG
ggsave("D:/Diff Exp/Outputs/KEGG_Pathway_Enrichment_dotplot.png", plot = p, width = 10, height = 6, dpi = 800)

# Reactome
reactome_enrich <- enrichPathway(gene = entrez_ids,
                                 organism = "human",
                                 pvalueCutoff = 0.05,
                                 readable = TRUE)
write.csv(as.data.frame(reactome_enrich), "D:/Diff Exp/Outputs/Reactome_enrichment_results.csv")
dotplot(reactome_enrich, showCategory = 50, title = "Reactome Pathway Enrichment")

# Save as PNG
ggsave("D:/Diff Exp/Outputs/Reactome_Pathway_Enrichment_dotplot.png", plot = p, width = 10, height = 6, dpi = 800)

