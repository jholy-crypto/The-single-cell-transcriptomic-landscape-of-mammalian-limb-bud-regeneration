library(DESeq2)
library(openxlsx)
library("ggplot2")
library("vsn")
library("pheatmap")
library("RColorBrewer")
library(EnhancedVolcano)
library("BiocParallel")

#import data 
setwd("D:/Transcriptomic data/RNAseq Spon1 antibody/")
count_matrix <- read.csv("D:/Transcriptomic data/RNAseq Spon1 antibody/control_vs_comparison.genes.counts.csv", header = TRUE, sep = ",")
rownames(count_matrix) <- count_matrix$X
count_matrix <- count_matrix[,2:7]

DE_result_platform <- read.csv("D:/Transcriptomic data/RNAseq Spon1 antibody/control_vs_comparison.genes.res.csv", header = TRUE, sep = ",")
metadata <- DE_result_platform[,c(1,11)]

# Match Ensembl IDs in counts to annotation
gene_symbols <- metadata$gene_name[match(rownames(count_matrix), metadata$gene_id)]

# Replace rownames with gene symbols
rownames(count_matrix) <- make.unique(gene_symbols)

##############################
cts <- count_matrix
head(cts,2)

samples <- colnames(count_matrix)
condition <- c(rep("Ctrl",3),c(rep("aSpon1",3)))

coldata <- cbind(samples,condition)
coldata <- as.matrix(coldata)

dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design = ~ condition)

dds
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]
dds$condition <- relevel(dds$condition, ref = "Ctrl")


#run DEseq algorithm
dds <- DESeq(dds)
res <- results(dds)
res

#Shrink non significant values
resLFC <- lfcShrink(dds, coef="condition_aSpon1_vs_Ctrl", type="apeglm")
resLFC

register(SnowParam(4))

#filter significant values 
resOrdered <- res[order(res$pvalue),]
summary(res)

#how many significant values?
sum(res$pvalue < 0.1, na.rm=TRUE)
res05 <- results(dds, alpha=0.05)
summary(res05)
sum(res05$pvalue < 0.05, na.rm=TRUE)

#MA plot of the genes expression
plotMA(res, ylim=c(-5,5))
plotMA(resLFC, ylim=c(-5,5))
# use it to identify the DEGs
#idx <- identify(res$baseMean, res$log2FoldChange)
#rownames(res)[idx]

restable <- as.data.frame(res)
restable_sig<- subset(restable, pvalue < 0.05)
write.xlsx(restable, file = "aSpon1 neutralizing.xlsx")


##############################################################
#data transformation for PCA  plotting

vsd <- vst(dds, blind=FALSE)
plotPCA(vsd, intgroup=c("condition"),returnData =TRUE)

pcaData <- plotPCA(vsd, intgroup=c("condition"), returnData=TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
ggplot(pcaData, aes(PC1, PC2, color=condition, shape=condition)) +
  geom_point(size=3) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  coord_fixed()


plotMA <- plotMA(res, alpha = 0.05 ,ylim=c(-5,5))

EnhancedVolcano(res,
                lab = rownames(res),
                x = 'log2FoldChange',
                y = 'padj',
                title = 'Ctrl vs a-Spon1',
                pCutoff = 0.1,
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 6.0,
                xlim =c(-10,10))

EnhancedVolcano(resLFC,
                lab = rownames(res),
                x = 'log2FoldChange',
                y = 'pvalue',
                title = 'Ctrl vs a-Spon1',
                pCutoff = 0.05,
                FCcutoff = 0.5,
                pointSize = 3.0,
                labSize = 4, ylim=c(-10,350),xlim =c(-10,10) )


########################
#heatmaps

pheatmap(count_matrix[c("Hoxa10","Hoxd10","Gja1","Calm1"),], scale = "Column", cluster_cols = F)

library(DESeq2)
library(pheatmap)      # or ComplexHeatmap



# Get transformed matrix for those genes
vsd <- vst(dds, blind=FALSE)
mat <- assay(vsd)
colnames(mat) <- c("Ctrl_IgG_1","Ctrl_IgG_2","Ctrl_IgG_3","aSpon1_1","aSpon1_2","aSpon1_3")
mat_s <- cbind(genes = rownames(mat), mat)


goi <- c("Sox10","Plp1","Ngfr","Foxd3")
goi <- c("Stmn3","Elavl3","Elavl4","Tubb3")
goi <- c("Elavl4","Elavl3","Tubb3","Dcx","Stmn3","Neurod1","Neurog2","Gap43")
goi <- top_genes

doi <- mat[goi,]

# Z-score rows
mat_z <- t(scale(t(doi)))

pheatmap(mat_z,cluster_cols = F, scale = "None")
################# differentially expressed genes 
# Assume you've already run:
# dds <- DESeq(dds)
res <- results(dds)

# Keep significant genes (adjust thresholds as you like)
res_sig <- res[!is.na(res$padj) & res$padj < 0.1, ]
res_sig <- res_sig[order(res_sig$log2FoldChange, decreasing=TRUE), ]

# Choose top by |LFC| or by p-value
topN <- 70
top_genes <- rownames(head(res_sig[order(abs(res_sig$log2FoldChange), decreasing=TRUE), ], topN))

goi <- top_genes

doi <- mat[goi,]

# Z-score rows
mat_z <- t(scale(t(doi)))

pheatmap(mat_z,cluster_cols = F, color = viridis (100), border_color = "black")

#####################################################################

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(dplyr)

res_df <- as.data.frame(res) %>%
  filter(!is.na(padj)) %>%
  mutate(
    sig = case_when(
      padj < 0.1 & log2FoldChange >  0.5  ~ "Up",
      padj < 0.1 & log2FoldChange < -0.5  ~ "Down",
      TRUE ~ "Not Sig"
    )
  )

# pick top 50 by adjusted p-value among significant genes
top50 <- res_df %>%
  filter(sig != "Not Sig") %>%
  arrange(padj) %>%
  slice_head(n = 50)

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "darkgreen", "Down" = "red", "Not Sig" = "grey70")) +
  theme_minimal(base_size = 14) +
  labs(x = "Log2 Fold Change",
       y = "-Log10 Adj P-Val",
       color = "Significance") +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.1), linetype = "dashed", color = "black") +
  geom_text_repel(
    data = top50,
    aes(label = rownames(top50)),
    size = 3,
    max.overlaps = Inf,    # allow many labels
    box.padding = 0.4,
    point.padding = 0.2
  )

#############################################
library(clusterProfiler)
library(org.Mm.eg.db)   # mouse annotation
library(dplyr)
res <- results(dds)

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene") %>%
  filter(!is.na(padj))

# significant genes (padj < 0.05, abs(log2FC) > 1) - adjust as you like
sig_genes <- res_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 1) %>%
  pull(gene)

library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library(enrichplot)


up   <- res_df %>% filter(padj < 0.1, log2FoldChange >  0.5) %>% pull(gene)
down <- res_df %>% filter(padj < 0.1, log2FoldChange < -0.5) %>% pull(gene)

ego_up <- enrichGO(up, OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="BP")
ego_down <- enrichGO(down, OrgDb=org.Mm.eg.db, keyType="SYMBOL", ont="BP")

dotplot(ego_down)


#######################################################

library(openxlsx)
library(BisqueRNA)

blast_markers <- as.data.frame(read.xlsx("D:/Transcriptomic data/RNAseq Spon1 antibody/Top_markers.xlsx",1))

sdc <- data.frame(mat)

res <- MarkerBasedDecomposition(
  ExpressionSet(data.matrix(sdc)),
  markers= blast_markers,weighted=F, min_gene=4,gene_col = "gene.",ct_col = "cluster",
  unique_markers=F)


?MarkerBasedDecomposition

mat.c <- res$bulk.props
mat.c <- data.frame(mat.c)

head(mat.c)



#colnames(mat.c) <- c("tf_E10.5","1hpa_E10.5","3hpa_E10.5","tf_E12.5","1hpa_E12.5","3hpa_E12.5")
Heatmap(mat.c, cluster_rows =  T, cluster_columns = F, name = "Cell type estimate", col = viridis (100), border ="black") 



# assuming mat_c is a matrix or data.frame
mat_avg <- cbind(
  Ctrl_IgG = base::rowMeans(mat.c[, 1:3, drop = FALSE], na.rm = TRUE),
  aSpon1 = base::rowMeans(mat.c[, 4:6, drop = FALSE], na.rm = TRUE)
)

# keep rownames from original matrix
rownames(mat_avg) <- rownames(mat.c)

# check result
head(mat_avg)
Heatmap(mat_avg, cluster_rows =  T, cluster_columns = F, name = "Cell type estimate", col = viridis (100), border ="black") 
















