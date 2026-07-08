
#load library
library(DESeq2)
library(tidyverse)
library(vsn)
library(RColorBrewer)
library(ggrepel)

# download the 2026-04-22_IFMD_NHPs_HTSeq_Gene_counts file to your desktop or another location
# update the read table command below to reflect the file's location
# read in non-transformed, non-normalized counts from Partek feature counting
counts <- read.table("C:/Users/ioana/desktop/2026-04-22_IFMD_NHPs_HTSeq_Gene_counts.txt",
    sep = "\t", head = TRUE)

# update based on the size/shape of your count matrix
gene_info <- counts[ , 1:12]
rownames(gene_info) <- gene_info$Gene.symbol
rownames(counts) <- counts$Gene.symbol
counts <- counts[ , 13:ncol(counts)]
counts <- as.matrix(counts)

# read in sample info
sample_info <- read.table("C:/Users/ioana/UW/Woodrow Dataverse - Tobos, Ioana/01_Projects/NHP Flu DNA & CoVid RNA Microneedles/RNAseq Dendrogram/Hladik-Lab-Analyses/iFMD_01_OB_Target File.txt", 
    sep = "\t", header = TRUE)

sample_info$Sample.Name <- str_replace_all(sample_info$Sample.Name, "\\-", ".")
row.names(sample_info) <- sample_info$Sample.Name

# set info to be used in the statistical testing (e.g. animal ID and sample date) as factors
sample_info$Animal.ID <- factor(sample_info$Animal.ID)
sample_info$Time.Point <- factor(sample_info$Time.Point, levels = c("D-11", "D03", "D45"))

# verify required names. Should return true.
all(colnames(counts) == rownames(sample_info))

# update the design based on your experiment, e.g. ~ AnimalId + SampleDate
# condition of interest goes last in the design
# pairing condition goes first
deseq_object <- DESeqDataSetFromMatrix(countData = counts, colData = sample_info, 
    design = ~ Animal.ID + Time.Point)

mcols(deseq_object) <- DataFrame(mcols(deseq_object), gene_info)

# pre-filtering
# keep genes where count is at least 10 in one-third of the samples
# Note: this reduces 35432 obs to 14527 elements. 
hist(rowSums(counts > 10), main = "Number of samples where the gene has at least 10 reads", xlab = "Number of samples")
smallestGroupSize <- 6
keep <- rowSums(counts(deseq_object) >= 10) >= smallestGroupSize
deseq_object <- deseq_object[keep,]

# reduces to...
nrow(counts)
nrow(deseq_object)

deseq_object <- DESeq(deseq_object)

# compare DEGs at D03 to BL ("Time.Point", "D03", "D-11") and at D45 to BL ("Time.Point", "D45", "D-11").
deg_results <- results(deseq_object, contrast=c("Time.Point","D03","D-11"))

deg_results_df <- as.data.frame(deg_results) %>% merge(gene_info, by = "row.names")

# re-order the df by adj p val
deg_results_ordered <- deg_results_df[order(deg_results_df$padj), ]

# add a column to the data frame that will specify if genes are UP- or DOWN- regulated 
deg_results_ordered <- deg_results_ordered %>%
dplyr:: mutate(diffexpressed = "Not Significant")
# if log2FoldChange > 0.6 and padj < 0.05, set as "Upregulated"
deg_results_ordered$diffexpressed[deg_results_ordered$log2FoldChange > 0.6 & deg_results_ordered$padj < 0.05] <- "Upregulated"
# if log2Foldchange < -0.6 and padj < 0.05, set as "Downregulated"
deg_results_ordered$diffexpressed[deg_results_ordered$log2FoldChange < -0.6 & deg_results_ordered$padj < 0.05] <- "Downregulated"

# extract labels for significant DEGS.
deg_results_ordered <- deg_results_ordered %>%
  dplyr:: mutate(labels = "NA")
deg_results_ordered$labels <- ifelse(
  deg_results_ordered$padj < 0.05 &
    (deg_results_ordered$log2FoldChange < -0.6 |
       deg_results_ordered$log2FoldChange > 0.6),
  deg_results_ordered$gene_name,
  NA
)

#summarize total # of downregulated genes with padj < 0.05 and LFC < -0.6. 
sum(deg_results_ordered$padj <= 0.05 &
      (deg_results_ordered$log2FoldChange <= -0.6 ),
    na.rm = TRUE
) 

#summarize total # of upregulated genes with padj < 0.05 and LFC > 0.6
sum(deg_results_ordered$padj <= 0.05 &
      (deg_results_ordered$log2FoldChange >= 0.6 ),
    na.rm = TRUE
) 

# set GG Plot theme for volcano plot
theme_set(theme_classic(base_size = 10) +
            theme(
              axis.title.y = element_text(face = "bold", margin = margin(0,20,0,0), size = rel(1.5), color = 'black'),
              axis.text=element_text(size=11.5),
              axis.title.x = element_text(hjust = 0.5, face = "bold", margin = margin(20,0,0,0), size = rel(1.5), color = 'black'),
              plot.title = element_text(hjust = 0.5)
            ))

# create a color coded volcano plot
ggplot(data = deg_results_ordered, aes(x = log2FoldChange, y = -log10(padj), col = diffexpressed))  + 
    geom_point() +
    geom_vline(xintercept = c(-0.6,0.6), col = "gray", linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), col = "gray", linetype = "dashed") +
  ylim(0, 10) + 
    scale_color_manual(values = c("#00AFBB", "gray", "#DC143c"), 
                       labels = c("Downregulated", "Not significant", "Upregulated")) +
    labs(color = 'Differential Expression', #legend_title, 
        x = expression("Log"[2]*"FC"), y = expression("-Log"[10]*" Adj p-value")) + 
    scale_x_continuous(breaks = seq(-10, 10, 2)) + # to customise the breaks in the x axis
    geom_text_repel(
      size = 4,
      aes(label=labels),
      max.overlaps=13)

# export plot
ggsave("D03-volcano-plot.svg", width = 6, height = 4.5)

