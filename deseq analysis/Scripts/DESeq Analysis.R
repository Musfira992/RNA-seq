#install and load the libraries
library(BiocManager)
BiocManager::install('DESeq2')
BiocManager::install('apeglm')
library(apeglm)
install.packages("pheatmap")  
install.packages("RColorBrewer")
install.packages("ggrepel")
install.packages("S7", dependencies = TRUE)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

#set the working directory
setwd('C:\\Users\\Bubu-3.14\\Desktop\\Bioinformatics\\Data') 

#load the count data
count <- read.csv('count_matrix.csv', header = TRUE, row.names = 1) 
colnames(count) 
head(count)
 
#load sample information
sample <- read.csv('design.csv', header = TRUE, row.names = 1)
colnames(sample)
head(sample)

#set factor levels
sample$Treatment <- factor(sample$Treatment)
sample$Sequencing <- factor(sample$Sequencing)

#create a deseq object and import count data and sample information
dds <- DESeqDataSetFromMatrix(countData = count, colData = sample, design =~ Sequencing + Treatment)

#set the reference for the treatment factor
dds$Treatment <- factor(dds$Treatment, levels = c('untreated', 'treated')) 

#filtering genes
keep <- rowSums(counts(dds)>=5) >= min(table(sample$Treatment)) 
dds <- dds[keep, ]
                                                                                                                                                                                                   
#perform statistical tests to identify DEGs
dds <- DESeq(dds)
deseq_results <- results(dds) 
deseq_results

#change DESeq object to R object (data frame) so we can easily manipulate 
deseq_results <- as.data.frame(deseq_results)
class(deseq_results)

#order result table by increasing p-value
deseq_results_ordered <- deseq_results[order(deseq_results$pvalue),]
head(deseq_results_ordered)

#making queries
deseq_results['FBgn0039155',]

#extract the most DEGs in response to treatment
#select genes with significant change in gene expression (adj, p-value below 0.05) and log2FC <1 and >1
#step 1: filter genes based on adj. p-value
filtered_genes <- deseq_results %>% 
  filter(padj < 0.05)
# %>% comes from dplyr package 

#step 2: filter genes based on log2FC (threshold  1)
filtered_genes <- filtered_genes %>% 
  filter(abs(log2FoldChange)>1)

#step 3: save deseq results
write.csv(deseq_results, 'deseq_results_all.csv')
write.csv(filtered_genes, 'deseq_filtered.csv')

#normalize and save counts
normalized_counts <- counts(dds, normalized= TRUE)
head(normalized_counts)
write.csv(normalized_counts,'normalized_count.csv')

#visualize results
#dispersion plot
plotDispEsts(dds)

#variance stabilizing transformation
vsd <- vst(dds, blind = FALSE) 

#generating PCA plot using transformed values
plotPCA(vsd, intgroup=c('Sequencing','Treatment'))

#heatmap of sample-to-sample distance matrix (with clustering) based on normalized counts
sampledist <- dist(t(assay(vsd)))
sampledistmatrix <- as.matrix(sampledist)
colnames(sampledistmatrix)

#set a color scheme
colorheatmap <- colorRampPalette(rev(brewer.pal(9,"Blues")))(255)

#generate heatmap
pheatmap(sampledistmatrix, clustering_distance_rows = sampledist,
         clustering_distance_cols = sampledist, col=colorheatmap)

#heatmap using log transformed normalized counts
top_hits <- deseq_results[order(deseq_results$padj), ][1:10,]
top_hits <- row.names(top_hits)
top_hits
rld <- rlog(dds, blind = FALSE)
pheatmap(assay(rld)[top_hits,],cluster_rows = FALSE, show_rownames = TRUE, cluster_cols = FALSE)
pheatmap(assay(rld)[top_hits,])
annot_info <- as.data.frame(colData(dds)[,c('Sequencing','Treatment')])
pheatmap(assay(rld)[top_hits,],cluster_rows = FALSE,show_rownames = TRUE, cluster_cols = FALSE,annotation_col = annot_info)

#heatmap of z-scores
cal_z_score <- function(x){(x-mean(x))/sd(x)}
zscore_all <- t(apply(normalized_counts, 1, cal_z_score))
zscore_subset <- zscore_all[top_hits,]
pheatmap(zscore_subset) 

#MA plot
plotMA(dds,ylim=c(-2,2))

#remove noise
resLFC <- lfcShrink(dds, coef = 'Treatment_treated_vs_untreated', type ='apeglm')
plotMA(resLFC,ylim=c(-2,2))

#valcano plot
resLFC <- as.data.frame(resLFC)
resLFC$diffexpressed <- "NO"
resLFC$diffexpressed[resLFC$log2FoldChange>0.1 & resLFC$padj<0.05] <- "UP"
resLFC$diffexpressed[resLFC$log2FoldChange<0.1 & resLFC$padj<0.05] <- "DOWN"
resLFC$delabel <-NA
ggplot(data = resLFC, aes(x= log2FoldChange, y=-log(pvalue), col=diffexpressed,label=delabel))+
  geom_point()+ 
  theme_minimal()+
  geom_text_repel()+
  scale_color_manual(values = c('blue','black','red'))+
  theme(text = element_text(size=20))
